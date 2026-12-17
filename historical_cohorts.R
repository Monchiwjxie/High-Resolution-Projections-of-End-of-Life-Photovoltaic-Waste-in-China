args <- commandArgs(TRUE)
if (length(args) != 4L) stop("Usage: Rscript historical_cohorts.R <grid-vintages.rds> <dated-area.rds> <capacity.csv> <output-directory>")

library(data.table)

# 0. Parameters and paths -------------------------------------------------

solar_file <- args[1L]
inst_area_file <- args[2L]
capacity_file <- args[3L]

out_dir <- args[4L]

n_mc <- 1000L
random_seed <- 123L

# beta controls the strength of the observed construction-area prior.
# A value below 1 keeps every eligible positive-target period available for
# later expansion.
beta <- 0.7

ipf_tol <- 1e-7
ipf_abs_tol <- 0.5
ipf_max_iter <- 500L
ipf_repair_abs_tol <- 5
final_ipf_tol <- 1e-10
final_ipf_abs_tol <- 1e-6
final_ipf_max_iter <- 20000L

# If TRUE, observed construction years are treated as hard structural zeros
# whenever feasible. If the provincial cumulative targets cannot be met using
# unknown-year grids plus grids observed before the target boundary, the code
# relaxes the earliest eligible period for the minimum required set of known-year
# grids. This is necessary because the construction-year file only covers part
# of the PV facilities and should not always be interpreted as the first PV
# construction year for the whole 1-km grid.
allow_known_year_relaxation <- TRUE

input_abs_tol <- 1e-5
input_rel_tol <- 1e-8
final_abs_tol <- 1e-6
final_rel_tol <- 1e-9

out_stem <- paste0("solar_pre_2024_period_allocation_mc", n_mc, "_revised")
out_rds <- file.path(out_dir, paste0(out_stem, ".rds"))
out_csv <- file.path(out_dir, paste0(out_stem, ".csv"))
out_check_csv <- file.path(out_dir, paste0(out_stem, "_check.csv"))

period_output_cols <- c(
  "capacity_2010_or_before_MW",
  "add_2011_2015_MW",
  "add_2016_2020_MW",
  "add_2021_2024_MW"
)

capacity_target_cols <- c(
  "capacity_2010",
  "add_2015",
  "add_2020",
  "add_2024"
)

area_cols <- paste0("area_p", 1:4)
start_prob_cols <- paste0("start_period_probability_p", 1:4)

if (!is.numeric(beta) || length(beta) != 1L || !is.finite(beta) || beta < 0 || beta >= 1) {
  stop("beta must be a finite scalar in [0, 1).")
}

if (n_mc < 1L) {
  stop("n_mc must be at least 1.")
}

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(random_seed)


# 1. Helper functions -----------------------------------------------------

pad_code <- function(x, width) {
  x <- trimws(as.character(x))
  x <- gsub("\\.0$", "", x)
  x[x == ""] <- NA_character_

  out <- rep(NA_character_, length(x))
  ok <- !is.na(x)

  out[ok] <- ifelse(
    nchar(x[ok]) >= width,
    x[ok],
    paste0(strrep("0", width - nchar(x[ok])), x[ok])
  )

  out
}

get_province_code_2 <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("\\.0$", "", x)

  out <- rep(NA_character_, length(x))
  ok <- !is.na(x) & x != ""
  x_ok <- x[ok]

  out[ok] <- ifelse(
    nchar(x_ok) >= 6,
    substr(pad_code(x_ok, 6), 1, 2),
    pad_code(x_ok, 2)
  )

  out
}

to_numeric_safe <- function(x) {
  suppressWarnings(as.numeric(gsub(",", "", as.character(x))))
}

year_to_period <- function(year) {
  year <- suppressWarnings(as.integer(year))

  out <- rep(NA_integer_, length(year))
  out[!is.na(year) & year <= 2010] <- 1L
  out[!is.na(year) & year >= 2011 & year <= 2015] <- 2L
  out[!is.na(year) & year >= 2016 & year <= 2020] <- 3L
  out[!is.na(year) & year >= 2021 & year <= 2024] <- 4L

  out
}

outside_tolerance <- function(actual,
                              expected,
                              abs_tol = input_abs_tol,
                              rel_tol = input_rel_tol) {
  abs(actual - expected) > pmax(abs_tol, rel_tol * pmax(abs(expected), 1))
}

weighted_order <- function(index, weight, eps = 1e-14) {
  if (length(index) <= 1L) {
    return(index)
  }

  weight <- as.numeric(weight)
  weight[!is.finite(weight) | weight <= 0] <- eps

  # sample.int avoids R's sample(x) special case when x is one number.
  index[sample.int(
    n = length(index),
    size = length(index),
    replace = FALSE,
    prob = weight
  )]
}

# Assign an earliest eligible period for each grid. Observed construction years
# are kept as hard constraints whenever feasible. If provincial cumulative
# targets cannot be satisfied otherwise, the constraint is relaxed for the
# minimum required set of known-year grids, while observed period-area data stay
# as a strong temporal prior in make_initial_seed().
draw_start_periods <- function(dt,
                               col_targets,
                               province_code,
                               eps = 1e-10,
                               allow_known_year_relaxation = TRUE) {
  row_targets <- as.numeric(dt$capacity_2024)
  known <- dt$has_known_instyear & !is.na(dt$earliest_period)
  unknown <- !known

  start_period <- rep(NA_integer_, nrow(dt))
  start_period[known] <- dt$earliest_period[known]

  target_prefix <- cumsum(col_targets)

  for (k in 1:3) {
    support_capacity <- sum(
      row_targets[!is.na(start_period) & start_period <= k],
      na.rm = TRUE
    )

    need <- target_prefix[k] - support_capacity

    if (is.finite(need) && need > eps) {
      candidates <- which(unknown & is.na(start_period) & row_targets > 0)
      available_unknown <- sum(row_targets[candidates], na.rm = TRUE)

      # First use grids without observed construction years, because assigning
      # these grids to an earlier period does not conflict with any observed year.
      if (length(candidates) > 0L && available_unknown > eps) {
        candidates <- weighted_order(
          index = candidates,
          weight = dt$area_proxy[candidates]
        )

        cumulative_capacity <- cumsum(row_targets[candidates])
        take_n <- which(cumulative_capacity >= min(need, available_unknown) - eps)[1]

        if (is.na(take_n)) {
          take_n <- length(candidates)
        }

        chosen_unknown <- candidates[seq_len(take_n)]
        start_period[chosen_unknown] <- k

        support_capacity <- sum(
          row_targets[!is.na(start_period) & start_period <= k],
          na.rm = TRUE
        )
        need <- target_prefix[k] - support_capacity
      }

      # If the provincial target is still infeasible, the hard interpretation of
      # observed construction years conflicts with the provincial period totals.
      # In that case, relax the earliest eligible period for the minimum required
      # set of known-year grids. The observed period-area information remains in
      # make_initial_seed() as a strong temporal prior, so only the amount needed
      # by the provincial margin is pulled into earlier periods by IPF.
      if (is.finite(need) && need > eps) {
        if (!isTRUE(allow_known_year_relaxation)) {
          remaining_unknown <- which(unknown & is.na(start_period) & row_targets > 0)

          stop(
            "Province ", province_code,
            " cannot satisfy the cumulative target through period ", k,
            " without assigning capacity before a known construction year. ",
            "Required additional eligible capacity = ", signif(need, 12), " MW; ",
            "available unknown-grid capacity = ",
            signif(sum(row_targets[remaining_unknown], na.rm = TRUE), 12), " MW."
          )
        }

        relax_candidates <- which(
          known & !is.na(start_period) & start_period > k & row_targets > 0
        )

        available_relax <- sum(row_targets[relax_candidates], na.rm = TRUE)

        if (length(relax_candidates) == 0L || available_relax < need - eps) {
          stop(
            "Province ", province_code,
            " is structurally infeasible even after relaxing known construction-year constraints. ",
            "Boundary period = ", k, "; remaining required support = ",
            signif(need, 12), " MW; available relaxable known-grid capacity = ",
            signif(available_relax, 12), " MW. Please check provincial period targets."
          )
        }

        # Prefer grids with weaker observed period-area evidence when possible.
        # A smaller known-area proxy means the observed construction-year record
        # is less informative about the whole grid's 2024 capacity.
        relax_weight <- 1 / pmax(dt$area_known_sum[relax_candidates], eps)
        relax_weight[!is.finite(relax_weight) | relax_weight <= 0] <- eps

        relax_candidates <- weighted_order(
          index = relax_candidates,
          weight = relax_weight
        )

        cumulative_capacity <- cumsum(row_targets[relax_candidates])
        take_n <- which(cumulative_capacity >= need - eps)[1]

        if (is.na(take_n)) {
          stop("Internal relaxed start-period assignment failure in province ", province_code, ".")
        }

        start_period[relax_candidates[seq_len(take_n)]] <- k
      }
    }
  }

  start_period[unknown & is.na(start_period)] <- 4L

  if (any(is.na(start_period))) {
    stop("Province ", province_code, " has grids without an assigned start period.")
  }

  # Hall-type feasibility checks for the nested support structure.
  for (k in 1:3) {
    support_capacity <- sum(row_targets[start_period <= k], na.rm = TRUE)

    if (support_capacity < target_prefix[k] - eps) {
      stop(
        "Province ", province_code,
        " failed the period-support check at boundary ", k, "."
      )
    }
  }

  start_period
}

make_initial_seed <- function(dt,
                              col_targets,
                              start_period,
                              beta = 0.7,
                              eps = 1e-14) {
  n <- nrow(dt)
  row_targets <- as.numeric(dt$capacity_2024)
  total_target <- sum(col_targets)

  if (total_target <= 0) {
    stop("The provincial period target sum is zero, but positive-capacity grids exist.")
  }

  period_share <- col_targets / total_target
  pos_cols <- col_targets > 0

  area_mat <- as.matrix(dt[, ..area_cols])
  area_mat[!is.finite(area_mat) | area_mat < 0] <- 0
  area_sum <- rowSums(area_mat)

  area_pref <- matrix(0, nrow = n, ncol = 4)

  known_with_area <- dt$has_known_instyear & area_sum > 0

  if (any(known_with_area)) {
    area_pref[known_with_area, ] <-
      area_mat[known_with_area, , drop = FALSE] / area_sum[known_with_area]
  }

  # If a construction year is known but usable period-area values are absent,
  # retain the observed earliest period as the temporal prior.
  known_without_area <- dt$has_known_instyear & area_sum <= 0

  if (any(known_without_area)) {
    idx <- which(known_without_area)
    area_pref[cbind(idx, dt$earliest_period[idx])] <- 1
  }

  unknown <- !dt$has_known_instyear

  if (any(unknown)) {
    idx <- which(unknown)
    area_pref[cbind(idx, start_period[idx])] <- 1
  }

  period_share_mat <- matrix(period_share, nrow = n, ncol = 4, byrow = TRUE)
  score_mat <- (1 - beta) * period_share_mat + beta * area_pref

  allowed_mat <- outer(start_period, 1:4, FUN = function(st, p) st <= p)
  allowed_mat <- allowed_mat & matrix(pos_cols, nrow = n, ncol = 4, byrow = TRUE)

  score_mat[!allowed_mat] <- 0

  jitter_mat <- matrix(
    rgamma(n * 4, shape = 2, rate = 2),
    nrow = n,
    ncol = 4
  )

  seed_mat <- score_mat * jitter_mat
  seed_mat[row_targets <= 0, ] <- 0
  seed_mat[!allowed_mat] <- 0

  positive_rows <- which(row_targets > 0)

  for (ii in positive_rows) {
    if (sum(seed_mat[ii, ], na.rm = TRUE) <= eps) {
      allowed_cols <- which(allowed_mat[ii, ])

      if (length(allowed_cols) == 0L) {
        stop("A positive-capacity grid has no eligible positive-target period.")
      }

      seed_mat[ii, allowed_cols] <- pmax(period_share[allowed_cols], eps)
    }
  }

  for (j in which(pos_cols)) {
    if (sum(seed_mat[, j], na.rm = TRUE) <= eps) {
      allowed_rows <- which(allowed_mat[, j] & row_targets > 0)

      if (length(allowed_rows) == 0L) {
        stop("A positive provincial period target has no eligible grid.")
      }

      seed_mat[allowed_rows, j] <-
        pmax(dt$area_proxy[allowed_rows], eps) *
        runif(length(allowed_rows), min = 0.9, max = 1.1)
    }
  }

  seed_mat[!allowed_mat] <- 0

  list(seed_mat = seed_mat, allowed_mat = allowed_mat)
}


repair_ipf_margins <- function(M,
                               allowed,
                               row_targets,
                               col_targets,
                               max_iter = 1000L,
                               eps = 1e-12) {
  M <- as.matrix(M)
  allowed <- as.matrix(allowed)
  allowed[is.na(allowed)] <- FALSE

  row_targets <- as.numeric(row_targets)
  col_targets <- as.numeric(col_targets)

  M[!is.finite(M) | M < 0] <- 0
  M[!allowed] <- 0

  pos_rows <- row_targets > 0

  row_sum <- rowSums(M)

  if (any(pos_rows & row_sum <= eps)) {
    return(list(
      mat = M,
      success = FALSE,
      row_error = Inf,
      col_error = Inf
    ))
  }

  M[pos_rows, ] <- M[pos_rows, , drop = FALSE] *
    (row_targets[pos_rows] / row_sum[pos_rows])
  M[!pos_rows, ] <- 0
  M[!allowed] <- 0

  for (iter in seq_len(max_iter)) {
    residual <- col_targets - colSums(M)

    deficit_cols <- which(residual > eps)
    excess_cols <- which(residual < -eps)

    if (length(deficit_cols) == 0L && length(excess_cols) == 0L) {
      break
    }

    moved_total <- 0

    deficit_cols <- deficit_cols[order(residual[deficit_cols], decreasing = TRUE)]
    excess_cols <- excess_cols[order(residual[excess_cols])]

    for (to_col in deficit_cols) {
      if (residual[to_col] <= eps) {
        next
      }

      for (from_col in excess_cols) {
        need <- residual[to_col]
        give <- -residual[from_col]

        if (need <= eps || give <= eps) {
          next
        }

        donor_rows <- which(
          allowed[, to_col] &
            allowed[, from_col] &
            M[, from_col] > eps
        )

        if (length(donor_rows) == 0L) {
          next
        }

        available <- sum(M[donor_rows, from_col])

        if (!is.finite(available) || available <= eps) {
          next
        }

        amount <- min(need, give, available)

        if (amount <= eps) {
          next
        }

        weight <- M[donor_rows, from_col] / available
        delta <- amount * weight

        M[donor_rows, from_col] <- M[donor_rows, from_col] - delta
        M[donor_rows, to_col] <- M[donor_rows, to_col] + delta

        M[donor_rows, from_col][M[donor_rows, from_col] < eps] <- 0

        residual[to_col] <- residual[to_col] - amount
        residual[from_col] <- residual[from_col] + amount
        moved_total <- moved_total + amount

        if (residual[to_col] <= eps) {
          break
        }
      }
    }

    M[!allowed] <- 0

    if (moved_total <= eps) {
      break
    }
  }

  row_error <- max(abs(rowSums(M) - row_targets))
  col_error <- max(abs(colSums(M) - col_targets))

  list(
    mat = M,
    success = is.finite(row_error) && is.finite(col_error),
    row_error = row_error,
    col_error = col_error
  )
}

ipf_fit <- function(seed_mat,
                    allowed_mat,
                    row_targets,
                    col_targets,
                    max_iter = 500L,
                    tol = 1e-7,
                    abs_tol = 0,
                    repair_abs_tol = Inf,
                    eps = 1e-14) {
  M <- as.matrix(seed_mat)
  allowed <- as.matrix(allowed_mat)

  if (!all(dim(M) == dim(allowed))) {
    stop("seed_mat and allowed_mat have different dimensions.")
  }

  M[!is.finite(M) | M < 0] <- 0
  allowed[is.na(allowed)] <- FALSE

  row_targets <- as.numeric(row_targets)
  col_targets <- as.numeric(col_targets)

  if (any(!is.finite(row_targets)) || any(row_targets < 0) ||
      any(!is.finite(col_targets)) || any(col_targets < 0)) {
    stop("IPF targets must be finite and non-negative.")
  }

  total_row <- sum(row_targets)
  total_col <- sum(col_targets)

  if (outside_tolerance(total_row, total_col)) {
    stop(
      "IPF target mismatch: row target sum = ", total_row,
      ", column target sum = ", total_col
    )
  }

  pos_rows <- row_targets > 0
  pos_cols <- col_targets > 0

  allowed <- allowed & outer(pos_rows, pos_cols, FUN = "&")
  M[!allowed] <- 0

  bad_rows <- which(pos_rows & rowSums(allowed) == 0)
  bad_cols <- which(pos_cols & colSums(allowed) == 0)

  if (length(bad_rows) > 0L) {
    stop("Positive row targets without eligible periods: ", paste(bad_rows, collapse = ", "))
  }

  if (length(bad_cols) > 0L) {
    stop("Positive column targets without eligible grids: ", paste(bad_cols, collapse = ", "))
  }

  empty_rows <- which(pos_rows & rowSums(M) <= eps)

  for (ii in empty_rows) {
    jj <- which(allowed[ii, ])
    M[ii, jj] <- pmax(col_targets[jj], eps)
  }

  empty_cols <- which(pos_cols & colSums(M) <= eps)

  for (j in empty_cols) {
    ii <- which(allowed[, j])
    M[ii, j] <- pmax(row_targets[ii], eps)
  }

  M[!allowed] <- 0
  rel_error <- Inf
  row_error <- Inf
  col_error <- Inf

  for (iter in seq_len(max_iter)) {
    col_sum <- colSums(M)

    for (j in which(pos_cols)) {
      if (col_sum[j] <= eps) {
        stop("IPF lost support for positive column ", j, ".")
      }

      M[, j] <- M[, j] * (col_targets[j] / col_sum[j])
    }

    M[, !pos_cols] <- 0
    M[!allowed] <- 0

    row_sum <- rowSums(M)

    if (any(pos_rows & row_sum <= eps)) {
      stop("IPF lost support for one or more positive rows.")
    }

    M[pos_rows, ] <- M[pos_rows, , drop = FALSE] *
      (row_targets[pos_rows] / row_sum[pos_rows])
    M[!pos_rows, ] <- 0
    M[!allowed] <- 0

    if (iter %% 20L == 0L || iter == max_iter) {
      row_error <- max(abs(rowSums(M) - row_targets))
      col_error <- max(abs(colSums(M) - col_targets))

      rel_error <- max(
        row_error / max(1, max(row_targets)),
        col_error / max(1, max(col_targets))
      )

      abs_error <- max(row_error, col_error)

      if ((is.finite(rel_error) && rel_error < tol) ||
          (is.finite(abs_error) && abs_error <= abs_tol)) {
        attr(M, "ipf_iter") <- iter
        attr(M, "ipf_error") <- rel_error
        attr(M, "ipf_abs_error") <- abs_error
        return(M)
      }
    }
  }

  repair <- repair_ipf_margins(
    M = M,
    allowed = allowed,
    row_targets = row_targets,
    col_targets = col_targets,
    eps = max(eps, 1e-12)
  )

  if (isTRUE(repair$success)) {
    repaired_mat <- repair$mat
    repaired_row_error <- repair$row_error
    repaired_col_error <- repair$col_error
    repaired_abs_error <- max(repaired_row_error, repaired_col_error)

    repaired_rel_error <- max(
      repaired_row_error / max(1, max(row_targets)),
      repaired_col_error / max(1, max(col_targets))
    )

    if ((is.finite(repaired_rel_error) && repaired_rel_error < tol) ||
        (is.finite(repaired_abs_error) && repaired_abs_error <= abs_tol) ||
        (is.finite(repaired_abs_error) && repaired_abs_error <= repair_abs_tol)) {
      attr(repaired_mat, "ipf_iter") <- max_iter
      attr(repaired_mat, "ipf_error") <- repaired_rel_error
      attr(repaired_mat, "ipf_abs_error") <- repaired_abs_error
      attr(repaired_mat, "ipf_repaired") <- TRUE
      return(repaired_mat)
    }
  }

  stop(
    "IPF did not converge after ", max_iter,
    " iterations. Relative error = ", signif(rel_error, 6),
    ", maximum row error = ", signif(row_error, 6),
    " MW, maximum column error = ", signif(col_error, 6),
    " MW, absolute tolerance = ", signif(abs_tol, 6), " MW. ",
    "Post-IPF repair row error = ", signif(repair$row_error, 6),
    " MW, post-IPF repair column error = ", signif(repair$col_error, 6), " MW."
  )
}


# 2. Read and clean input data --------------------------------------------

solar <- as.data.table(readRDS(solar_file))

required_solar_cols <- c("uid", "province_code", "capacity_2024")
missing_solar_cols <- setdiff(required_solar_cols, names(solar))

if (length(missing_solar_cols) > 0L) {
  stop("solar_pre_2024.rds is missing columns: ", paste(missing_solar_cols, collapse = ", "))
}

solar <- solar[, .(
  uid = trimws(as.character(uid)),
  province_code_6 = pad_code(province_code, 6),
  capacity_2024 = to_numeric_safe(capacity_2024)
)]

solar[, province_code_2 := substr(province_code_6, 1, 2)]
solar <- solar[uid != "" & !is.na(uid) & !is.na(province_code_2)]

if (any(!is.finite(solar$capacity_2024)) || any(solar$capacity_2024 < 0)) {
  stop("solar_pre_2024.rds contains missing, non-finite, or negative capacity_2024 values.")
}

uid_province_conflict <- solar[, .(n_province = uniqueN(province_code_6)), by = uid][n_province > 1L]

if (nrow(uid_province_conflict) > 0L) {
  stop(
    "Some uid values map to multiple provinces in solar_pre_2024.rds. Example uid: ",
    paste(head(uid_province_conflict$uid, 10), collapse = ", ")
  )
}

solar <- solar[, .(
  province_code_6 = province_code_6[1],
  province_code_2 = province_code_2[1],
  capacity_2024 = sum(capacity_2024)
), by = uid]

solar <- solar[capacity_2024 > 0]

cat("Solar grids used:", nrow(solar), "\n")
cat("Total 2024 capacity in solar_pre_2024:", sum(solar$capacity_2024), "MW\n")


inst_area <- as.data.table(readRDS(inst_area_file))

required_inst_cols <- c("uid", "province_code", "Inst_year", "area")
missing_inst_cols <- setdiff(required_inst_cols, names(inst_area))

if (length(missing_inst_cols) > 0L) {
  stop(
    "solar_pre_2024_instyear_area.rds is missing columns: ",
    paste(missing_inst_cols, collapse = ", ")
  )
}

inst_area <- inst_area[, .(
  uid = trimws(as.character(uid)),
  source_province_code_6 = pad_code(province_code, 6),
  Inst_year = suppressWarnings(as.integer(Inst_year)),
  area = to_numeric_safe(area)
)]

inst_area <- inst_area[uid != "" & !is.na(uid)]
inst_area[, period_id := year_to_period(Inst_year)]

# Construction-year evidence is retained even if its area is missing.
inst_uid_time <- inst_area[
  !is.na(period_id),
  .(earliest_period = min(period_id)),
  by = uid
]

inst_uid_area <- inst_area[
  is.finite(area) & area > 0,
  .(area_total_observed = sum(area)),
  by = uid
]

inst_uid_area_prov <- merge(
  inst_uid_area,
  solar[, .(uid, province_code_2)],
  by = "uid",
  all.x = TRUE
)

prov_area_median <- inst_uid_area_prov[
  !is.na(province_code_2) & is.finite(area_total_observed) & area_total_observed > 0,
  .(province_median_area = median(area_total_observed)),
  by = province_code_2
]

global_median_area <- median(
  inst_uid_area$area_total_observed[
    is.finite(inst_uid_area$area_total_observed) & inst_uid_area$area_total_observed > 0
  ],
  na.rm = TRUE
)

if (!is.finite(global_median_area) || global_median_area <= 0) {
  stop("No positive area value is available for area imputation.")
}

inst_period_area <- inst_area[
  !is.na(period_id) & is.finite(area) & area > 0,
  .(area_period = sum(area)),
  by = .(uid, period_id)
]

inst_period_wide <- dcast(
  inst_period_area,
  uid ~ period_id,
  value.var = "area_period",
  fill = 0
)

for (p in 1:4) {
  old_name <- as.character(p)
  new_name <- paste0("area_p", p)

  if (old_name %in% names(inst_period_wide)) {
    setnames(inst_period_wide, old_name, new_name)
  } else {
    inst_period_wide[, (new_name) := 0]
  }
}

inst_period_wide <- inst_period_wide[, c("uid", area_cols), with = FALSE]


capacity <- fread(capacity_file)
province_col <- names(capacity)[tolower(names(capacity)) == "province_code"][1]

if (is.na(province_col)) {
  stop("add_capacity_2024.csv must contain Province_code.")
}

setnames(capacity, province_col, "Province_code")

required_capacity_cols <- c(capacity_target_cols, "capacity_2024")
missing_capacity_cols <- setdiff(required_capacity_cols, names(capacity))

if (length(missing_capacity_cols) > 0L) {
  stop("add_capacity_2024.csv is missing columns: ", paste(missing_capacity_cols, collapse = ", "))
}

capacity[, province_code_2 := get_province_code_2(Province_code)]

for (cc in required_capacity_cols) {
  capacity[, (cc) := to_numeric_safe(get(cc))]
}

capacity <- capacity[!is.na(province_code_2)]

if (anyDuplicated(capacity$province_code_2)) {
  duplicate_codes <- unique(capacity$province_code_2[duplicated(capacity$province_code_2)])
  stop("Duplicate province rows in add_capacity_2024.csv: ", paste(duplicate_codes, collapse = ", "))
}

if (any(!is.finite(as.matrix(capacity[, ..required_capacity_cols]))) ||
    any(as.matrix(capacity[, ..required_capacity_cols]) < 0)) {
  stop("add_capacity_2024.csv contains missing, non-finite, or negative capacity targets.")
}


# 3. Build grid-level modeling table --------------------------------------

grid <- merge(solar, inst_period_wide, by = "uid", all.x = TRUE)
grid <- merge(grid, inst_uid_time, by = "uid", all.x = TRUE)
grid <- merge(grid, inst_uid_area, by = "uid", all.x = TRUE)
grid <- merge(grid, prov_area_median, by = "province_code_2", all.x = TRUE)

for (cc in area_cols) {
  grid[is.na(get(cc)), (cc) := 0]
}

grid[, has_known_instyear := !is.na(earliest_period)]
grid[, area_known_sum := rowSums(.SD), .SDcols = area_cols]
grid[, area_imputed := !is.finite(area_total_observed) | area_total_observed <= 0]

grid[, area_imputation_source := fifelse(
  !area_imputed,
  "observed",
  fifelse(
    is.finite(province_median_area) & province_median_area > 0,
    "province_median",
    "global_median"
  )
)]

grid[, area_proxy := area_total_observed]
grid[area_imputed & is.finite(province_median_area) & province_median_area > 0,
     area_proxy := province_median_area]
grid[!is.finite(area_proxy) | area_proxy <= 0, area_proxy := global_median_area]

grid[, c("area_total_observed", "province_median_area") := NULL]

cat("Grids with known construction year:", sum(grid$has_known_instyear), "\n")
cat("Grids without known construction year:", sum(!grid$has_known_instyear), "\n")
cat("Grids with imputed area:", sum(grid$area_imputed), "\n")
print(grid[, .N, by = area_imputation_source][order(area_imputation_source)])


# 4. Hard input consistency checks ---------------------------------------

province_list <- sort(unique(grid$province_code_2))
missing_capacity_provinces <- setdiff(province_list, capacity$province_code_2)

if (length(missing_capacity_provinces) > 0L) {
  stop(
    "No provincial capacity target for: ",
    paste(missing_capacity_provinces, collapse = ", ")
  )
}

extra_capacity_provinces <- setdiff(capacity$province_code_2, province_list)

if (length(extra_capacity_provinces) > 0L) {
  warning(
    "Capacity rows without positive-capacity solar grids will be ignored: ",
    paste(extra_capacity_provinces, collapse = ", ")
  )
}

prov_grid_sum <- grid[, .(
  grid_capacity_2024 = sum(capacity_2024),
  n_grid = .N,
  n_known_instyear = sum(has_known_instyear),
  n_area_imputed = sum(area_imputed)
), by = province_code_2]

capacity_check <- merge(
  capacity,
  prov_grid_sum,
  by = "province_code_2",
  all.y = TRUE
)

capacity_check[, target_period_total := rowSums(.SD), .SDcols = capacity_target_cols]
capacity_check[, diff_grid_vs_period_target := grid_capacity_2024 - target_period_total]
capacity_check[, diff_grid_vs_capacity_2024 := grid_capacity_2024 - capacity_2024]
capacity_check[, diff_period_target_vs_capacity_2024 := target_period_total - capacity_2024]

bad_input <- capacity_check[
  outside_tolerance(grid_capacity_2024, target_period_total) |
    outside_tolerance(grid_capacity_2024, capacity_2024) |
    outside_tolerance(target_period_total, capacity_2024)
]

if (nrow(bad_input) > 0L) {
  print(bad_input[, .(
    province_code_2,
    grid_capacity_2024,
    target_period_total,
    capacity_2024,
    diff_grid_vs_period_target,
    diff_grid_vs_capacity_2024,
    diff_period_target_vs_capacity_2024
  )])

  stop(
    "Input capacity consistency check failed. For every province, grid totals, ",
    "period-target totals, and CSV capacity_2024 must agree."
  )
}

cat("Provincial input capacity consistency checks passed.\n")


# 5. Monte Carlo period allocation by province ---------------------------

result_list <- vector("list", length(province_list))
names(result_list) <- province_list

pb <- txtProgressBar(min = 0, max = length(province_list) * n_mc, style = 3)
pb_i <- 0L

for (pp in province_list) {
  grid_p <- grid[province_code_2 == pp]
  cap_p <- capacity[province_code_2 == pp]

  if (nrow(cap_p) != 1L) {
    stop("Province ", pp, " has ", nrow(cap_p), " capacity rows; exactly one is required.")
  }

  col_targets <- as.numeric(cap_p[, ..capacity_target_cols])
  row_targets <- grid_p$capacity_2024

  if (outside_tolerance(sum(row_targets), sum(col_targets))) {
    stop(
      "Province ", pp,
      " target mismatch: grid sum = ", sum(row_targets),
      ", period sum = ", sum(col_targets)
    )
  }

  n_p <- nrow(grid_p)
  sum_mat <- matrix(0, nrow = n_p, ncol = 4)
  start_count_mat <- matrix(0L, nrow = n_p, ncol = 4)

  for (mc in seq_len(n_mc)) {
    start_period <- draw_start_periods(
      dt = grid_p,
      col_targets = col_targets,
      province_code = pp,
      allow_known_year_relaxation = allow_known_year_relaxation
    )

    start_count_mat[cbind(seq_len(n_p), start_period)] <-
      start_count_mat[cbind(seq_len(n_p), start_period)] + 1L

    seed_info <- make_initial_seed(
      dt = grid_p,
      col_targets = col_targets,
      start_period = start_period,
      beta = beta
    )

    fit_mat <- ipf_fit(
      seed_mat = seed_info$seed_mat,
      allowed_mat = seed_info$allowed_mat,
      row_targets = row_targets,
      col_targets = col_targets,
      max_iter = ipf_max_iter,
      tol = ipf_tol,
      abs_tol = ipf_abs_tol,
      repair_abs_tol = ipf_repair_abs_tol
    )

    # A defensive check ensures no construction-year structural zero was
    # reopened by future code changes.
    forbidden_values <- fit_mat[!seed_info$allowed_mat]
    forbidden_error <- if (length(forbidden_values) == 0L) {
      0
    } else {
      max(abs(forbidden_values), na.rm = TRUE)
    }

    if (is.finite(forbidden_error) && forbidden_error > final_abs_tol) {
      stop(
        "Province ", pp, ", Monte Carlo run ", mc,
        " allocated capacity to a forbidden pre-construction period."
      )
    }

    sum_mat <- sum_mat + fit_mat
    pb_i <- pb_i + 1L

    if (pb_i %% 10L == 0L || pb_i == length(province_list) * n_mc) {
      setTxtProgressBar(pb, pb_i)
    }
  }

  mean_mat <- sum_mat / n_mc

  # The final expected-value fit uses the support actually explored by the
  # Monte Carlo runs. This is important when known construction-year constraints
  # have to be relaxed for a province: otherwise the final strict fit would
  # re-impose an infeasible hard mask and fail again.
  final_start_period <- apply(
    start_count_mat > 0L,
    1L,
    function(x) {
      idx <- which(x)
      if (length(idx) == 0L) 4L else idx[1]
    }
  )

  final_allowed_mat <- outer(
    final_start_period,
    1:4,
    FUN = function(st, p) st <= p
  )
  final_allowed_mat <- final_allowed_mat &
    matrix(col_targets > 0, nrow = n_p, ncol = 4, byrow = TRUE)

  final_mat <- ipf_fit(
    seed_mat = mean_mat,
    allowed_mat = final_allowed_mat,
    row_targets = row_targets,
    col_targets = col_targets,
    max_iter = final_ipf_max_iter,
    tol = final_ipf_tol,
    abs_tol = final_ipf_abs_tol,
    repair_abs_tol = final_ipf_abs_tol
  )

  start_prob_mat <- start_count_mat / n_mc
  start_prob_dt <- as.data.table(start_prob_mat)
  allocation_dt <- as.data.table(final_mat)
  setnames(start_prob_dt, start_prob_cols)
  setnames(allocation_dt, period_output_cols)

  final_dt <- cbind(
    grid_p[, .(
      uid,
      province_code = province_code_6,
      province_code_2,
      capacity_2024,
      has_known_instyear,
      earliest_period,
      area_proxy,
      area_imputed,
      area_imputation_source,
      area_p1,
      area_p2,
      area_p3,
      area_p4
    )],
    start_prob_dt,
    allocation_dt
  )

  final_dt[, period_sum_MW := rowSums(.SD), .SDcols = period_output_cols]
  final_dt[, grid_capacity_diff_MW := period_sum_MW - capacity_2024]

  final_dt[, known_year_relaxed_probability := 0]
  final_dt[, pre_observed_year_allocation_MW := 0]

  relaxed_known_rows <- which(
    final_dt$has_known_instyear &
      !is.na(final_dt$earliest_period) &
      final_dt$earliest_period > 1L
  )

  if (length(relaxed_known_rows) > 0L) {
    for (ii in relaxed_known_rows) {
      earlier_start_prob_cols <- start_prob_cols[seq_len(final_dt$earliest_period[ii] - 1L)]
      earlier_capacity_cols <- period_output_cols[seq_len(final_dt$earliest_period[ii] - 1L)]

      final_dt[ii, known_year_relaxed_probability := rowSums(.SD), .SDcols = earlier_start_prob_cols]
      final_dt[ii, pre_observed_year_allocation_MW := rowSums(.SD), .SDcols = earlier_capacity_cols]
    }
  }

  result_list[[pp]] <- final_dt

  rm(
    sum_mat, start_count_mat, start_prob_mat, start_prob_dt, allocation_dt,
    mean_mat, final_mat, final_allowed_mat, final_dt, grid_p
  )
  gc()
}

close(pb)


# 6. Combine and hard final checks ---------------------------------------

result <- rbindlist(result_list, use.names = TRUE)
result[, period_sum_MW := rowSums(.SD), .SDcols = period_output_cols]
result[, grid_capacity_diff_MW := period_sum_MW - capacity_2024]

allocation_mat <- as.matrix(result[, ..period_output_cols])

if (any(!is.finite(allocation_mat))) {
  stop("Final allocation contains non-finite values.")
}

min_allocation <- min(allocation_mat)

if (min_allocation < -final_abs_tol) {
  stop("Final allocation contains negative capacity: minimum = ", min_allocation, " MW.")
}

# Remove harmless floating-point negatives before the final margin checks.
allocation_mat[allocation_mat < 0 & allocation_mat >= -final_abs_tol] <- 0
result[, (period_output_cols) := as.data.table(allocation_mat)]
result[, period_sum_MW := rowSums(.SD), .SDcols = period_output_cols]
result[, grid_capacity_diff_MW := period_sum_MW - capacity_2024]

max_grid_error <- max(abs(result$grid_capacity_diff_MW))
grid_error_tol <- max(final_abs_tol, final_rel_tol * max(result$capacity_2024))

if (!is.finite(max_grid_error) || max_grid_error > grid_error_tol) {
  stop(
    "Final grid-level capacity constraint failed: maximum error = ",
    signif(max_grid_error, 12), " MW; tolerance = ",
    signif(grid_error_tol, 12), " MW."
  )
}

# Known construction years are hard constraints only when the provincial margins
# are feasible under that interpretation. If allow_known_year_relaxation = TRUE,
# pre-observed-year allocation is permitted only where the Monte Carlo support
# assignment had to relax the observed earliest period. The probability of this
# relaxation is reported in known_year_relaxed_probability.
known_violation_max <- 0

for (p in 1:4) {
  bad_rows <- which(
    result$has_known_instyear &
      !is.na(result$earliest_period) &
      p < result$earliest_period
  )

  if (length(bad_rows) > 0L) {
    known_violation_max <- max(
      known_violation_max,
      max(abs(allocation_mat[bad_rows, p]))
    )
  }
}

if (!isTRUE(allow_known_year_relaxation) && known_violation_max > final_abs_tol) {
  stop(
    "Known construction-year constraint failed: maximum pre-construction ",
    "allocation = ", signif(known_violation_max, 12), " MW."
  )
}

if (isTRUE(allow_known_year_relaxation) && known_violation_max > final_abs_tol) {
  cat(
    "Known-year relaxation used. Maximum allocation before the observed earliest period:",
    signif(known_violation_max, 12), "MW\n"
  )
}

prov_alloc_check <- result[, .(
  allocated_capacity_2010_or_before_MW = sum(capacity_2010_or_before_MW),
  allocated_add_2011_2015_MW = sum(add_2011_2015_MW),
  allocated_add_2016_2020_MW = sum(add_2016_2020_MW),
  allocated_add_2021_2024_MW = sum(add_2021_2024_MW),
  allocated_capacity_2024_MW = sum(capacity_2024),
  n_grid = .N,
  n_known_instyear = sum(has_known_instyear),
  n_area_imputed = sum(area_imputed),
  n_known_year_relaxed = sum(known_year_relaxed_probability > 0),
  pre_observed_year_allocation_MW = sum(pre_observed_year_allocation_MW)
), by = province_code_2]

target_check <- capacity[province_code_2 %in% province_list, .(
  province_code_2,
  target_capacity_2010_or_before_MW = capacity_2010,
  target_add_2011_2015_MW = add_2015,
  target_add_2016_2020_MW = add_2020,
  target_add_2021_2024_MW = add_2024,
  target_capacity_2024_MW = capacity_2024
)]

check <- merge(target_check, prov_alloc_check, by = "province_code_2", all = TRUE)

check[, diff_capacity_2010_or_before_MW :=
        allocated_capacity_2010_or_before_MW - target_capacity_2010_or_before_MW]
check[, diff_add_2011_2015_MW :=
        allocated_add_2011_2015_MW - target_add_2011_2015_MW]
check[, diff_add_2016_2020_MW :=
        allocated_add_2016_2020_MW - target_add_2016_2020_MW]
check[, diff_add_2021_2024_MW :=
        allocated_add_2021_2024_MW - target_add_2021_2024_MW]
check[, diff_capacity_2024_MW :=
        allocated_capacity_2024_MW - target_capacity_2024_MW]

period_diff_cols <- c(
  "diff_capacity_2010_or_before_MW",
  "diff_add_2011_2015_MW",
  "diff_add_2016_2020_MW",
  "diff_add_2021_2024_MW",
  "diff_capacity_2024_MW"
)

if (any(!is.finite(as.matrix(check[, ..period_diff_cols])))) {
  stop("Final province check contains missing or non-finite differences.")
}

max_province_error <- max(abs(as.matrix(check[, ..period_diff_cols])))
target_value_cols <- setdiff(names(target_check), "province_code_2")
province_target_max <- max(as.matrix(target_check[, ..target_value_cols]))
province_error_tol <- max(final_abs_tol, final_rel_tol * province_target_max)

if (max_province_error > province_error_tol) {
  stop(
    "Final province-level capacity constraint failed: maximum error = ",
    signif(max_province_error, 12), " MW; tolerance = ",
    signif(province_error_tol, 12), " MW."
  )
}

check[, max_abs_period_error_MW :=
        do.call(pmax, c(lapply(.SD, abs), na.rm = TRUE)),
      .SDcols = period_diff_cols]
check[, all_constraints_pass := max_abs_period_error_MW <= province_error_tol]

cat("\nMaximum grid-level capacity error:", max_grid_error, "MW\n")
cat("Maximum province-level allocation error:", max_province_error, "MW\n")
cat("Maximum known pre-construction allocation:", known_violation_max, "MW\n")
cat("All hard constraints passed.\n")


# 7. Save only after every hard check passes ------------------------------

saveRDS(result, out_rds)
fwrite(result, out_csv)
fwrite(check, out_check_csv)

cat("\nSaved allocation result to:\n")
cat(out_rds, "\n")
cat(out_csv, "\n")

cat("\nSaved provincial check table to:\n")
cat(out_check_csv, "\n")

cat("\nDone.\n")
