args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript train_pu_bagging.R <input-directory> <output-directory>")

library(progress)
library(mlr3)
library(mlr3verse)
library(mlr3extralearners)
library(tidyverse)
library(data.table)

# 1. Input and output paths ----------------------------------------------------

data_dir <- normalizePath(args[1L], mustWork = TRUE)
out_dir <- args[2L]

training_cutoff <- 2023L
train_file <- file.path(data_dir, "train_data_2023.rds")

years_to_predict <- seq(2025, 2060, by = 5)

predict_files <- file.path(
  data_dir,
  paste0("predict_", years_to_predict, ".rds")
)

names(predict_files) <- as.character(years_to_predict)

missing_files <- c(train_file, predict_files)[!file.exists(c(train_file, predict_files))]

if (length(missing_files) > 0) {
  stop("Required input files are missing:\n", paste(missing_files, collapse = "\n"))
}

# 2. Resume controls ----------------------------------------------------------

# Set TRUE to refit models already in the run directory.
force_retrain_models <- FALSE

# Set TRUE to regenerate cached predictions for each bag and year.
force_repredict_bags <- FALSE

# Set TRUE to rebuild existing yearly results.
force_rebuild_results <- FALSE

# 3. Output directories -------------------------------------------------------

model_dir <- file.path(out_dir, "trained_models_2023")
bag_uid_dir <- file.path(out_dir, "bag_negative_uid_2023")
pred_cache_dir <- file.path(out_dir, "prediction_cache")


levels_file <- file.path(out_dir, "factor_levels_train2023.rds")

# 4. Model features -----------------------------------------------------------

feature_cols <- c(
  "LULC",
  "rsds", "slope", "dem", "aspect",
  "GDP", "hurs", "Population",
  "tas", "tasmax", "tasmin", "windspeed",
  "policy_score",
  "province_code", "city_code", "county_code"
)

target_col <- "if_solar"
group_col  <- "province_code"

target_levels <- c("0", "1")

# 5. Helper functions ---------------------------------------------------------

normalize_policy_col <- function(df) {
  
  if (!"policy_score" %in% names(df)) {
    
    if ("policy_score.y" %in% names(df)) {
      df <- df %>%
        rename(policy_score = policy_score.y)
    } else if ("policy_score.x" %in% names(df)) {
      df <- df %>%
        rename(policy_score = policy_score.x)
    }
  }
  
  df %>%
    select(-any_of(c("policy_score.x", "policy_score.y")))
}

check_cols <- function(df, need_cols, data_name) {
  
  miss_cols <- setdiff(need_cols, names(df))
  
  if (length(miss_cols) > 0) {
    stop(
      data_name,
      " is missing these columns: ",
      paste(miss_cols, collapse = ", ")
    )
  }
}

get_levels <- function(x) {
  sort(unique(as.character(x[!is.na(x)])))
}

fix_types <- function(df,
                      province_levels,
                      city_levels,
                      county_levels,
                      lulc_levels,
                      target_levels = c("0", "1")) {
  
  df <- df %>%
    mutate(
      uid = as.character(uid),
      province_code = factor(as.character(province_code), levels = province_levels),
      city_code = factor(as.character(city_code), levels = city_levels),
      county_code = factor(as.character(county_code), levels = county_levels),
      LULC = factor(as.character(LULC), levels = lulc_levels)
    )
  
  if ("if_solar" %in% names(df)) {
    df <- df %>%
      mutate(
        if_solar = factor(as.character(if_solar), levels = target_levels)
      )
  }
  
  df
}

sample_neg_by_group <- function(df, group_var, n_total) {
  
  if (n_total >= nrow(df)) return(df)
  
  group_info <- df %>%
    count(.data[[group_var]], name = "N_group") %>%
    mutate(
      prop = N_group / sum(N_group),
      raw_n = prop * n_total,
      n_draw = floor(raw_n),
      frac = raw_n - n_draw
    )
  
  remainder <- n_total - sum(group_info$n_draw)
  
  if (remainder > 0) {
    add_idx <- order(group_info$frac, decreasing = TRUE)[seq_len(remainder)]
    group_info$n_draw[add_idx] <- group_info$n_draw[add_idx] + 1L
  }
  
  group_info <- group_info %>%
    mutate(
      n_draw = pmin(n_draw, N_group)
    )
  
  sampled <- df %>%
    left_join(
      group_info %>% select(all_of(group_var), n_draw),
      by = group_var
    ) %>%
    group_by(.data[[group_var]]) %>%
    group_modify(~ slice_sample(.x, n = unique(.x$n_draw), replace = FALSE)) %>%
    ungroup() %>%
    select(-n_draw)
  
  shortfall <- n_total - nrow(sampled)
  
  if (shortfall > 0) {
    
    remaining_unlabeled <- anti_join(df, sampled, by = "uid")
    
    if (nrow(remaining_unlabeled) > 0) {
      remaining_n <- min(shortfall, nrow(remaining_unlabeled))
      sampled_remaining <- slice_sample(remaining_unlabeled, n = remaining_n, replace = FALSE)
      sampled <- bind_rows(sampled, sampled_remaining)
    }
  }
  
  sampled
}

calc_sd_from_sum <- function(sum_x, sum_x2, n_x) {
  
  mean_x <- ifelse(n_x > 0, sum_x / n_x, NA_real_)
  var_x <- (sum_x2 - n_x * mean_x^2) / (n_x - 1)
  
  out <- sqrt(pmax(var_x, 0))
  out[n_x <= 1] <- NA_real_
  
  out
}

# 6. Read the through-2023 training data ---------------------------------------

cat("Reading training data: ", train_file, "\n", sep = "")

train_data <- readRDS(train_file) %>%
  as_tibble() %>%
  normalize_policy_col()

check_cols(
  train_data,
  need_cols = c("uid", feature_cols, target_col),
  data_name = "train_data_2023.rds"
)

if (anyNA(train_data$uid) || anyDuplicated(train_data$uid) > 0) {
  stop("Missing or duplicate grid IDs in the training table.")
}

# Check the cutoff when the prepared table retains the installation year.
if ("Inst_year" %in% names(train_data)) {
  years <- suppressWarnings(as.numeric(as.character(train_data$Inst_year)))
  invalid_years <- !is.na(train_data$Inst_year) & !is.finite(years)
  if (any(invalid_years) || any(years > training_cutoff, na.rm = TRUE)) {
    stop("The training table must contain installation years through 2023.")
  }
}

signature_file <- file.path(out_dir, "training_input_signature.rds")
signature <- list(
  training_cutoff = training_cutoff,
  training_sha256 = digest::digest(file = train_file, algo = "sha256")
)
if (file.exists(signature_file)) {
  if (!identical(readRDS(signature_file), signature)) {
    stop("The saved run uses a different training input. Choose a new output directory.")
  }
} else {
  existing_outputs <- c(model_dir, bag_uid_dir, pred_cache_dir, levels_file,
                        file.path(out_dir, paste0("result_", years_to_predict, ".rds")))
  if (any(file.exists(existing_outputs))) {
    stop("Existing model or prediction files have no matching training signature. Choose a new output directory.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(signature, signature_file)
}

dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(bag_uid_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pred_cache_dir, recursive = TRUE, showWarnings = FALSE)

# 7. Learn factor levels from the through-2023 training data -------------------

province_levels <- get_levels(train_data$province_code)
city_levels     <- get_levels(train_data$city_code)
county_levels   <- get_levels(train_data$county_code)
lulc_levels     <- get_levels(train_data$LULC)

factor_levels <- list(
  province_levels = province_levels,
  city_levels = city_levels,
  county_levels = county_levels,
  lulc_levels = lulc_levels
)
saveRDS(factor_levels, levels_file)
cat("Saved factor levels: ", levels_file, "\n", sep = "")

# 8. Set training data types ---------------------------------------------------

train_data <- fix_types(
  train_data,
  province_levels = province_levels,
  city_levels = city_levels,
  county_levels = county_levels,
  lulc_levels = lulc_levels,
  target_levels = target_levels
)

train_pos <- train_data %>%
  filter(if_solar == "1")

train_neg <- train_data %>%
  filter(if_solar == "0")

cat("\n========== Training data summary ==========\n")
cat("Training rows: ", nrow(train_data), "\n")
cat("Positive training rows: ", nrow(train_pos), "\n")
cat("Unlabeled training rows: ", nrow(train_neg), "\n\n")

if (nrow(train_pos) == 0) {
  stop("No positive training rows (if_solar == 1).")
}

if (nrow(train_neg) == 0) {
  stop("No unlabeled training rows (if_solar == 0).")
}

# 9. Load or sample unlabeled grid IDs for each bag ----------------------------

set.seed(123)

B <- 10
neg_take <- 10 * nrow(train_pos)

cat("========== PU-bagging settings ==========\n")
cat("Number of bags: ", B, "\n")
cat("Positive rows used in every bag: ", nrow(train_pos), "\n")
cat("Unlabeled rows requested per bag: ", neg_take, "\n\n")

bag_neg_uid_files <- file.path(
  bag_uid_dir,
  paste0("bag_", seq_len(B), "_negative_uid.rds")
)

bag_neg_uid_list <- vector("list", B)

for (i in seq_len(B)) {
  
  if (file.exists(bag_neg_uid_files[i])) {
    
    cat("Reading cached unlabeled grid IDs for bag ", i, ": ", bag_neg_uid_files[i], "\n", sep = "")
    
    bag_neg_uid_list[[i]] <- readRDS(bag_neg_uid_files[i]) %>%
      mutate(uid = as.character(uid)) %>%
      distinct(uid)
    
  } else {
    
    cat("Sampling unlabeled grid IDs for bag ", i, ".\n", sep = "")
    
    sampled_neg_i <- sample_neg_by_group(train_neg, group_col, neg_take)
    
    bag_neg_uid_list[[i]] <- sampled_neg_i %>%
      distinct(uid)
    
    saveRDS(bag_neg_uid_list[[i]], bag_neg_uid_files[i])
    
    cat("Saved unlabeled grid IDs for bag ", i, ": ", bag_neg_uid_files[i], "\n", sep = "")
    
    rm(sampled_neg_i)
    gc()
  }
}

cat("\n========== Unlabeled grid count by bag ==========\n")

for (i in seq_len(B)) {
  cat(
    "Bag ", i,
    " | Unlabeled grid IDs: ", nrow(bag_neg_uid_list[[i]]),
    "\n",
    sep = ""
  )
}

# 10. Fit or load the bag models -----------------------------------------------

model_files <- file.path(
  model_dir,
  paste0("bag_model_", seq_len(B), ".rds")
)

pb_train <- progress_bar$new(
  total = B,
  clear = FALSE,
  show_after = 0,
  force = TRUE,
  format = "Train Bag :current/:total [:bar] :percent | elapsed: :elapsed | eta: :eta"
)

cat("\n========== Loading or training PU-bagging models ==========\n")

for (i in seq_len(B)) {
  
  if (file.exists(model_files[i]) && !force_retrain_models) {
    
    cat("\nBag ", i, "/", B, " model already exists: ", model_files[i], "\n", sep = "")
    pb_train$tick()
    next
  }
  
  start_time_i <- Sys.time()
  
  cat("\n========== Training bag ", i, "/", B, " ==========\n", sep = "")
  cat("Current time: ", format(start_time_i, "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
  flush.console()
  
  bag_neg_i <- train_neg %>%
    semi_join(bag_neg_uid_list[[i]], by = "uid")
  
  bag_train_i <- bind_rows(train_pos, bag_neg_i)
  
  cat("Positive rows in this bag: ", sum(bag_train_i$if_solar == "1"), "\n", sep = "")
  cat("Unlabeled rows in this bag: ", sum(bag_train_i$if_solar == "0"), "\n", sep = "")
  cat("Total training rows in this bag: ", nrow(bag_train_i), "\n", sep = "")
  
  train_df_i <- bag_train_i %>%
    select(all_of(c(feature_cols, target_col)))
  
  task_train_i <- TaskClassif$new(
    id = paste0("train_2023_bag_", i),
    backend = train_df_i,
    target = target_col
  )
  
  learner_i <- lrn(
    "classif.ranger",
    predict_type = "prob",
    num.trees = 500,
    mtry = max(1, floor(sqrt(length(feature_cols)))),
    min.node.size = 5,
    importance = "impurity",
    num.threads = 64
  )
  
  learner_i$train(task_train_i)
  
  saveRDS(learner_i, model_files[i])
  
  end_time_i <- Sys.time()
  cost_i <- round(as.numeric(difftime(end_time_i, start_time_i, units = "mins")), 2)
  
  pb_train$tick()
  
  cat("\nBag ", i, "/", B, " trained in ", cost_i, " min.\n", sep = "")
  cat("Saved model: ", model_files[i], "\n", sep = "")
  flush.console()
  
  rm(bag_neg_i, bag_train_i, train_df_i, task_train_i, learner_i)
  gc()
}

# 11. Verify that all bag models exist -----------------------------------------

missing_model_files <- model_files[!file.exists(model_files)]

if (length(missing_model_files) > 0) {
  stop(
    "The following fitted bag models are missing:\n",
    paste(missing_model_files, collapse = "\n")
  )
}

cat("\nAll bag models are ready.\n")

# 12. Score each year and cache bag-level predictions --------------------------

cat("\n========== Scoring future years ==========\n")

for (yy in years_to_predict) {
  
  year_start_time <- Sys.time()
  
  result_file <- file.path(out_dir, paste0("result_", yy, ".rds"))
  
  if (file.exists(result_file) && !force_rebuild_results) {
    cat(
      "\nYear ", yy,
      " results already exist: ",
      result_file,
      "\n",
      sep = ""
    )
    next
  }
  
  cat("\n\n##################################################\n")
  cat("Scoring year: ", yy, "\n", sep = "")
  cat("Prediction input: ", predict_files[as.character(yy)], "\n", sep = "")
  cat("Start time: ", format(year_start_time, "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
  cat("##################################################\n")
  flush.console()
  
  year_cache_dir <- file.path(pred_cache_dir, paste0("predict_", yy))
  dir.create(year_cache_dir, recursive = TRUE, showWarnings = FALSE)
  
  predict_data <- readRDS(predict_files[as.character(yy)]) %>%
    as_tibble() %>%
    normalize_policy_col()
  
  check_cols(
    predict_data,
    need_cols = c("uid", feature_cols),
    data_name = paste0("predict_", yy, ".rds")
  )
  
  if (anyDuplicated(predict_data$uid) > 0) {
    stop("Duplicate grid IDs in predict_", yy, ".rds.")
  }
  
  allowed_levels <- list(province_code = province_levels, city_code = city_levels,
                         county_code = county_levels, LULC = lulc_levels)
  for (feature in names(allowed_levels)) {
    observed <- unique(as.character(predict_data[[feature]]))
    unseen <- setdiff(observed[!is.na(observed)], allowed_levels[[feature]])
    if (length(unseen) > 0L) {
      stop("Unseen ", feature, " levels in prediction year ", yy, ": ", paste(unseen, collapse = ", "))
    }
  }
  
  predict_data <- fix_types(
    predict_data,
    province_levels = province_levels,
    city_levels = city_levels,
    county_levels = county_levels,
    lulc_levels = lulc_levels,
    target_levels = target_levels
  )
  
  n_not_in_train_neg <- predict_data %>%
    anti_join(train_neg %>% distinct(uid), by = "uid") %>%
    nrow()
  
  if (n_not_in_train_neg > 0) {
    warning(
      "predict_", yy, ".rds has ",
      n_not_in_train_neg,
      " grid IDs outside the unlabeled set in the through-2023 training table."
    )
  }
  
  cat("Prediction cells in this year: ", nrow(predict_data), "\n", sep = "")
  
  pred_bag_files <- file.path(
    year_cache_dir,
    paste0("pred_", yy, "_bag_", seq_len(B), ".rds")
  )
  
  pb_pred <- progress_bar$new(
    total = B,
    clear = FALSE,
    show_after = 0,
    force = TRUE,
    format = paste0("Predict ", yy, " Bag :current/:total [:bar] :percent | elapsed: :elapsed | eta: :eta")
  )
  
  for (i in seq_len(B)) {
    
    if (file.exists(pred_bag_files[i]) && !force_repredict_bags) {
      
      cat(
        "\nYear ", yy,
        " | Bag ", i, "/", B,
        " cached predictions already exist: ",
        pred_bag_files[i],
        "\n",
        sep = ""
      )
      
      pb_pred$tick()
      next
    }
    
    start_time_i <- Sys.time()
    
    cat("\n---------- Year ", yy, " | Bag ", i, "/", B, " scoring ----------\n", sep = "")
    cat("Current time: ", format(start_time_i, "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
    flush.console()
    
    learner_i <- readRDS(model_files[i])
    
    # Score grids outside this bag's sampled unlabeled training set.
    predict_df_i <- predict_data %>%
      anti_join(bag_neg_uid_list[[i]], by = "uid")
    
    predict_uid_i <- predict_df_i$uid
    
    cat("Prediction cells in this year: ", nrow(predict_data), "\n", sep = "")
    cat("Training unlabeled grid IDs excluded for this bag: ", nrow(bag_neg_uid_list[[i]]), "\n", sep = "")
    cat("Grid IDs scored by this bag: ", nrow(predict_df_i), "\n", sep = "")
    
    pred_i <- learner_i$predict_newdata(
      predict_df_i %>%
        select(all_of(feature_cols))
    )
    
    pred_df_i <- tibble(
      uid = predict_uid_i,
      province_code = predict_df_i$province_code,
      prob = pred_i$prob[, "1"]
    ) %>%
      group_by(province_code) %>%
      mutate(
        rank_in_province = rank(-prob, ties.method = "average")
      ) %>%
      ungroup() %>%
      select(uid, province_code, prob, rank_in_province)
    
    saveRDS(pred_df_i, pred_bag_files[i])
    
    end_time_i <- Sys.time()
    cost_i <- round(as.numeric(difftime(end_time_i, start_time_i, units = "mins")), 2)
    
    pb_pred$tick()
    
    cat("\nYear ", yy, " | Bag ", i, "/", B, " scored in ", cost_i, " min.\n", sep = "")
    cat("Saved prediction cache: ", pred_bag_files[i], "\n", sep = "")
    flush.console()
    
    rm(learner_i, predict_df_i, pred_i, pred_df_i)
    gc()
  }
  
  # 13. Check all bag prediction files for this year ---------------------------
  
  missing_pred_bag_files <- pred_bag_files[!file.exists(pred_bag_files)]
  
  if (length(missing_pred_bag_files) > 0) {
    stop(
      "Year ", yy, " has missing bag prediction files:\n",
      paste(missing_pred_bag_files, collapse = "\n")
    )
  }
  
  # 14. Pool bag predictions for this year -------------------------------------
  
  cat("\n========== Pooling bag predictions for year ", yy, " ==========\n", sep = "")
  
  predict_uid_all <- predict_data$uid
  uid_to_row <- setNames(seq_along(predict_uid_all), predict_uid_all)
  
  n_predict <- nrow(predict_data)
  
  prob_sum  <- numeric(n_predict)
  prob_sum2 <- numeric(n_predict)
  rank_sum  <- numeric(n_predict)
  n_pred    <- integer(n_predict)
  
  for (i in seq_len(B)) {
    
    cat("Pooling year ", yy, " | Bag ", i, "/", B, "\n", sep = "")
    
    pred_df_i <- readRDS(pred_bag_files[i]) %>%
      mutate(uid = as.character(uid))
    
    rows <- uid_to_row[pred_df_i$uid]
    
    prob_sum[rows]  <- prob_sum[rows] + pred_df_i$prob
    prob_sum2[rows] <- prob_sum2[rows] + pred_df_i$prob^2
    rank_sum[rows]  <- rank_sum[rows] + pred_df_i$rank_in_province
    n_pred[rows]    <- n_pred[rows] + 1L
    
    rm(pred_df_i)
    gc()
  }
  
  model_prob_mean <- ifelse(n_pred > 0, prob_sum / n_pred, NA_real_)
  model_prob_sd   <- calc_sd_from_sum(prob_sum, prob_sum2, n_pred)
  model_rank_mean <- ifelse(n_pred > 0, rank_sum / n_pred, NA_real_)
  
  result_year <- predict_data %>%
    mutate(
      model_prob_mean = model_prob_mean,
      model_prob_sd = model_prob_sd,
      model_rank_mean = model_rank_mean,
      n_model_predicted = n_pred
    ) %>%
    group_by(province_code) %>%
    mutate(
      model_rank = rank(model_rank_mean, ties.method = "average", na.last = "keep")
    ) %>%
    ungroup() %>%
    arrange(province_code, model_rank)
  
  saveRDS(result_year, result_file)
  
  year_end_time <- Sys.time()
  cost_year <- round(as.numeric(difftime(year_end_time, year_start_time, units = "mins")), 2)
  
  cat("\n========== Year ", yy, " prediction complete ==========\n", sep = "")
  cat("Saved yearly result: ", result_file, "\n", sep = "")
  cat("Year ", yy, " elapsed time: ", cost_year, " min\n", sep = "")
  
  cat("\nn_model_predicted summary：\n")
  print(summary(result_year$n_model_predicted))
  
  cat("\nmodel_prob_mean summary：\n")
  print(summary(result_year$model_prob_mean))
  
  cat("\nmodel_rank summary：\n")
  print(summary(result_year$model_rank))
  
  rm(
    predict_data,
    result_year,
    prob_sum,
    prob_sum2,
    rank_sum,
    n_pred,
    model_prob_mean,
    model_prob_sd,
    model_rank_mean
  )
  gc()
}

cat("\nScoring complete for all years.\n")
cat("Yearly results directory: ", out_dir, "\n", sep = "")
cat("Model directory: ", model_dir, "\n", sep = "")
cat("Bag unlabeled grid-ID directory: ", bag_uid_dir, "\n", sep = "")
cat("Prediction cache directory: ", pred_cache_dir, "\n", sep = "")
