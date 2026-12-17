# Repeated province-stratified negative sampling and 10-fold CV
#
# In each repetition:
#   1. Retain all positive grids.
#   2. Sample exactly 10 times as many negative grids nationally.
#   3. Allocate negative samples among provinces according to the
#      provincial distribution of positive grids.
#   4. If a province does not contain enough negative grids, use all
#      available negatives in that province and redistribute the deficit
#      to provinces with sufficient remaining negative grids.
#   5. Perform stratified 10-fold cross-validation.
#   6. Average the 10 folds for each model.
#
# Repeat the whole process 10 times.
#
# Final results:
#   mean  = mean of the 10 repetition-level CV means
#   lower = minimum of the 10 repetition-level CV means
#   upper = maximum of the 10 repetition-level CV means

suppressPackageStartupMessages({
  library(data.table)
  library(mlr3)
  library(mlr3verse)
  library(mlr3extralearners)
  library(mlr3pipelines)
})

# 0. Parameters and paths --------------------------------------------------

args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript cross_validation.R <labeled_grid_table.rds> <output.csv>")
input_file <- args[1L]
output_file <- args[2L]

n_folds <- 10L
n_repetitions <- 10L
negative_to_positive_ratio <- 10L

n_threads <- as.integer(Sys.getenv("PV_CV_THREADS", "4"))
random_seed <- 20240708L

feature_cols <- c(
  "LULC",
  "rsds",
  "slope",
  "dem",
  "aspect",
  "GDP",
  "hurs",
  "Population",
  "tas",
  "tasmax",
  "tasmin",
  "windspeed",
  "policy_score",
  "province_code",
  "city_code",
  "county_code"
)

categorical_cols <- c(
  "LULC",
  "province_code",
  "city_code",
  "county_code"
)

target_col <- "if_solar"
province_col <- "province_code"

model_order <- c(
  "ranger",
  "glmnet",
  "naive_bayes",
  "rpart",
  "xgboost",
  "lightgbm"
)

metric_cols <- c(
  "pr_auc",
  "precision",
  "f1",
  "tss",
  "sensitivity",
  "specificity",
  "auroc",
  "balanced_accuracy",
  "mcc"
)

# 1. Learner construction --------------------------------------------------

make_learner <- function(
    learner,
    learner_id,
    encode_factors = FALSE
) {
  if (encode_factors) {
    learner_graph <- po("encodeimpact") %>>% learner
    learner <- as_learner(learner_graph)
  }
  
  learner$id <- learner_id
  
  return(learner)
}


build_learners <- function() {
  list(
    make_learner(
      learner = lrn(
        "classif.ranger",
        predict_type = "prob",
        num.threads = n_threads,
        num.trees = 200,
        min.node.size = 100,
        sample.fraction = 0.5,
        respect.unordered.factors = "order"
      ),
      learner_id = "ranger",
      encode_factors = FALSE
    ),
    
    make_learner(
      learner = lrn(
        "classif.glmnet",
        predict_type = "prob",
        alpha = 0.5
      ),
      learner_id = "glmnet",
      encode_factors = TRUE
    ),
    
    make_learner(
      learner = lrn(
        "classif.naive_bayes",
        predict_type = "prob"
      ),
      learner_id = "naive_bayes",
      encode_factors = FALSE
    ),
    
    make_learner(
      learner = lrn(
        "classif.rpart",
        predict_type = "prob",
        cp = 0.001,
        minsplit = 1000,
        maxdepth = 20
      ),
      learner_id = "rpart",
      encode_factors = TRUE
    ),
    
    make_learner(
      learner = lrn(
        "classif.xgboost",
        predict_type = "prob",
        booster = "gbtree",
        nthread = n_threads,
        nrounds = 200,
        eta = 0.05,
        max_depth = 6,
        subsample = 0.8,
        colsample_bytree = 0.8,
        tree_method = "hist"
      ),
      learner_id = "xgboost",
      encode_factors = TRUE
    ),
    
    make_learner(
      learner = lrn(
        "classif.lightgbm",
        predict_type = "prob",
        num_threads = n_threads,
        objective = "binary",
        learning_rate = 0.05,
        num_iterations = 200,
        num_leaves = 31,
        feature_fraction = 0.8,
        bagging_fraction = 0.8,
        bagging_freq = 1
      ),
      learner_id = "lightgbm",
      encode_factors = TRUE
    )
  )
}

# 2. Province-level quota allocation --------------------------------------

# Allocate a fixed national negative sample size among provinces.
#
# The initial provincial weight is the number of positive grids.
# Provinces with insufficient negative grids are capped at the number
# of available negative grids. Their unmet quotas are redistributed
# among the remaining provinces.
calculate_province_allocation <- function(
    positive_counts,
    negative_counts,
    ratio
) {
  province_allocation <- merge(
    x = positive_counts,
    y = negative_counts,
    by = province_col,
    all = TRUE,
    sort = TRUE
  )
  
  province_allocation[
    is.na(n_positive),
    n_positive := 0L
  ]
  
  province_allocation[
    is.na(n_negative_available),
    n_negative_available := 0L
  ]
  
  province_allocation[
    ,
    n_positive := as.integer(n_positive)
  ]
  
  province_allocation[
    ,
    n_negative_available := as.integer(n_negative_available)
  ]
  
  total_positive <- sum(
    province_allocation$n_positive
  )
  
  total_negative_target <- as.integer(
    ratio * total_positive
  )
  
  total_negative_available <- sum(
    province_allocation$n_negative_available
  )
  
  if (total_negative_available < total_negative_target) {
    stop(
      "The full dataset contains only ",
      total_negative_available,
      " negative grids, but ",
      total_negative_target,
      " are required."
    )
  }
  
  # Provinces without positive grids are not used in the initial allocation.
  positive_province_capacity <- province_allocation[
    n_positive > 0L,
    sum(n_negative_available)
  ]
  
  if (positive_province_capacity < total_negative_target) {
    stop(
      "Provinces containing positive grids do not have enough negative ",
      "grids to reach the national 10:1 ratio."
    )
  }
  
  province_allocation[
    ,
    initial_target_10x := as.integer(
      ratio * n_positive
    )
  ]
  
  province_allocation[
    ,
    n_negative_sample := 0L
  ]
  
  remaining_capacity <- as.numeric(
    province_allocation$n_negative_available
  )
  
  remaining_target <- as.numeric(
    total_negative_target
  )
  
  active <- (
    province_allocation$n_positive > 0L &
      remaining_capacity > 0
  )
  
  # Iteratively cap provinces whose proportional quotas exceed
  # the available negative grids.
  repeat {
    active_index <- which(active)
    
    if (length(active_index) == 0L) {
      break
    }
    
    active_weights <- province_allocation$n_positive[
      active_index
    ]
    
    proportional_quota <- (
      remaining_target *
        active_weights /
        sum(active_weights)
    )
    
    constrained <- (
      proportional_quota >
        remaining_capacity[active_index]
    )
    
    if (!any(constrained)) {
      break
    }
    
    constrained_index <- active_index[
      constrained
    ]
    
    province_allocation$n_negative_sample[
      constrained_index
    ] <- as.integer(
      remaining_capacity[constrained_index]
    )
    
    remaining_target <- (
      remaining_target -
        sum(remaining_capacity[constrained_index])
    )
    
    remaining_capacity[
      constrained_index
    ] <- 0
    
    active[
      constrained_index
    ] <- FALSE
  }
  
  active_index <- which(active)
  
  if (remaining_target > 0) {
    if (length(active_index) == 0L) {
      stop(
        "Unable to allocate the required national negative sample size."
      )
    }
    
    active_weights <- province_allocation$n_positive[
      active_index
    ]
    
    proportional_quota <- (
      remaining_target *
        active_weights /
        sum(active_weights)
    )
    
    integer_quota <- floor(
      proportional_quota
    )
    
    integer_quota <- pmin(
      integer_quota,
      remaining_capacity[active_index]
    )
    
    province_allocation$n_negative_sample[
      active_index
    ] <- as.integer(integer_quota)
    
    unallocated <- as.integer(
      total_negative_target -
        sum(province_allocation$n_negative_sample)
    )
    
    if (unallocated > 0L) {
      fractional_part <- (
        proportional_quota -
          floor(proportional_quota)
      )
      
      remaining_after_floor <- (
        province_allocation$n_negative_available[
          active_index
        ] -
          province_allocation$n_negative_sample[
            active_index
          ]
      )
      
      eligible_for_one_more <- which(
        remaining_after_floor > 0L
      )
      
      if (length(eligible_for_one_more) < unallocated) {
        stop(
          "Integer quota allocation failed because the remaining ",
          "provincial capacities are insufficient."
        )
      }
      
      candidate_order <- eligible_for_one_more[
        order(
          fractional_part[eligible_for_one_more],
          decreasing = TRUE
        )
      ]
      
      selected_for_one_more <- candidate_order[
        seq_len(unallocated)
      ]
      
      selected_province_index <- active_index[
        selected_for_one_more
      ]
      
      province_allocation$n_negative_sample[
        selected_province_index
      ] <- (
        province_allocation$n_negative_sample[
          selected_province_index
        ] + 1L
      )
    }
  }
  
  if (
    sum(province_allocation$n_negative_sample) !=
    total_negative_target
  ) {
    stop(
      "Province quota allocation failed: expected ",
      total_negative_target,
      " negative grids but allocated ",
      sum(province_allocation$n_negative_sample),
      "."
    )
  }
  
  if (
    any(
      province_allocation$n_negative_sample >
      province_allocation$n_negative_available
    )
  ) {
    stop(
      "At least one provincial sampling quota exceeds the number ",
      "of available negative grids."
    )
  }
  
  province_allocation[
    ,
    quota_adjustment :=
      n_negative_sample - initial_target_10x
  ]
  
  province_allocation[
    ,
    realized_negative_positive_ratio :=
      fifelse(
        n_positive > 0L,
        n_negative_sample / n_positive,
        NA_real_
      )
  ]
  
  return(province_allocation)
}

# 3. Province-stratified sampling -----------------------------------------

sample_dataset_by_province <- function(
    full_data,
    positive_row_ids,
    negative_sampling_frame,
    province_allocation,
    sampling_seed
) {
  set.seed(sampling_seed)
  
  quota_lookup <- setNames(
    object = province_allocation$n_negative_sample,
    nm = province_allocation[[province_col]]
  )
  
  eligible_provinces <- province_allocation[
    n_negative_sample > 0L,
    get(province_col)
  ]
  
  sampled_negative_rows <- negative_sampling_frame[
    province_code %chin% eligible_provinces,
    {
      current_province <- province_code[1L]
      
      n_to_sample <- as.integer(
        quota_lookup[[current_province]]
      )
      
      selected_positions <- sample.int(
        n = .N,
        size = n_to_sample,
        replace = FALSE
      )
      
      .(
        sampled_row_id = row_id[
          selected_positions
        ]
      )
    },
    by = province_code
  ]
  
  sampled_negative_row_ids <- (
    sampled_negative_rows$sampled_row_id
  )
  
  expected_negative_n <- sum(
    province_allocation$n_negative_sample
  )
  
  if (
    length(sampled_negative_row_ids) !=
    expected_negative_n
  ) {
    stop(
      "Negative sampling failed. Expected ",
      expected_negative_n,
      " negative grids, but sampled ",
      length(sampled_negative_row_ids),
      "."
    )
  }
  
  if (anyDuplicated(sampled_negative_row_ids) > 0L) {
    stop(
      "Duplicated negative grids were found in the sampled data."
    )
  }
  
  sampled_row_ids <- c(
    positive_row_ids,
    sampled_negative_row_ids
  )
  
  sampled_row_ids <- sample(
    sampled_row_ids,
    size = length(sampled_row_ids),
    replace = FALSE
  )
  
  sampled_data <- copy(
    full_data[
      sampled_row_ids,
      c(feature_cols, target_col),
      with = FALSE
    ]
  )
  
  return(sampled_data)
}

# 4. Fold score extraction -------------------------------------------------

extract_fold_scores <- function(
    benchmark_result,
    measures,
    repetition_id
) {
  scores <- as.data.table(
    benchmark_result$score(
      measures = measures
    )
  )
  
  # Threshold metrics can be undefined if no positive samples
  # are predicted in a validation fold.
  scores[
    is.na(classif.precision),
    classif.precision := 0
  ]
  
  scores[
    is.na(classif.fbeta),
    classif.fbeta := 0
  ]
  
  scores[
    is.na(classif.mcc),
    classif.mcc := 0
  ]
  
  fold_scores <- scores[
    ,
    .(
      repetition = repetition_id,
      model = learner_id,
      fold = iteration,
      pr_auc = classif.prauc,
      precision = classif.precision,
      f1 = classif.fbeta,
      sensitivity = classif.sensitivity,
      specificity = classif.specificity,
      tss = (
        classif.sensitivity +
          classif.specificity -
          1
      ),
      auroc = classif.auc,
      balanced_accuracy = classif.bacc,
      mcc = classif.mcc
    )
  ]
  
  return(fold_scores)
}

# 5. Measures --------------------------------------------------------------

measures <- list(
  msr("classif.prauc"),
  msr("classif.precision"),
  msr("classif.fbeta", beta = 1),
  msr("classif.sensitivity"),
  msr("classif.specificity"),
  msr("classif.auc"),
  msr("classif.bacc"),
  msr("classif.mcc")
)

# 6. Read and validate data ------------------------------------------------

cat("Reading training data:\n")
cat(input_file, "\n\n")

data <- as.data.table(
  readRDS(input_file)
)

required_cols <- unique(
  c(
    feature_cols,
    target_col,
    province_col
  )
)

missing_cols <- setdiff(
  required_cols,
  names(data)
)

if (length(missing_cols) > 0L) {
  stop(
    "The following required columns are missing:\n",
    paste(
      missing_cols,
      collapse = ", "
    )
  )
}

data <- data[
  ,
  c(feature_cols, target_col),
  with = FALSE
]

data[
  ,
  (target_col) := as.character(
    get(target_col)
  )
]

data[
  ,
  (province_col) := as.character(
    get(province_col)
  )
]

if (anyNA(data[[target_col]])) {
  stop(
    "Missing values were found in ",
    target_col,
    "."
  )
}

if (anyNA(data[[province_col]])) {
  stop(
    "Missing values were found in ",
    province_col,
    "."
  )
}

if (
  !all(
    data[[target_col]] %chin% c("0", "1")
  )
) {
  stop(
    target_col,
    " must contain only 0 and 1."
  )
}

data[
  ,
  internal_row_id := .I
]

positive_row_ids <- data[
  get(target_col) == "1",
  internal_row_id
]

negative_sampling_frame <- data[
  get(target_col) == "0",
  .(
    row_id = internal_row_id,
    province_code = get(province_col)
  )
]

n_total <- nrow(data)
n_positive <- length(positive_row_ids)
n_negative <- nrow(negative_sampling_frame)

cat("Full dataset summary\n")
cat(
  "Total grids:    ",
  format(n_total, big.mark = ","),
  "\n",
  sep = ""
)
cat(
  "Positive grids: ",
  format(n_positive, big.mark = ","),
  "\n",
  sep = ""
)
cat(
  "Negative grids: ",
  format(n_negative, big.mark = ","),
  "\n",
  sep = ""
)
cat(
  "Positive rate:  ",
  sprintf("%.6f", n_positive / n_total),
  "\n\n",
  sep = ""
)

if (n_positive < n_folds) {
  stop(
    "The number of positive grids is smaller than ",
    "the number of CV folds."
  )
}

# 7. Calculate province sampling quotas -----------------------------------

positive_counts <- data[
  get(target_col) == "1",
  .(
    n_positive = .N
  ),
  by = province_code
]

negative_counts <- negative_sampling_frame[
  ,
  .(
    n_negative_available = .N
  ),
  by = province_code
]

province_allocation <- calculate_province_allocation(
  positive_counts = positive_counts,
  negative_counts = negative_counts,
  ratio = negative_to_positive_ratio
)

expected_negative_sample_size <- sum(
  province_allocation$n_negative_sample
)

expected_total_sample_size <- (
  n_positive +
    expected_negative_sample_size
)

cat("Province-stratified sampling design\n")
cat(
  "National negative-to-positive ratio: ",
  negative_to_positive_ratio,
  ":1\n",
  sep = ""
)
cat(
  "Positive grids per repetition: ",
  format(n_positive, big.mark = ","),
  "\n",
  sep = ""
)
cat(
  "Negative grids per repetition: ",
  format(
    expected_negative_sample_size,
    big.mark = ","
  ),
  "\n",
  sep = ""
)
cat(
  "Total grids per repetition:    ",
  format(
    expected_total_sample_size,
    big.mark = ","
  ),
  "\n\n",
  sep = ""
)

cat("Province-level sampling allocation:\n")

print(
  province_allocation[
    n_positive > 0L,
    .(
      province_code,
      n_positive,
      n_negative_available,
      initial_target_10x,
      n_negative_sample,
      quota_adjustment,
      realized_negative_positive_ratio
    )
  ]
)

cat("\nProvinces whose quotas were adjusted:\n")

adjusted_provinces <- province_allocation[
  quota_adjustment != 0L,
  .(
    province_code,
    n_positive,
    n_negative_available,
    initial_target_10x,
    n_negative_sample,
    quota_adjustment,
    realized_negative_positive_ratio
  )
]

if (nrow(adjusted_provinces) == 0L) {
  cat("No provincial quota adjustment was required.\n")
} else {
  print(adjusted_provinces)
}

# 8. Repeated sampling and cross-validation -------------------------------

repetition_score_list <- vector(
  mode = "list",
  length = n_repetitions
)

for (repetition_id in seq_len(n_repetitions)) {
  cat("\n")
  cat(
    paste(rep("=", 72), collapse = ""),
    "\n"
  )
  cat(
    "Repetition ",
    repetition_id,
    "/",
    n_repetitions,
    "\n",
    sep = ""
  )
  cat(
    paste(rep("=", 72), collapse = ""),
    "\n"
  )
  
  sampling_seed <- (
    random_seed +
      repetition_id * 1000L +
      1L
  )
  
  fold_seed <- (
    random_seed +
      repetition_id * 1000L +
      2L
  )
  
  learner_seed <- (
    random_seed +
      repetition_id * 1000L +
      3L
  )
  
  # 8.1 Sample one training dataset --------------------------------------
  
  sampled_data <- sample_dataset_by_province(
    full_data = data,
    positive_row_ids = positive_row_ids,
    negative_sampling_frame = negative_sampling_frame,
    province_allocation = province_allocation,
    sampling_seed = sampling_seed
  )
  
  sampled_positive_n <- sampled_data[
    get(target_col) == "1",
    .N
  ]
  
  sampled_negative_n <- sampled_data[
    get(target_col) == "0",
    .N
  ]
  
  if (sampled_positive_n != n_positive) {
    stop(
      "Not all positive grids were retained in repetition ",
      repetition_id,
      "."
    )
  }
  
  if (
    sampled_negative_n !=
    expected_negative_sample_size
  ) {
    stop(
      "Incorrect negative sample size in repetition ",
      repetition_id,
      "."
    )
  }
  
  cat(
    "Sampled positive grids: ",
    format(
      sampled_positive_n,
      big.mark = ","
    ),
    "\n",
    sep = ""
  )
  
  cat(
    "Sampled negative grids: ",
    format(
      sampled_negative_n,
      big.mark = ","
    ),
    "\n",
    sep = ""
  )
  
  cat(
    "Observed national ratio: ",
    sprintf(
      "%.4f",
      sampled_negative_n /
        sampled_positive_n
    ),
    ":1\n",
    sep = ""
  )
  
  # 8.2 Convert categorical variables ------------------------------------
  
  sampled_data[
    ,
    (target_col) := factor(
      as.character(get(target_col)),
      levels = c("0", "1")
    )
  ]
  
  for (current_col in categorical_cols) {
    sampled_data[
      ,
      (current_col) := factor(
        get(current_col)
      )
    ]
  }
  
  # 8.3 Construct task ----------------------------------------------------
  
  task <- TaskClassif$new(
    id = paste0(
      "solar_2024_repetition_",
      repetition_id
    ),
    backend = sampled_data,
    target = target_col,
    positive = "1"
  )
  
  # Stratify CV folds by response class.
  task$set_col_roles(
    target_col,
    add_to = "stratum"
  )
  
  # 8.4 Instantiate common folds -----------------------------------------
  
  set.seed(fold_seed)
  
  resampling <- rsmp(
    "cv",
    folds = n_folds
  )
  
  resampling$instantiate(task)
  
  validation_fold_counts <- rbindlist(
    lapply(
      seq_len(n_folds),
      function(fold_id) {
        validation_rows <- resampling$test_set(
          fold_id
        )
        
        validation_truth <- task$truth(
          rows = validation_rows
        )
        
        data.table(
          fold = fold_id,
          positive = sum(
            validation_truth == "1"
          ),
          negative = sum(
            validation_truth == "0"
          ),
          total = length(
            validation_truth
          ),
          positive_rate = mean(
            validation_truth == "1"
          )
        )
      }
    )
  )
  
  cat("\nValidation-fold class counts:\n")
  print(validation_fold_counts)
  
  if (
    any(validation_fold_counts$positive == 0L) ||
    any(validation_fold_counts$negative == 0L)
  ) {
    stop(
      "At least one validation fold contains only one class."
    )
  }
  
  # 8.5 Benchmark all models ---------------------------------------------
  
  learners <- build_learners()
  
  benchmark_design <- benchmark_grid(
    tasks = task,
    learners = learners,
    resamplings = resampling
  )
  
  set.seed(learner_seed)
  
  benchmark_result <- benchmark(
    benchmark_design,
    store_models = FALSE
  )
  
  # 8.6 Extract scores and average 10 folds -------------------------------
  
  fold_scores <- extract_fold_scores(
    benchmark_result = benchmark_result,
    measures = measures,
    repetition_id = repetition_id
  )
  
  repetition_scores <- fold_scores[
    ,
    lapply(
      .SD,
      function(x) {
        mean(
          x,
          na.rm = TRUE
        )
      }
    ),
    by = .(
      repetition,
      model
    ),
    .SDcols = metric_cols
  ]
  
  repetition_score_list[[repetition_id]] <- copy(
    repetition_scores
  )
  
  cat("\nMean metrics of the current 10-fold CV:\n")
  print(repetition_scores)
  
  rm(
    sampled_data,
    task,
    resampling,
    validation_fold_counts,
    learners,
    benchmark_design,
    benchmark_result,
    fold_scores,
    repetition_scores
  )
  
  invisible(gc())
}

# 9. Combine repetition-level scores --------------------------------------

repetition_scores_all <- rbindlist(
  repetition_score_list,
  use.names = TRUE,
  fill = FALSE
)

repetition_count_check <- repetition_scores_all[
  ,
  .(
    n_repetition_results = .N
  ),
  by = model
]

if (
  any(
    repetition_count_check$n_repetition_results !=
    n_repetitions
  )
) {
  print(repetition_count_check)
  
  stop(
    "At least one model does not contain exactly ",
    n_repetitions,
    " repetition-level results."
  )
}

cat("\n")
cat(
  paste(rep("=", 72), collapse = ""),
  "\n"
)
cat("All repetition-level mean metrics\n")
cat(
  paste(rep("=", 72), collapse = ""),
  "\n"
)

print(repetition_scores_all)

# 10. Final result summary -------------------------------------------------

result <- data.table(
  model = model_order
)

for (current_metric in metric_cols) {
  metric_summary <- repetition_scores_all[
    ,
    .(
      metric_mean = mean(
        get(current_metric),
        na.rm = TRUE
      ),
      metric_lower = min(
        get(current_metric),
        na.rm = TRUE
      ),
      metric_upper = max(
        get(current_metric),
        na.rm = TRUE
      )
    ),
    by = model
  ]
  
  setnames(
    metric_summary,
    old = c(
      "metric_mean",
      "metric_lower",
      "metric_upper"
    ),
    new = paste0(
      current_metric,
      c(
        "_mean",
        "_lower",
        "_upper"
      )
    )
  )
  
  result <- merge(
    x = result,
    y = metric_summary,
    by = "model",
    all.x = TRUE,
    sort = FALSE
  )
}

result[
  ,
  model_order_index := match(
    model,
    model_order
  )
]

setorder(
  result,
  model_order_index
)

result[
  ,
  model_order_index := NULL
]

# 11. Save output ----------------------------------------------------------

dir.create(
  dirname(output_file),
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  result,
  output_file
)

cat("\n")
cat(
  paste(rep("=", 72), collapse = ""),
  "\n"
)
cat("Final repeated cross-validation results\n")
cat(
  paste(rep("=", 72), collapse = ""),
  "\n"
)

print(result)

cat("\nResult written to:\n")
cat(output_file, "\n")
