library(dismo) # maxent (java), gbm.step
library(gbm)
library(ranger)

# sdm fitting functions, sourced in 04
#
# methods follow:
# - eckert et al. 2023 (nat comms, 30x30, pollock lab): brt + maxent via dismo,
#   5000 presences / 10000 background, sample effort covariate set to max at
#   prediction, maxent hinge-only, brt tc = 4 / lr = 0.001 / bag = 0.6
# - wightman et al. 2025 (biorxiv, pollock lab): bias covariate correction
#   (30 km gbif density, fixed at max for prediction), brt tc = 4 / lr = 0.08 /
#   bag = 0.6 / step = 200, 70/30 train/test, auroc + auprc + tss
# - valavi et al. 2021 (ecography) / 2022 (ecol monogr): down-sampled random
#   forest for presence-background data
#
# for_model is the tibble built in run_sdm(): pa (0/1) + covariate columns,
# including the bias covariate(s), currently just all_species
# (bias_vars = "all_species" in predict_sdms)
#
# every fit_* function returns list(type, model, vars) so predict_sdm() can
# dispatch on type

# leave one core free for the os
default_threads <- function() {
  max(1, parallel::detectCores() - 1)
}

# ---------------------------------------------------------------------------
# maxent (dismo, java)
# ---------------------------------------------------------------------------

# hinge features only (eckert, wightman)
maxent_args <- c(
  "-P",
  "noautofeature",
  "nolinear",
  "noquadratic",
  "nothreshold",
  "noproduct"
)

fit_maxent <- function(for_model, args = maxent_args) {
  x <- for_model %>%
    dplyr::select(-pa) %>%
    as.data.frame()

  model <- dismo::maxent(x = x, p = for_model$pa, args = args)

  list(type = "maxent", model = model, vars = names(x))
}

# ---------------------------------------------------------------------------
# brt (dismo::gbm.step)
# ---------------------------------------------------------------------------

# gbm.step picks the number of trees by internal 10-fold cv
# returns NULL when it fails to converge (too few trees at this lr), so retry
# with a smaller learning rate, as is standard (elith et al. 2008)
#
# if n_trees is given (the full-data refit in fit_sdms), skip gbm.step and fit
# a single gbm with the tree count and lr already found on the train set:
# 1 fit instead of ~11
fit_brt <- function(
  for_model,
  tree_complexity = 4,
  learning_rate = 0.01, # wightman used 0.08; eckert used 0.001
  bag_fraction = 0.6,
  step_size = 200,
  max_trees = 10000,
  max_retries = 3,
  n_trees = NULL
) {
  df <- as.data.frame(for_model)
  x_cols <- setdiff(names(df), "pa")

  if (!is.null(n_trees)) {
    model <- gbm::gbm(
      pa ~ .,
      data = df[, c("pa", x_cols)],
      distribution = "bernoulli",
      n.trees = n_trees,
      interaction.depth = tree_complexity,
      shrinkage = learning_rate,
      bag.fraction = bag_fraction,
      verbose = FALSE
    )
    return(list(type = "brt", model = model, vars = x_cols, n_trees = n_trees))
  }

  lr <- learning_rate

  for (attempt in seq_len(max_retries + 1)) {
    model <- dismo::gbm.step(
      data = df,
      gbm.x = x_cols,
      gbm.y = "pa",
      family = "bernoulli",
      tree.complexity = tree_complexity,
      learning.rate = lr,
      bag.fraction = bag_fraction,
      step.size = step_size,
      max.trees = max_trees,
      plot.main = FALSE,
      silent = TRUE,
      verbose = FALSE
    )

    # converged if it returned and stopped before hitting max.trees
    if (!is.null(model) && model$gbm.call$best.trees < max_trees) {
      best_trees <- model$gbm.call$best.trees
      message(glue::glue("brt converged: lr = {lr}, {best_trees} trees"))
      # refit_args lets fit_sdms() refit on the full data with a single gbm at
      # the lr and tree count found here, instead of rerunning gbm.step
      return(list(
        type = "brt",
        model = model,
        vars = x_cols,
        n_trees = best_trees,
        refit_args = list(learning_rate = lr, n_trees = best_trees)
      ))
    }

    message(glue::glue(
      "brt did not converge at lr = {lr}, retrying with lr = {lr / 2}"
    ))
    lr <- lr / 2
  }

  message("brt failed to converge")
  NULL
}

# ---------------------------------------------------------------------------
# random forest (ranger)
# ---------------------------------------------------------------------------

# down-sampled rf (valavi et al. 2021, 2022): every tree is grown on n_pres
# presences and n_pres background points drawn with replacement, so trees are
# balanced without throwing background away. classification + probability.
# max_depth = NULL grows full trees; a small value (e.g. 3-5) gives the
# "shallow" variant valavi et al. 2021 also found worked well
fit_rf <- function(
  for_model,
  num_trees = 1000,
  max_depth = NULL,
  n_threads = 1
) {
  df <- for_model %>%
    mutate(pa = factor(pa, levels = c(0, 1))) %>%
    as.data.frame()

  n_pres <- sum(df$pa == 1)
  n_tot <- nrow(df)

  model <- ranger::ranger(
    pa ~ .,
    data = df,
    num.trees = num_trees,
    probability = TRUE,
    replace = TRUE,
    # class-wise fractions, in factor level order (0, 1)
    sample.fraction = c(n_pres, n_pres) / n_tot,
    max.depth = max_depth,
    num.threads = n_threads
  )

  list(type = "rf", model = model, vars = setdiff(names(df), "pa"))
}

# ---------------------------------------------------------------------------
# prediction
# ---------------------------------------------------------------------------

# predicted probability of presence for a data.frame of covariates
# n_threads only affects rf (ranger); maxent and gbm predict single-threaded
predict_df <- function(sdm, data, n_threads = default_threads()) {
  data <- as.data.frame(data)[, sdm$vars, drop = FALSE]

  switch(
    sdm$type,
    maxent = dismo::predict(sdm$model, data, args = "outputformat=cloglog"),
    brt = gbm::predict.gbm(
      sdm$model,
      data,
      n.trees = sdm$n_trees,
      type = "response"
    ),
    rf = predict(sdm$model, data, num.threads = n_threads)$predictions[, "1"]
  )
}

# bias covariates are fixed at their max in the training data everywhere
# (eckert, wightman), so predictions reflect "fully sampled" conditions
bias_max_values <- function(for_model, bias_vars) {
  for_model %>%
    summarise(across(all_of(bias_vars), \(x) max(x, na.rm = TRUE))) %>%
    as.list()
}

set_bias <- function(data, bias_values) {
  for (v in names(bias_values)) {
    data[[v]] <- bias_values[[v]]
  }
  data
}

# predict a model over the covariate table in row chunks
# returns a vector of probabilities in cov_df row order
predict_table <- function(
  sdm,
  cov_df,
  bias_values,
  chunk_size = 1e6,
  n_threads = default_threads()
) {
  chunks <- split(
    seq_len(nrow(cov_df)),
    ceiling(seq_len(nrow(cov_df)) / chunk_size)
  )

  map(chunks, \(i) {
    data <- cov_df[i, sdm$vars, drop = FALSE]
    predict_df(sdm, set_bias(data, bias_values), n_threads = n_threads)
  }, .progress = T) %>%
    unlist(use.names = FALSE)
}

# ---------------------------------------------------------------------------
# evaluation
# ---------------------------------------------------------------------------

# auroc via the mann-whitney u statistic
auc_roc <- function(obs, pred) {
  r <- rank(pred)
  n1 <- sum(obs == 1)
  n0 <- sum(obs == 0)
  (sum(r[obs == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# auprc as average precision
auc_pr <- function(obs, pred) {
  o <- obs[order(pred, decreasing = TRUE)]
  tp <- cumsum(o == 1)
  precision <- tp / seq_along(o)
  sum(precision[o == 1]) / sum(o == 1)
}

# max true skill statistic (sens + spec - 1) across thresholds
tss_max <- function(obs, pred) {
  o <- obs[order(pred, decreasing = TRUE)]
  sens <- cumsum(o == 1) / sum(o == 1)
  spec <- 1 - cumsum(o == 0) / sum(o == 0)
  max(sens + spec - 1)
}

sdm_metrics <- function(obs, pred) {
  tibble(
    auc_roc = auc_roc(obs, pred),
    auc_pr = auc_pr(obs, pred),
    tss = tss_max(obs, pred)
  )
}

# ---------------------------------------------------------------------------
# fit all three
# ---------------------------------------------------------------------------

sdm_fitters <- list(
  maxent = fit_maxent,
  brt = fit_brt,
  rf = fit_rf
)

# 70/30 split (wightman) stratified on pa, evaluate on the test set,
# then refit on all data for prediction
# returns a tibble: one row per model with test metrics and the full-data fit
fit_sdms <- function(
  for_model,
  models = names(sdm_fitters),
  prop = 0.7,
  refit_full = TRUE,
  seed = 42
) {
  set.seed(seed)

  train_rows <- for_model %>%
    mutate(row = row_number()) %>%
    group_by(pa) %>%
    slice_sample(prop = prop) %>%
    pull(row)

  train <- for_model[train_rows, ]
  test <- for_model[-train_rows, ]

  map(models, \(name) {
    message(glue::glue("fitting {name} (train)"))
    fitter <- sdm_fitters[[name]]

    train_fit <- fitter(train)

    if (is.null(train_fit)) {
      return(NULL)
    }

    metrics <- sdm_metrics(test$pa, predict_df(train_fit, test))

    full_fit <- train_fit
    if (refit_full) {
      message(glue::glue("fitting {name} (full data)"))
      full_fit <- do.call(fitter, c(list(for_model), train_fit$refit_args))

      if (is.null(full_fit)) {
        message(glue::glue("{name} full-data refit failed, using train fit"))
        full_fit <- train_fit
      }
    }

    tibble(
      model = name,
      metrics = list(metrics),
      fit = list(full_fit)
    )
  }) %>%
    bind_rows()
}

# predicts every model in a fit_sdms() result over the covariate table
# returns a tibble: cell + one column per model
# uses highest bias value that the model is trained on
# not necessarily the highest value overall (in the raster)
predict_sdms <- function(
  sdm_fits,
  cov_df,
  for_model,
  bias_vars,
  n_threads = default_threads()
) {
  bias_values <- bias_max_values(for_model, bias_vars)

  preds <- map(sdm_fits$fit, \(f) {
    message(glue::glue("predicting {f$type}"))
    predict_table(f, cov_df, bias_values, n_threads = n_threads)
  })
  names(preds) <- sdm_fits$model

  as_tibble(preds) %>%
    mutate(cell = cov_df$cell, .before = 1)
}

# weighted mean across models, added as an "ensemble" column
# eckert et al. used brt 0.7 / maxent 0.3; default here is equal weights
# models missing from preds (e.g. brt didn't converge) are dropped from weights
ensemble_sdm <- function(preds, weights = c(maxent = 1, brt = 1, rf = 1)) {
  models <- intersect(names(weights), names(preds))
  w <- weights[models] / sum(weights[models])

  preds %>%
    mutate(ensemble = as.vector(as.matrix(preds[models]) %*% w))
}

# fill prediction columns into rasters by cell number
preds_to_rast <- function(
  preds,
  template,
  cols = setdiff(names(preds), "cell")
) {
  out <- map(cols, \(col) {
    r <- rast(template, nlyrs = 1)
    r[preds$cell] <- preds[[col]]
    r
  }) %>%
    rast()

  names(out) <- cols
  out
}
