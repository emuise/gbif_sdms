library(dismo) # gbm.step (no java needed)
library(maxnet) # maxent in pure r (glmnet), no java/rJava
library(gbm)
library(ranger)
library(patchwork) # combining ggplots (plot_sdm)

# sdm fitting functions, sourced in 04
#
# methods follow:
# - eckert et al. 2023 (nat comms, 30x30, pollock lab): brt + maxent via dismo,
#   5000 presences / 10000 background, sample effort covariate set to max at
#   prediction, maxent hinge-only, brt tc = 4 / lr = 0.001 / bag = 0.6
#   (maxent is fit here with maxnet, the r port, instead of dismo's java
#   maxent, so nothing needs java on the laptops or the cluster)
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
# maxent (maxnet)
# ---------------------------------------------------------------------------

# hinge features only (eckert, wightman), as classes = "h"
# maxnet defaults match java maxent: presences are added to the background
# (addsamplestobackground = TRUE) and regmult = 1
#
# maxnet 0.1.4 bug: hinge() makes a forward hinge at the first knot and a
# reverse hinge at the last knot that are the same feature, (x - min) /
# (max - min), with the same name "min:max". if glmnet keeps both,
# predict.maxnet() merges the duplicate name into one formula term and fails
# with "non-conformable arguments" (inside maxnet(), which predicts on the
# training data). hinge_dedup() drops the duplicate reverse hinge; it is put in
# the formula's environment so model.matrix() uses it instead of maxnet::hinge.
# prediction is unaffected: predict.maxnet() rebuilds terms with hingeval()
hinge_dedup <- function(x, nknots = 50) {
  min <- min(x)
  max <- max(x)
  k <- seq(min, max, length = nknots)
  rev_k <- k[-c(1, nknots)] # maxnet uses k[-1], whose last knot duplicates lh[, 1]
  lh <- outer(x, utils::head(k, -1), \(w, h) maxnet:::hingeval(w, h, max))
  rh <- outer(x, rev_k, \(w, h) maxnet:::hingeval(w, min, h))
  colnames(lh) <- paste("", utils::head(k, -1), max, sep = ":")
  colnames(rh) <- paste("", min, rev_k, sep = ":")
  cbind(lh, rh)
}

maxnet_formula <- function(p, data, classes) {
  f <- maxnet::maxnet.formula(p, data, classes = classes)
  env <- new.env(parent = environment(f))
  env$hinge <- hinge_dedup
  environment(f) <- env
  f
}

fit_maxent <- function(for_model, classes = "h", regmult = 1) {
  x <- for_model %>%
    dplyr::select(-pa) %>%
    as.data.frame()

  model <- maxnet::maxnet(
    p = for_model$pa,
    data = x,
    f = maxnet_formula(for_model$pa, x, classes = classes),
    regmult = regmult
  )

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
    # clamps to the training range by default, like java maxent
    maxent = as.vector(predict(sdm$model, data, type = "cloglog")),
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
  # maxnet builds a dense rows x hinge-terms matrix to predict, so use
  # smaller chunks to keep memory down
  if (sdm$type == "maxent") {
    chunk_size <- min(chunk_size, 2.5e5)
  }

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

# threshold at max tss (max sensitivity + specificity, liu et al. 2013, 2016)
# predicted presence is pred >= threshold
tss_threshold <- function(obs, pred) {
  ord <- order(pred, decreasing = TRUE)
  o <- obs[ord]
  p <- pred[ord]
  sens <- cumsum(o == 1) / sum(o == 1)
  spec <- 1 - cumsum(o == 0) / sum(o == 0)
  p[which.max(sens + spec - 1)]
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
# returns a tibble: one row per model with test metrics, test predictions
# (for thresholds) and the full-data fit
fit_sdms <- function(
  for_model,
  models = names(sdm_fitters),
  prop = 0.7,
  refit_full = TRUE,
  seed = 42,
  bias_vars = "all_species"
) {
  set.seed(seed)

  # maps are predicted with the bias covariate at its max, so test predictions
  # for thresholds use the same value or the threshold won't match the maps
  bias_values <- bias_max_values(for_model, bias_vars)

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

    # metrics use the real bias values (how well the model discriminates)
    metrics <- sdm_metrics(test$pa, predict_df(train_fit, test))
    # thresholds use the bias max (same scale as the maps)
    test_pred <- predict_df(train_fit, set_bias(test, bias_values))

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
      test_obs = list(test$pa),
      test_pred = list(test_pred),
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

# max tss threshold for each model and the ensemble, from the test predictions
# saved by fit_sdms(). the ensemble threshold is chosen on the ensemble's own
# test predictions, not by averaging the model thresholds
sdm_thresholds <- function(sdms, weights = c(maxent = 1, brt = 1, rf = 1)) {
  test_preds <- sdms$test_pred
  names(test_preds) <- sdms$model
  # same split for every model, so any model's test_obs will do
  obs <- sdms$test_obs[[1]]

  test_preds <- as_tibble(test_preds) %>%
    ensemble_sdm(weights)

  tibble(
    model = names(test_preds),
    threshold = map_dbl(test_preds, \(p) tss_threshold(obs, p))
  )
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

# ---------------------------------------------------------------------------
# plotting
# ---------------------------------------------------------------------------

# four panel bc map for one species, from a run_sdm() result:
#   top: ensemble probability, current and future
#   bottom: predicted presence (ensemble >= max tss threshold), current and future
# training presences inside bc are drawn on every panel
#
# template: the continental grid predictions were made on (covariates[[1]]);
# rasters are filled on it by cell, then cropped to bc (cropping first would
# renumber the cells). maps are then projected to bc albers (epsg:3005), the
# continental laea grid makes bc look tilted
plot_sdm <- function(sdm, template, bc_poly, bc_cells) {
  thresh <- sdm$thresholds %>%
    filter(model == "ensemble") %>%
    pull(threshold)

  panel_names <- c("Current (1991-2020)", "Future (2081-2100, SSP5-8.5)")

  bc_albers <- project(bc_poly, "EPSG:3005")

  prob <- c(
    preds_to_rast(ensemble_sdm(sdm$current), template, "ensemble"),
    preds_to_rast(ensemble_sdm(sdm$future), template, "ensemble")
  ) %>%
    crop(bc_poly, mask = TRUE) %>%
    project("EPSG:3005", method = "bilinear") %>%
    mask(bc_albers)

  names(prob) <- panel_names

  # 0/1 with labels so ggplot uses a discrete scale
  pres <- as.int(prob >= thresh)
  levels(pres) <- rep(
    list(data.frame(id = 0:1, presence = c("Absent", "Present"))),
    nlyr(pres)
  )
  names(pres) <- panel_names

  # training presences inside bc, projected to bc albers
  train_pts <- sdm$pa %>%
    filter(n > 0, cell %in% bc_cells)

  train_xy <- xyFromCell(template, train_pts$cell) %>%
    project(from = crs(template), to = "EPSG:3005") %>%
    as.data.frame()
  names(train_xy) <- c("x", "y")

  prob_plot <- ggplot() +
    geom_spatraster(data = prob) +
    geom_spatvector(data = bc_albers, fill = NA, linewidth = 0.2) +
    geom_point(data = train_xy, aes(x = x, y = y), size = 0.2, alpha = 0.4) +
    facet_wrap(~lyr, ncol = 2) +
    scale_fill_viridis_c(
      name = "Probability",
      limits = c(0, 1),
      na.value = "transparent"
    ) +
    labs(x = NULL, y = NULL)

  pres_plot <- ggplot() +
    geom_spatraster(data = pres) +
    geom_spatvector(data = bc_albers, fill = NA, linewidth = 0.2) +
    geom_point(data = train_xy, aes(x = x, y = y), size = 0.2, alpha = 0.4) +
    facet_wrap(~lyr, ncol = 2) +
    scale_fill_manual(
      name = "Predicted",
      values = c(Absent = "grey85", Present = "#1b7837"),
      na.value = "transparent",
      na.translate = FALSE
    ) +
    labs(x = NULL, y = NULL)

  ens_metrics <- sdm$metrics %>%
    summarise(across(c(auc_roc, tss), mean))

  prob_plot /
    pres_plot +
    patchwork::plot_annotation(
      title = sdm$species,
      subtitle = glue::glue(
        "Ensemble of maxent, brt, rf | threshold (max TSS) = {round(thresh, 3)} | ",
        "mean test AUC = {round(ens_metrics$auc_roc, 3)}, TSS = {round(ens_metrics$tss, 3)} | ",
        "points: {nrow(train_pts)} training presences in BC"
      ),
      theme = theme(plot.title = element_text(face = "italic"))
    )
}
