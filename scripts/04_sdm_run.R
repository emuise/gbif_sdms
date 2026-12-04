library(arrow)
library(tidyverse)
library(terra)
library(tidyterra)
library(sf)
library(bcmaps)
library(gbm3)
library(maxnet)
library(viridis)
muiselib2::muiselib_setup()

source(here::here("scripts", "04a_sdm_functions.R"))

# set paths and mkdir

covariate_path <- here::here("data", "covariates")
clean_dir <- here::here("data", "gbif_noram")
cellcount_dir <- here::here("data", "cellcounts")
pred_dir <- here::here("data", "predictions")
fs::dir_create(pred_dir)
# model info (small, per species) and fitted models (larger, kept separate so
# info files load quickly and models can be deleted if space gets tight)
model_info_dir <- here::here("data", "model_info")
model_dir <- here::here(model_info_dir, "models")
fs::dir_create(model_dir)

species_list <- here::here("data", "bc_species", "species_list.rds") %>%
  read_rds()

species_list <- here::here("data", "bc_species", "bc_counts.parquet") %>%
  read_parquet()

taxa_join_loc <- here::here("data", "taxa_join.parquet")

if (!file.exists(taxa_join_loc)) {
  taxa_join <- here::here("data", "spatial_counts") %>%
    arrow::open_dataset() %>%
    distinct(kingdom, phylum, class, order, family, genus, species) %>%
    mutate(
      si_group = case_when(
        family %in%
          c(
            "Papilionidae",
            "Hesperiidae",
            "Pieridae",
            "Lycaenidae",
            "Riodinidae",
            "Nymphalidae",
            "Hedylidae"
          ) ~ "butterflies",
        class == "Aves" ~ "birds",
        class == "Mammalia" ~ "mammals",
        class %in%
          c(
            "Reptilia",
            "Testudines",
            "Squamata",
            "Crocodylia",
            "Amphibia"
          ) ~ "reptiles_amphibians",
        kingdom == "Plantae" ~ "plants",
        kingdom == "Fungi" ~ "fungi",
        (class == "Insecta" &
          !order %in%
            c("Ephemeroptera", "Plecoptera", "Trichoptera", "Megaloptera")) |
          class %in% c("Arachnida", "Diplopoda", "Chilopoda", "Collembola") |
          order %in% c("Stylommatophora", "Crassiclitellata") ~ "invertebrates",
        TRUE ~ "all_species"
      )
    )

  write_parquet(taxa_join, taxa_join_loc)
}
taxa_join <- read_parquet(taxa_join_loc)

# this is the cellcounts index
# within the sdm function, we identify all files with each
# the index stores file names; resolve them on this machine. basename() also
# handles older indexes that stored absolute paths from another computer
cc_index <- here::here("data", "cellcounts_species_index.parquet") %>%
  read_parquet() %>%
  mutate(file = here::here("data", "cellcounts_by_phylum", basename(file)))

# covariate stack

bc_vars <- c(
  "MAP", # mean annual precipitation (mm)
  "DD_0", # chilling degree days (Degree days below 0 °C)
  "PAS", # precipitation as snow (mm)
  "CMD", # Hargreave's climatic moisture index
  "DD18" # warming degree days above 18 °C
)

bioclim <- here::here(
  covariate_path,
  "Normal_1991_2020_bioclim",
  glue::glue("Normal_1991_2020_{bc_vars}.tif")
) %>%
  rast()

names(bioclim) <- bc_vars

bioclim_fut <- here::here(
  covariate_path,
  "ensemble_13GCMs_ssp585_2081_2100_bioclim",
  glue::glue("ensemble_13GCMs_ssp585_2081_2100_{bc_vars}.tif")
) %>%
  rast()

names(bioclim_fut) <- glue::glue("{bc_vars}_fut")

lc <- here::here(
  covariate_path,
  "landcover_input"
) %>%
  fs::dir_ls() %>%
  rast()

topo <- here::here(
  covariate_path,
  "elev"
) %>%
  fs::dir_ls() %>%
  rast()

names(topo) <- c("elev", "tri", "twi")

soil <- here::here(covariate_path, "soil") %>%
  fs::dir_ls(regexp = ".tif$") %>%
  rast()

hfi <- here::here(covariate_path, "hfi", "hii_2020-01-01.tif") %>%
  rast()

names(hfi) <- "hii"

sample_intensity <- fs::dir_ls(
  here::here(covariate_path, "sample_intensity"),
  regexp = "-l1p.tif$"
) %>%
  rast()
# these are log 1 plus sample intensities
names(sample_intensity) <- str_remove(names(sample_intensity), "-smooth_.*")

covariates <- c(bioclim, lc, topo, soil, hfi, sample_intensity$all_species)

all_covariates <- c(covariates, bioclim_fut)

# current (non-future) covariate columns, the default training set
# hii and cropland dropped: they pick up road/access sampling bias that the
# smoothed all_species covariate misses (hard road lines in black bear maps)
train_names <- setdiff(names(covariates), c("hii", "cropland"))

# this is a data frame of ALL covariates, including future and soils
cov_pq_loc <- here::here(covariate_path, "all_cov.parquet")

if (!file.exists(cov_pq_loc)) {
  cov_df <- as.data.frame(all_covariates, cells = TRUE, na.rm = TRUE) %>%
    mutate(cell = as.integer(cell))
  write_parquet(cov_df, cov_pq_loc, chunk_size = 1e6, compression = "zstd")
}
cov_df <- read_parquet(cov_pq_loc) %>%
  as.data.frame()

# row of cov_df for every cell in the grid, NA where the cell was dropped
# a cell-row lookup for the covariate df
cov_row <- rep(NA_integer_, ncell(covariates))
cov_row[cov_df$cell] <- seq_len(nrow(cov_df))

# prediction surface: bc only. training/testing stay continent-wide (cov_df),
# so niches aren't truncated at the bc border; only predictions are cropped
# cell ids stay those of the continental grid: to map predictions, fill a
# raster with the geometry of `covariates` by cell, then crop to bc (cropping
# first renumbers cells)
# recomputed every run (not cached): cell ids only mean something for this
# exact grid, so a saved list would silently go stale if covariates change
# bc boundary saved in 00 (same high-res boundary 02 used for the species list)
bc_poly <- here::here("data", "bc_boundary", "bc_bound_hres.gpkg") %>%
  vect() %>%
  project(crs(covariates))

# cells whose centre falls inside bc
bc_cells <- cells(covariates[[1]], bc_poly)[, "cell"]

# bc rows of cov_df (cells with complete covariates only)
bc_df <- cov_df[cov_df$cell %in% bc_cells, ]

# future bc table: current climate columns replaced by the _fut columns
bc_df_fut <- bc_df
bc_df_fut[bc_vars] <- bc_df[glue::glue("{bc_vars}_fut")]

# generate and save pseudoabscences

psabs_loc <- here::here("data", "pseudoabsences", "psabs.csv")
fs::dir_create(dirname(psabs_loc))

# only cell ids are saved: row numbers change whenever all_cov.parquet is
# rebuilt, so rows are looked up from cov_row on every load. if any saved cell
# is no longer in cov_df (covariates changed), the file is redrawn
make_psabs <- function(n = 10000) {
  set.seed(42)
  tibble(
    species = "Pseudoabsence",
    cell = cov_df$cell[sample(nrow(cov_df), n)],
    n = 0
  ) %>%
    write_csv(psabs_loc)
}

if (!file.exists(psabs_loc)) {
  make_psabs()
}

psabs_tib <- read_csv(psabs_loc, show_col_types = FALSE) %>%
  dplyr::select(species, cell, n) %>%
  mutate(row = cov_row[cell])

if (anyNA(psabs_tib$row)) {
  message("saved pseudoabsence cells no longer in cov_df, redrawing")
  make_psabs()
  psabs_tib <- read_csv(psabs_loc, show_col_types = FALSE) %>%
    mutate(row = cov_row[cell])
}


spec <- "Turdus migratorius"

# just using bias covariate correction rather than target group background or
# weighted target group background

# train_covariates: names of the covariate columns to train on, defaults to the
# full current (non-future) set; soil is dropped below unless plants or fungi
run_sdm <- function(
  spec,
  train_covariates = train_names,
  psabs_tib,
  n_presence = 5000
) {
  # defensive checks
  stopifnot(is.character(train_covariates))
  stopifnot(is.character(spec))
  stopifnot(is_tibble(psabs_tib))
  # per-species random seed
  spec_seed <- sum(utf8ToInt(spec)) # deterministic per species, no extra packages
  set.seed(spec_seed)
  spec_file <- str_replace_all(spec, " ", "_")
  si_group <- taxa_join %>%
    filter(species == spec) %>%
    pull(si_group)

  n_filter <- 1
  # we want more observation density (and more recent observations) for birds
  if (si_group == "birds") {
    n_filter <- 2
  }
  # only keep soil info for plants and fungi
  if (!(si_group %in% c("plants", "fungi"))) {
    train_covariates <- setdiff(train_covariates, names(soil))
  }

  spec_df <- cc_index %>%
    filter(species == spec) %>%
    pull(file) %>%
    open_dataset() %>%
    filter(species == spec) %>%
    filter(n >= n_filter) %>%
    dplyr::select(species, cell, n) %>%
    collect() %>%
    # double max presence to account for nas
    slice_sample(n = min(n_presence * 2, nrow(.)))

  if (nrow(spec_df) == 0) {
    message(glue::glue("Skipping {spec}: no cell records."))
    return(NULL)
  }

  # coords <- xyFromCell(covariates, spec_df$cell)

  spec_psab <- spec_df %>%
    mutate(row = cov_row[cell]) %>% # calculate row number using lookup table for fast lookup
    filter(!is.na(row)) %>%
    slice_sample(n = min(n_presence, nrow(.))) %>%
    bind_rows(psabs_tib) %>%
    bind_cols(cov_df[.$row, train_covariates]) %>%
    dplyr::select(-row)

  for_model <- spec_psab %>%
    mutate(pa = as.numeric(n > 0)) %>%
    dplyr::select(pa, all_of(train_covariates))

  if (n_distinct(for_model$pa) < 2) {
    message(glue::glue(
      "Skipping {spec}: presence/absence not both present after NA drop."
    ))
    return(NULL)
  }

  # save model info and models
  # no file paths are saved, absolute paths differ between machines
  model_info_loc <- here::here(
    model_info_dir,
    glue::glue("{spec_file}_info.rds")
  )
  models_loc <- here::here(
    model_dir,
    glue::glue("{spec_file}_models.rds")
  )

  if (!file.exists(models_loc)) {
    message("fitting sdms")
    sdms <- fit_sdms(for_model, seed = spec_seed)
    write_rds(sdms, models_loc)
  } else {
    message(glue::glue(
      "Skipping fitting for {spec}: saved models found at {basename(models_loc)}, reading them."
    ))
    sdms <- read_rds(models_loc)
  }

  # models saved before thresholds were added have no test predictions
  if (!"test_pred" %in% names(sdms)) {
    message(glue::glue(
      "Refitting {spec}: saved models have no test predictions for thresholds."
    ))
    sdms <- fit_sdms(for_model, seed = spec_seed)
    write_rds(sdms, models_loc)

    # predictions from the old models wouldn't match the new thresholds
    old_preds <- here::here(
      pred_dir,
      glue::glue("{spec_file}_{c('current', 'future')}.parquet")
    )
    fs::file_delete(old_preds[fs::file_exists(old_preds)])
  }

  # max tss thresholds for each model and the ensemble
  thresholds <- sdm_thresholds(sdms)

  # store as integer 0-1000 to save space
  to_int <- \(x) mutate(x, across(-cell, \(v) as.integer(round(v * 1000))))

  # brt learning rate and tree count vary by species (lr is halved when
  # gbm.step doesn't converge), NULL if brt failed
  brt_fit <- sdms %>%
    filter(model == "brt") %>%
    pull(fit)

  brt_settings <- NULL
  if (length(brt_fit) == 1) {
    brt_settings <- list(
      learning_rate = brt_fit[[1]]$model$shrinkage,
      n_trees = brt_fit[[1]]$n_trees
    )
  }

  model_info <- list(
    species = spec,
    si_group = si_group,
    n_filter = n_filter,
    seed = spec_seed,
    train_covariates = train_covariates,
    # training set: cell ids, n and covariate values, so it is reproducible
    # even if all_cov.parquet is rebuilt
    pa = spec_psab,
    n_presence = sum(for_model$pa == 1),
    n_background = sum(for_model$pa == 0),
    metrics = sdms %>%
      dplyr::select(model, metrics) %>%
      unnest(metrics),
    # value the bias covariate is fixed at for prediction
    bias_values = bias_max_values(for_model, "all_species"),
    thresholds = thresholds,
    brt_settings = brt_settings,
    fitted_at = Sys.time()
  )

  write_rds(model_info, model_info_loc)

  current_save_loc <- here::here(
    pred_dir,
    glue::glue("{spec_file}_current.parquet")
  )
  future_save_loc <- here::here(
    pred_dir,
    glue::glue("{spec_file}_future.parquet")
  )

  if (all(fs::file_exists(c(current_save_loc, future_save_loc)))) {
    message(glue::glue(
      "Skipping prediction for {spec}: current and future predictions already exist."
    ))
    return(list(
      species = spec,
      metrics = sdms %>%
        dplyr::select(model, metrics) %>%
        unnest(metrics),
      # saved as integers 0-1000, divide to get back to probabilities
      current = read_parquet(current_save_loc) %>%
        mutate(across(-cell, \(v) v / 1000)),
      future = read_parquet(future_save_loc) %>%
        mutate(across(-cell, \(v) v / 1000)),
      pa = spec_psab,
      thresholds = thresholds
    ))
  }

  if (!file.exists(current_save_loc)) {
    message("")
    message("predicting current")
    preds_current <- predict_sdms(sdms, bc_df, for_model, "all_species")
    write_parquet(
      to_int(preds_current),
      current_save_loc
    )
  } else {
    message(glue::glue(
      "Skipping current prediction for {spec}: {basename(current_save_loc)} already exists."
    ))
    preds_current <- read_parquet(current_save_loc) %>%
      mutate(across(-cell, \(v) v / 1000))
  }

  if (!file.exists(future_save_loc)) {
    message("")
    message("predicting future")
    preds_future <- predict_sdms(sdms, bc_df_fut, for_model, "all_species")
    write_parquet(
      to_int(preds_future),
      future_save_loc
    )
  } else {
    message(glue::glue(
      "Skipping future prediction for {spec}: {basename(future_save_loc)} already exists."
    ))
    preds_future <- read_parquet(future_save_loc) %>%
      mutate(across(-cell, \(v) v / 1000))
  }

  list(
    species = spec,
    metrics = sdms %>%
      dplyr::select(model, metrics) %>%
      unnest(metrics),
    current = preds_current,
    future = preds_future,
    pa = spec_psab,
    thresholds = thresholds
  )
}


system.time({
  gulo_sdm <- run_sdm("Gulo gulo", train_names, psabs_tib)
})


# ---------------------------------------------------------------------------
# ten bc mammals: run and plot
# ---------------------------------------------------------------------------

fig_dir <- here::here("figures", "sdm_maps")
fs::dir_create(fig_dir)

mammals <- c(
  "Gulo gulo", # wolverine
  "Rangifer tarandus", # caribou
  "Ursus americanus", # black bear
  "Ursus arctos", # grizzly bear
  "Odocoileus hemionus", # mule deer
  "Alces alces", # moose, heat sensitive at southern range edge
  "Oreamnos americanus", # mountain goat, alpine
  "Ochotona princeps", # american pika, alpine, heat sensitive
  "Marmota caligata", # hoary marmot, alpine
  "Lynx canadensis" # canada lynx, deep snow specialist
)

walk(mammals, \(spec) {
  message("")
  message(glue::glue("---- {spec} ----"))

  sdm <- run_sdm(spec, train_names, psabs_tib)

  if (is.null(sdm)) {
    return()
  }

  spec_file <- str_replace_all(spec, " ", "_")

  plot_sdm(sdm, covariates[[1]], bc_poly, bc_cells) %>%
    ggsave(
      filename = here::here(fig_dir, glue::glue("{spec_file}_map.png")),
      plot = .,
      width = 10,
      height = 11,
      dpi = 300
    )
})
