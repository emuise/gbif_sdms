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
cc_index <- here::here("data", "cellcounts_species_index.parquet") %>%
  read_parquet()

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
train_names <- names(covariates)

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

# future covariate table: current climate columns replaced by the _fut columns
# (shallow copy, only the replaced columns take new memory)
cov_df_fut <- cov_df
cov_df_fut[bc_vars] <- cov_df[glue::glue("{bc_vars}_fut")]

# generate and save pseudoabscences

psabs_loc <- here::here("data", "pseudoabsences", "psabs.csv")
fs::dir_create(dirname(psabs_loc))

if (!file.exists(psabs_loc)) {
  set.seed(42)
  psabs_rows <- sample(nrow(cov_df), 10000)

  psabs_tib <- tibble(
    species = "Pseudoabsence",
    cell = cov_df$cell[psabs_rows],
    n = 0,
    row = psabs_rows
  )

  write_csv(psabs_tib, psabs_loc)
}

psabs_tib <- read_csv(psabs_loc)

# one weighted target-group background per si group, cached
make_tgb <- function(group, n = 10000) {
  savename <- here::here(
    "data",
    "pseudoabsences",
    glue::glue("tgb_{group}.csv")
  )
  if (file.exists(savename)) {
    return(read_csv(savename, show_col_types = FALSE))
  }
  message(glue::glue("making target group background for {group}"))

  tg_raw <- here::here(
    covariate_path,
    "sample_intensity",
    glue::glue("{group}-raw.tif")
  ) %>%
    rast()

  cells <- spatSample(
    tg_raw,
    n * 2,
    method = "weights",
    cells = TRUE,
    na.rm = TRUE
  )[, "cell"] %>%
    unique()

  coords <- xyFromCell(covariates, cells)

  tgb <- tibble(species = "Pseudoabsence", cell = cells, n = 0) %>%
    mutate(x = coords[, 1], y = coords[, 2], covariates[cell]) %>%
    drop_na() %>%
    slice_sample(n = n)

  write_csv(tgb, savename)
  tgb
}

groups <- fs::dir_ls(
  here::here(covariate_path, "sample_intensity"),
  regexp = "-raw.tif$"
) %>%
  basename() %>%
  str_remove("-raw.tif")

walk(groups, make_tgb)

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
  stopifnot(is.tibble(psabs_tib))
  # per-species random seed
  spec_seed <- sum(utf8ToInt(spec)) # deterministic per species, no extra packages
  set.seed(spec_seed)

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

  sdms <- fit_sdms(for_model, seed = spec_seed)

  preds_current <- predict_sdms(sdms, cov_df, for_model, "all_species")
  preds_future <- predict_sdms(sdms, cov_df_fut, for_model, "all_species")

  # store as integer 0-1000 to save space
  to_int <- \(x) mutate(x, across(-cell, \(v) as.integer(round(v * 1000))))

  spec_file <- str_replace_all(spec, " ", "_")

  write_parquet(
    to_int(preds_current),
    here::here(pred_dir, glue::glue("{spec_file}_current.parquet"))
  )
  write_parquet(
    to_int(preds_future),
    here::here(pred_dir, glue::glue("{spec_file}_future.parquet"))
  )

  list(
    species = spec,
    metrics = sdms %>%
      dplyr::select(model, metrics) %>%
      unnest(metrics),
    current = preds_current,
    future = preds_future,
    pa = spec_psab
  )
}

system.time({
  turd_sdm <- run_sdm(spec, train_names, psabs_tib)
})
system.time({
  gulo_sdm <- run_sdm("Gulo gulo", train_names, psabs_tib)
})
system.time({
  prim_sdm <- run_sdm("Dodecatheon hendersonii", train_names, psabs_tib)
})