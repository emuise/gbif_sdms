library(tidyverse)
library(terra)
library(curl)
library(whitebox)
whitebox::install_whitebox()

covariate_path <- here::here("data", "covariates")
fs::dir_create(dirname(covariate_path))
scratch <- here::here("scratch")
fs::dir_create(scratch)

# bc boundary, saved once so later scripts never call bcmaps (which downloads
# on first use, and cluster compute nodes have no internet). read it with
# terra::vect(here::here("data", "bc_boundary", "bc_bound_hres.gpkg"))
bc_bound_path <- here::here("data", "bc_boundary", "bc_bound_hres.gpkg")

if (!file.exists(bc_bound_path)) {
  fs::dir_create(dirname(bc_bound_path))
  bcmaps::bc_bound_hres() %>%
    terra::vect() %>%
    terra::writeVector(bc_bound_path)
}


# this function downloads a zipped file to scratch, and then unzips it into the covariates folder
# it only extracts rasters (tif files)
download_unzip <- function(url) {
  zip_path <- here::here(scratch, basename(url))
  fs::dir_create(dirname(zip_path))

  if (!file.exists(zip_path)) {
    message(glue::glue("Downloading {basename(url)}..."))
    part_path <- paste0(zip_path, ".part")
    res <- curl::multi_download(
      url,
      destfile = part_path,
      resume = TRUE,
      progress = TRUE
    )
    stopifnot(res$success, res$status_code %in% c(200, 206))
    file.rename(part_path, zip_path)
  } else {
    message(glue::glue("{basename(url)} already downloaded. Skipping."))
  }

  uz_fold <- here::here(
    covariate_path,
    url %>% basename() %>% tools::file_path_sans_ext()
  )
  fs::dir_create(uz_fold)

  all_names <- utils::unzip(zip_path, list = TRUE)$Name
  tif_files <- grep("\\.tif$", all_names, value = TRUE)

  existing <- fs::dir_ls(uz_fold, type = "file")
  if (length(existing) >= length(tif_files) && length(tif_files) > 0) {
    message(glue::glue("{basename(uz_fold)} already extracted. Skipping."))
  } else {
    message(glue::glue(
      "Extracting {length(tif_files)} raster(s) to {uz_fold}..."
    ))
    utils::unzip(
      zip_path,
      files = tif_files,
      exdir = uz_fold,
      junkpaths = TRUE
    )
  }

  message(glue::glue("Done: {basename(url)}"))

  fs::dir_ls(here::here(uz_fold))
}

# climate
# these links are from here: https://adaptwest.databasin.org/pages/adaptwest-climatena/
download_unzip(
  "https://s3-us-west-2.amazonaws.com/www.cacpd.org/CMIP6v73/normals/Normal_1991_2020_bioclim.zip"
)
download_unzip(
  "https://s3-us-west-2.amazonaws.com/www.cacpd.org/CMIP6v73/ensembles/ensemble_13GCMs_ssp585_2081_2100_bioclim.zip"
)


# snap raster to project all other rasters to
snap <- here::here(covariate_path, "Normal_1991_2020_bioclim") %>%
  fs::dir_ls() %>%
  head(1) %>%
  rast()

# make it a snap raster of 0s where values exist
snap <- classify(snap, cbind(-Inf, Inf, 0))

snap_bound <- ext(snap) %>%
  vect(crs = snap)

snap_poly <- as.polygons(snap, dissolve = T)

# human footprint index
hfi_path <- fs::dir_create(covariate_path, "hfi")

hfi_download <- function(url) {
  dest <- file.path(hfi_path, basename(url))
  if (file.exists(dest)) {
    message(glue::glue("Already done: {basename(url)}"))
    return(dest)
  }
  scratchfile <- here::here("scratch", basename(url))
  if (!file.exists(scratchfile)) {
    res <- multi_download(
      url,
      destfile = scratchfile,
      resume = TRUE,
      progress = TRUE
    )
    stopifnot(res$success, res$status_code %in% c(200, 206))
  }
  hfi <- rast(scratchfile)
  message("Downloaded HFI")

  snap_proj_file <- here::here("scratch", "snap_hfi.tif")

  if (!file.exists(snap_proj_file)) {
    message("Making projected snap file and saving")
    ply <- snap_poly %>%
      project(hfi)

    r_mask <- rasterize(ply, hfi) %>%
      trim() %>%
      writeRaster(snap_proj_file, overwrite = T)
  }

  snap_proj <- rast(snap_proj_file)

  message("Aligning to climate rasters: crop mask cover project")
  hfi <- hfi %>%
    crop(snap_proj, mask = T) %>%
    # trim() %>%
    cover(snap_proj) %>%
    project(snap, method = "mean", threads = T)

  writeRaster(hfi, dest)
  message(glue::glue("Done: {basename(url)}"))
  return(dest)
}
# url from here https://wcshumanfootprint.org/data-access
# single years
hfi_download(
  "https://storage.googleapis.com/hii-export/2020-01-01/hii_2020-01-01.tif"
)

# all years
glue::glue(
  "https://storage.googleapis.com/hii-export/{c(2015:2020)}-01-01/hii_{c(2015:2020)}-01-01.tif"
) %>%
  map(hfi_download)

# DEM and other derived data
download_elev <- function() {
  elev_dir <- here::here(covariate_path, "elev")

  files <- c("dem", "twi", "tri")

  if (all(file.exists(here::here(elev_dir, glue::glue("{files}.tif"))))) {
    message("All DEM based files already downloaded and aligned")
    return(fs::dir_ls(elev_dir))
  }
  fs::dir_create(elev_dir)
  elev <- geodata::elevation_global(0.5, "scratch")

  elev_snap_loc <- here::here("scratch", "snap_elev.tif")

  if (!file.exists(elev_snap_loc)) {
    snap_elev <- snap_poly %>%
      project(elev) %>%
      rasterize(elev) %>%
      trim() %>%
      writeRaster(elev_snap_loc)
  }

  snap_elev <- rast(elev_snap_loc)

  elev_a_loc <- here::here(elev_dir, "dem.tif")

  if (!file.exists(elev_a_loc)) {
    elev_aligned <- elev %>%
      crop(snap_elev, mask = T) %>%
      project(snap, threads = T, method = "average") %>%
      writeRaster(elev_a_loc)
  }

  elev_aligned <- rast(elev_a_loc)

  tri_loc <- here::here(elev_dir, "tri.tif")

  if (!file.exists(tri_loc)) {
    tri <- terrain(elev_aligned, v = "TRI") %>%
      writeRaster(tri_loc)
  }

  twi_loc <- here::here(elev_dir, "twi.tif")

  if (!file.exists(twi_loc)) {
    # breach depressions (carves through barriers rather than filling/flattening)
    breached_file <- here::here("scratch", "elev_breached.tif")
    wbt_breach_depressions_least_cost(
      dem = elev_a_loc,
      output = breached_file,
      dist = 5, # search radius (cells) for the least-cost breach path; increase if pits persist
      fill = TRUE # fill any depressions that couldn't be breached within `dist`
    )

    slope_file <- here::here("scratch", "slope.tif")
    wbt_slope(breached_file, slope_file)

    sca_file <- here::here("scratch", "sca.tif")
    wbt_d_inf_flow_accumulation(
      breached_file,
      sca_file,
      out_type = "Specific Contributing Area"
    )

    wbt_wetness_index(sca_file, slope_file, twi_loc)
  }
  twi <- rast(twi_loc)

  message(
    "Downloaded and aligned elev (climateNA), calculated TRI (terra), and TWI (whiteboxtools)"
  )
  return(fs::dir_ls(elev_dir))
}

download_elev()


# soils
# data had to be downloaded and unzipped from here
# https://www.earthdata.nasa.gov/data/catalog/ornl-cloud-nacp-mstmip-unified-na-soilmap-1242-1
# there is a way to do it programmatically but involves a bit of painful authentication
# unzip into here::here("data", "covariates", "soil", "raw")

soil_loc <- here::here(covariate_path, "soil")

soil_vars <- c("Subsoil_pH", "Topsoil_Organic_Carbon", "Topsoil_Silt_Fraction")
all_sfiles <- fs::dir_ls(
  here::here(soil_loc, "raw"),
  regexp = ".tif$",
  recurse = T
)

subset_soils <- map(
  soil_vars,
  \(x) {
    savename <- here::here(soil_loc, glue::glue("{x}.tif"))
    if (file.exists(savename)) {
      return(savename)
    }
    print(x)
    r <- str_subset(all_sfiles, x) %>%
      rast() %>%
      project(snap, method = "near")

    names(r) <- x
    writeRaster(r, savename)
    return(savename)
  },
  .progress = T
)

# IUCN range maps
# manually download from https://www.iucnredlist.org/resources/spatial-data-download
# unzip into here::here("data", "covariates", "iucn", "raw")
# then run this section

iucn_loc <- here::here("data", "covariates", "iucn")

iucn_folds <- fs::dir_ls(here::here(iucn_loc, "raw"))

map(iucn_folds, \(fold) {
  savename <- glue::glue(
    here::here(iucn_loc, fold %>% basename() %>% str_to_lower()),
    ".gpkg"
  )

  if (file.exists(savename)) {
    return(savename)
  }

  print(basename(fold))

  rangemaps <- fs::dir_ls(fold, regexp = ".shp$") %>%
    vect()

  rm_crop <- rangemaps %>%
    crop(
      snap_poly %>%
        project(rangemaps)
    ) %>%
    project(snap_poly)

  writeVector(rm_crop, savename)
})

# land cover
# from here https://www.cec.org/north-american-environmental-atlas/land-cover-30m-2020/

# run sbatch 00a_fractional_land_cover.sh on nibi to generate fractional land cover
# it is extremely slow locally (3 hours * 19) =~ 2.5 days
# but cluster can process easily in parallel

url <- "https://www.cec.org/files/atlas_layers/1_terrestrial_ecosystems/1_01_0_land_cover_2020_30m/land_cover_2020v2_30m_tif.zip"

download_unzip(url)

cec_classes <- c(
  "conifers",
  "taiga",
  "evergreen",
  "tropical",
  "deciduous",
  "mixed",
  "tropical_shrubland",
  "temperate_shrubland",
  "tropical_grassland",
  "temperate_grassland",
  "polar_shrubland",
  "polar_grassland",
  "polar_barren",
  "wetland",
  "cropland",
  "barren",
  "urban",
  "water",
  "snow"
)

lc_paths <- here::here(
  covariate_path,
  "landcover",
  glue::glue("lc_frac_{cec_classes}.tif")
)

if (!all(fs::file_exists(lc_paths))) {
  # this basically sends the task to the cluster computer. it will NOT work to run locally
  system2(
    "sbatch",
    here::here("scripts", "00a_fractional_land_cover.sh"),
    stdout = TRUE
  )
}



lc_files <- here::here(covariate_path, "landcover") %>%
  fs::dir_ls() 

lc_names <- basename(lc_files) %>%
  tools::file_path_sans_ext() %>%
  str_remove("lc_")

lc <- lc_files %>%
  rast()

names(lc) <- lc_names

grassland <- subset(lc, names(lc) %>% str_detect("grassland")) %>% sum()
names(grassland) = "grassland"
shrubland <- subset(lc, names(lc) %>% str_detect("shrubland")) %>% sum()
names(shrubland) = "shrubland"
unveg <- subset(lc, names(lc) %>% str_detect("barren|snow|taiga|urban|water")) %>% sum()
names(unveg) = "unvegetated"
evergreen <- subset(lc, c("frac_evergreen", "frac_conifers")) %>% sum()
names(evergreen) = "evergreen"
cropland <- lc$frac_cropland
names(cropland) = "cropland"
deciduous <- lc$frac_deciduous
names(deciduous) = "deciduous"
mixed <- lc$frac_mixed
names(mixed) = "mixed"
tropical <- lc$frac_tropical
names(tropical) = "tropical"

map(list(grassland, shrubland, unveg, evergreen, cropland, deciduous, mixed, tropical), \(x){
  print(names(x))
  savename <- here::here(covariate_path, "landcover_input", glue::glue("{names(x)}.tif"))
  if(file.exists(savename)) {
    return(savename)
  }
  fs::dir_create(dirname(savename))
  writeRaster(x, savename)
  savename
})
