
# Latitudinal effect on the structure of snake-prey interaction networks is mediated by snake species richness
# Pinto-Coelho, D., Maia, K.P., Alencar, L.R.V., Martins, M. and Guimarães, P.R
# Date: August, 2025
# Author: Daniela Pinto-Coelho
# Aim: Calculating specialization at the network level (complementary specialization - H2'), which measures specialization in relation to resource availability by assessing the degree of niche overlap between the snake species that make up the analyzed network.


## defining the working directory
setwd("path")

## Used packages
library(bipartite)
library(dplyr)
library(purrr)
library(tibble)
library(tools)

## Paths
base_dir   <- "path"
scriptsDir <- file.path(base_dir, "R")
dataDir    <- file.path(base_dir, "R", "Datasets")
resultsDir     <- file.path(base_dir, "Results")

# Using the null model 2 of Bascompte et al. 2003
source(file.path(scriptsDir, "2.NullModel2.R"))

set.seed(123)  # Ensuring reproducibility


## Listing network files
net_names <- list.files(dataDir, pattern = "\\.csv$", full.names = FALSE)
net_paths <- file.path(dataDir, net_names)

length(net_paths)  # number of networks expected


## Function for: H2' observed + NullModel2
calc_H2_obs_null <- function(web_mat, mat_name, n_null = 1000) {
  
  ## H2' observed (using H2_integer = FALSE - binary array)
  H2_obs_vec <- H2fun(web_mat, H2_integer = FALSE)
  H2_obs     <- unname(H2_obs_vec["H2"])
  
  ## Generating null networks with NullModel2
  null_list <- NullModel2(
    mat      = web_mat,
    mat_name = mat_name,
    write    = FALSE,
    R        = n_null
  )
  
  ## Calculating H2' for each null network (also with H2_integer = FALSE)
  H2_null <- map_dbl(null_list, ~ {
    v <- H2fun(.x, H2_integer = FALSE)
    unname(v["H2"])
  })
  
  H2_null_mean <- mean(H2_null)
  H2_null_sd   <- sd(H2_null)
  
  tibble(
    H2_obs         = H2_obs,
    H2_null_mean   = H2_null_mean,
    H2_null_sd     = H2_null_sd,
    H2_z_score         = ifelse(H2_null_sd > 0,
                            (H2_obs - H2_null_mean) / H2_null_sd,
                            NA_real_),
    H2_null_q2.5   = quantile(H2_null, 0.025),
    H2_null_q50    = quantile(H2_null, 0.50),
    H2_null_q97.5  = quantile(H2_null, 0.975),
    p_upper        = mean(H2_null >= H2_obs),
    p_lower        = mean(H2_null <= H2_obs)
  )
}


## Loop for all networks

files <- list.files(dataDir, pattern = "\\.csv$", full.names = TRUE)

H2_summary <- map_dfr(files, function(f) {
  
  # network name
  mat_name <- file_path_sans_ext(basename(f))
  
  # reading
  df <- read.csv(
    f,
    header      = TRUE,
    row.names   = 1,
    check.names = FALSE,
    sep         = ";",
    strip.white = TRUE
  )
  
  # to ensure it is numerical
  df[] <- lapply(df, function(x) as.numeric(as.character(x)))
  
  # array
  mat <- as.matrix(df)
  
  # Calculate H2' + null model 2
  res <- calc_H2_obs_null(
    web_mat  = mat,
    mat_name = mat_name,
    n_null   = 1000   # Change here if you want another N of null networks
  )
  
  # add filename
  res |>
    mutate(network = basename(f), .before = 1)
})

## rounding off
H2_summary <- H2_summary %>%
  mutate(across(where(is.numeric), ~ round(., 4)))


# Checking
print(head(H2_summary))

# Saving
out_file <- file.path(resultsDir, "name.csv")

write.csv2(
  H2_summary,
  file      = out_file,
  row.names = FALSE
)

cat("Results saved in:\n", out_file, "\n")

