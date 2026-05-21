
# Latitudinal effect on the structure of snake-prey interaction networks is mediated by snake species richness
# Pinto-Coelho, D., Maia, K.P., Alencar, L.R.V., Martins, M. and Guimarães, P.R
# Date: August, 2025
# Author: Daniela Pinto-Coelho
# Aim: Calculate the network size and Connectance of snake-prey networks


## defining the working directory
setwd("path")

# Paths
dataDir <- "path"
outDir  <- "path/Results"
if (!dir.exists(outDir)) dir.create(outDir, recursive = TRUE)

net_names <- list.files(dataDir, pattern = "\\.csv$", full.names = FALSE)
net_paths <- file.path(dataDir, net_names)
if (length(net_paths) == 0) stop("No csv found in: ", dataDir)


## Auxiliary function for reading networks
read_net <- function(fpath) {
  df <- read.csv2(fpath, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
  m  <- as.matrix(df)
  storage.mode(m) <- "double"
  m[is.na(m)] <- 0
  m
}


## Calculating network size and Connectance
results <- data.frame(
  net         = net_names,
  snakes      = NA_integer_,
  prey      = NA_integer_,
  size        = NA_integer_,
  links       = NA_integer_,
  connectance = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_along(net_paths)) {
  mat <- read_net(net_paths[i])
  
  snakes <- nrow(mat)
  prey <- ncol(mat)
  
  # Binarize for Connectance (any value > 0 becomes 1)
  bin <- (mat > 0) * 1L
  
  # number of real links
  L <- sum(bin)
  
  # Connectance = L / (n_rows * n_cols)
  C <- if (snakes * prey > 0) L / (snakes * prey) else NA_real_
  
  results$snakes[i]      <- snakes
  results$prey[i]      <- prey
  results$size[i]        <- snakes + prey
  results$links[i]       <- L
  results$connectance[i] <- C
}


## Save results
out_csv <- file.path(outDir, "Size_Connectance.csv")
write.csv2(results, out_csv, row.names = FALSE)
cat("Results saved in:\n", out_csv, "\n")
