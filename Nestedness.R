
# Latitudinal effect on the structure of snake-prey interaction networks is mediated by snake species richness
# Pinto-Coelho, D., Maia, K.P., Alencar, L.R.V., Martins, M. and Guimarães, P.R
# Date: August, 2025
# Author: Daniela Pinto-Coelho
# Aim: Calculate the nestedness (NODF2) of snake-prey networks using the null model 2 of Bascompte et al. (2003).

# Used packages
library(stringr)
library(bipartite)
library(plyr)

## defining the working directory
setwd("path")

source("2.NullModel2.R") 


# === Detecting potential spelling errors/duplicates in datasets ===
# Detects the separator (, or ;);
# Sanitizes names/strings to UTF-8;
# Checks for duplicates in the 1st column (rows) and in column names;
# Generates a report (detailed + summary) that you can open and use to correct the original '.csv'.


path <- "path"
out_report <- "path/duplicate_report.csv"

# List of files.csv
net_names <- list.files(path, pattern = "\\.csv$", full.names = FALSE)
net_paths <- file.path(path, net_names)


## Auxiliary functions (UTF-8)

# Step 1: Converts strings safely to UTF-8
safe_utf8 <- function(x) {
  z <- iconv(x, from = "", to = "UTF-8", sub = NA)
  na <- is.na(z)
  if (any(na)) {
    z[na] <- iconv(x[na], from = "", to = "UTF-8", sub = "byte")
  }
  z
}

# Detects separator, respecting encoding
.guess_sep <- function(file) {
  l1 <- tryCatch(readLines(file, n = 1, warn = FALSE, encoding = "UTF-8"),
                 error = function(e) character())
  if (!length(l1)) {
    l1 <- tryCatch(readLines(file, n = 1, warn = FALSE, encoding = "Latin1"),
                   error = function(e) "")
  }
  l1 <- safe_utf8(l1)
  n_semicolon <- length(gregexpr(";", l1, fixed = TRUE)[[1]])
  n_comma     <- length(gregexpr(",", l1, fixed = TRUE)[[1]])
  if (is.finite(n_semicolon) && is.finite(n_comma) && n_semicolon > n_comma) ";" else ","
}

# Normalizes keys (optional): trim, collapses spaces, lowercase
.normalize_keys <- function(x, trim = TRUE, collapse_ws = TRUE, tolower_case = TRUE) {
  x <- safe_utf8(x)
  if (trim) x <- trimws(x)
  if (collapse_ws) x <- gsub("\\s+", " ", x, perl = TRUE)
  if (tolower_case) x <- tolower(x)
  x
}


## Step 2: Checking for duplicates in one file

check_file_duplicates <- function(file,
                                  normalize_rows = TRUE,
                                  normalize_cols = TRUE,
                                  verbose = TRUE) {
  cat(sprintf("\n>>> Checking: %s\n", basename(file)))
  
  sep <- .guess_sep(file)
  
  # Try reading in UTF-8; if that fails, try Latin1
  df <- tryCatch(
    {
      if (sep == ",") {
        read.csv(file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
      } else {
        read.csv2(file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
      }
    },
    error = function(e) NULL
  )
  
  if (is.null(df)) {
    df <- if (sep == ",") {
      read.csv(file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "Latin1")
    } else {
      read.csv2(file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "Latin1")
    }
  }
  
  # Converts column names to UTF-8
  colnames(df) <- safe_utf8(colnames(df))
  
  if (ncol(df) < 2) {
    warning(sprintf("File %s has fewer than 2 columns — it doesn't look like an array.", basename(file)))
    return(list(
      file = basename(file),
      dup_rows = data.frame(name = character(), n = integer()),
      dup_cols = data.frame(name = character(), n = integer()),
      n_dup_rows = 0L,
      n_dup_cols = 0L
    ))
  }
  
  # 1st column = row keys (UTF-8)
  row_keys_raw <- safe_utf8(df[[1]])
  col_keys_raw <- safe_utf8(colnames(df)[-1])
  
  row_keys <- if (normalize_rows) .normalize_keys(row_keys_raw) else row_keys_raw
  col_keys <- if (normalize_cols) .normalize_keys(col_keys_raw) else col_keys_raw
  
  dup_row_names <- sort(unique(row_keys[duplicated(row_keys)]))
  dup_col_names <- sort(unique(col_keys[duplicated(col_keys)]))
  
  dup_rows_df <- if (length(dup_row_names)) {
    data.frame(
      name = dup_row_names,
      n = as.integer(tabulate(match(row_keys, dup_row_names))),
      stringsAsFactors = FALSE
    )
  } else data.frame(name = character(), n = integer(), stringsAsFactors = FALSE)
  
  dup_cols_df <- if (length(dup_col_names)) {
    data.frame(
      name = dup_col_names,
      n = as.integer(tabulate(match(col_keys, dup_col_names))),
      stringsAsFactors = FALSE
    )
  } else data.frame(name = character(), n = integer(), stringsAsFactors = FALSE)
  
  if (verbose) {
    cat("---", basename(file), "---\n")
    if (nrow(dup_rows_df)) {
      cat("Duplicates in the 1st column (rows):\n")
      print(dup_rows_df, row.names = FALSE)
    } else {
      cat("No duplicates in the 1st column (rows).\n")
    }
    if (nrow(dup_cols_df)) {
      cat("Duplicates in column names:\n")
      print(dup_cols_df, row.names = FALSE)
    } else {
      cat("No duplicates in column names.\n")
    }
  }
  
  list(
    file = basename(file),
    dup_rows = dup_rows_df,
    dup_cols = dup_cols_df,
    n_dup_rows = nrow(dup_rows_df),
    n_dup_cols = nrow(dup_cols_df)
  )
}


## Step 3: Implement for all networks and consolidate

diagnose_duplicates <- function(net_paths,
                                normalize_rows = TRUE,
                                normalize_cols = TRUE,
                                save_csv = NULL) {
  
  res_list <- lapply(net_paths, function(p)
    check_file_duplicates(p, normalize_rows = normalize_rows, normalize_cols = normalize_cols, verbose = TRUE))
  
  rows_part <- do.call(rbind, lapply(res_list, function(x) {
    if (!nrow(x$dup_rows)) return(NULL)
    data.frame(file = safe_utf8(x$file), type = "rowname",
               name = safe_utf8(x$dup_rows$name), count = x$dup_rows$n, stringsAsFactors = FALSE)
  }))
  cols_part <- do.call(rbind, lapply(res_list, function(x) {
    if (!nrow(x$dup_cols)) return(NULL)
    data.frame(file = safe_utf8(x$file), type = "colname",
               name = safe_utf8(x$dup_cols$name), count = x$dup_cols$n, stringsAsFactors = FALSE)
  }))
  
  dup_report <- rbind(rows_part, cols_part)
  if (is.null(dup_report)) {
    dup_report <- data.frame(file = character(), type = character(), name = character(), count = integer())
  } else {
    rownames(dup_report) <- NULL
  }
  
  summary_df <- data.frame(
    file = vapply(res_list, function(x) safe_utf8(x$file), ""),
    n_dup_row_names = vapply(res_list, `[[`, 0L, "n_dup_rows"),
    n_dup_col_names = vapply(res_list, `[[`, 0L, "n_dup_cols"),
    stringsAsFactors = FALSE
  )
  
  cat("\n===== SUMMARY BY FILE =====\n")
  print(summary_df, row.names = FALSE)
  
  if (!is.null(save_csv)) {
    out_det <- safe_utf8(sub("\\.csv$", "_detailed.csv", save_csv, perl = TRUE))
    out_sum <- safe_utf8(sub("\\.csv$", "_summary.csv",  save_csv, perl = TRUE))
    write.csv(dup_report, file = out_det, row.names = FALSE, fileEncoding = "UTF-8")
    write.csv(summary_df, file = out_sum, row.names = FALSE, fileEncoding = "UTF-8")
    cat("\nSaved reports em:\n", out_det, "\n", out_sum, "\n", sep = "")
  }
  
  invisible(list(detailed = dup_report, summary = summary_df))
}


## Step 4: Run the diagnosis

out <- diagnose_duplicates(
  net_paths,
  normalize_rows = TRUE,   # compares "Boa  imperator" == "boa imperator" (for example)
  normalize_cols = TRUE,
  save_csv = out_report    # generate *_detailed.csv e *_summary.csv
)


## After correcting any potential problems, proceed with the nestedness (NODF2) analysis.

set.seed(123)  # Guaranteeing the reproducibility of NullModel2

# Paths
base_dir   <- "path"
scriptsDir <- file.path(base_dir, "R")
dataDir    <- file.path(base_dir, "R", "Datasets")
outDir     <- file.path(base_dir, "Results")

# Ensures that the results folder exists
if (!dir.exists(outDir)) dir.create(outDir, recursive = TRUE)

# Loads null model 2
source(file.path(scriptsDir, "2.NullModel2.R"))


## List files
net_names <- list.files(dataDir, pattern = "\\.csv$", full.names = FALSE)
net_paths <- file.path(dataDir, net_names)

if (length(net_paths) == 0L) stop("No CSV found in: ", dataDir)


## Used functions

# Reading the files assuming the separator is a semicolon (csv2)
read_net <- function(fpath) {
  df <- read.csv2(fpath, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
  # ensures that the matrix is numerical
  m <- as.matrix(df)
  storage.mode(m) <- "double"
  # replace NA with 0 (if present)
  m[is.na(m)] <- 0
  # quick checks
  if (any(m < 0, na.rm = TRUE)) stop("Negative values found in ", basename(fpath))
  if (nrow(m) == 0 || ncol(m) == 0) stop("Empty matrix in ", basename(fpath))
  m
}

compute_nested_stats <- function(mat, R = 1000L) {
  # NODF2 observed
  nodf_obs <- bipartite::nested(mat, method = "NODF2")
  
  # Null networks
  null_nets <- NullModel2(mat = mat, mat_name = "serpentes", write = FALSE, R = R)
  
  # Calculating NODF2 for all null networks
  null_nodf <- plyr::ldply(null_nets, bipartite::nested, method = "NODF2")
  nodf_null_vec <- as.numeric(null_nodf[[1]])
  
  # Statistics
  m  <- mean(nodf_null_vec, na.rm = TRUE)
  sd <- stats::sd(nodf_null_vec, na.rm = TRUE)
  
  # p-value
  p  <- sum(nodf_null_vec >= nodf_obs, na.rm = TRUE) / sum(!is.na(nodf_null_vec))
  
  Nrelative <- (nodf_obs - m) / m
  ZscoreN   <- (nodf_obs - m) / sd
  
  list(nestedness = nodf_obs,
       p = p,
       mean = m,
       desvpad = sd,
       Nrelative = Nrelative,
       ZscoreN = ZscoreN)
}


## Pipeline
results <- data.frame(
  net        = net_names,
  nestedness = NA_real_,
  p          = NA_real_,
  mean       = NA_real_,
  desvpad    = NA_real_,
  Nrelative  = NA_real_,
  ZscoreN    = NA_real_,
  stringsAsFactors = FALSE
)

cat(sprintf("%d networks found. Starting...\n", length(net_paths)))

for (i in seq_along(net_paths)) {
  fname <- net_names[i]
  fpath <- net_paths[i]
  cat(sprintf("[%d/%d] %s ... ", i, length(net_paths), fname))
  t0 <- proc.time()[3]
  
  # TryCatch to continue even if one of the networks fails
  out <- tryCatch({
    mat <- read_net(fpath)
    compute_nested_stats(mat, R = 1000L)   # Adjust the value of R if desired
  }, error = function(e) {
    message("\n  ERRO em ", fname, ": ", e$message)
    NULL
  })
  
  if (!is.null(out)) {
    results$nestedness[i] <- out$nestedness
    results$p[i]          <- out$p
    results$mean[i]       <- out$mean
    results$desvpad[i]    <- out$desvpad
    results$Nrelative[i]  <- out$Nrelative
    results$ZscoreN[i]    <- out$ZscoreN
    dt <- round(proc.time()[3] - t0, 2)
    cat("ok (", dt, "s )\n", sep = "")
  } else {
    cat("falhou.\n")
  }
}


## Saving results
out_csv <- file.path(outDir, "Nestedness.csv")
write.csv2(results, out_csv, row.names = FALSE)
cat("Results saved in:\n", out_csv, "\n", sep = "")

       