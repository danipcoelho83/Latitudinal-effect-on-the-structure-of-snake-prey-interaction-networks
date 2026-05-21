
# Latitudinal effect on the structure of snake-prey interaction networks is mediated by snake species richness
# Pinto-Coelho, D., Maia, K.P., Alencar, L.R.V., Martins, M. and Guimarães, P.R
# Date: August, 2025
# Author: Daniela Pinto-Coelho
# Aim: Calculating the index of diversity and taxonomic distinctness from the average taxonomic distances between the snake species that make up the network (Clarke & Warwick 1998, 2001).

## Defining work diretory
setwd("path")

###### Used packages
library(dplyr)
library(stringr)
library(janitor)
library(fuzzyjoin)
library(tidyr)
library(tibble)
library(vegan)


## loading file 
df_tax <- read.csv("taxon_snakes.csv", sep = ";", row.names = 1)

str(df_tax)

## Check and standarize spaces
df_tax_clean <- df_tax %>%
  mutate(across(
    c(Species, Subfamily, Family, Superfamily, Suborder),
    ~ str_squish(.)   # remove leading/leading/trailing double spaces
  ))


## Verification report
diff_spaces <- df_tax %>%
  mutate(across(
    c(Species, Subfamily, Family, Superfamily, Suborder),
    ~ str_squish(.)
  )) %>%
  mutate(row = row_number()) %>%
  pivot_longer(-c(row, Code)) %>%
  rename(original = value) %>%
  mutate(clean = df_tax_clean %>%
           pivot_longer(-c(Code)) %>%
           pull(value)) %>%
  filter(original != clean)

## Displays differences found
diff_spaces
str(diff_spaces)

## Capitalization check
capitalization_check <- df_tax_clean %>%
  mutate(Species_wrong_format = ifelse(
    Species != str_to_sentence(str_to_lower(Species)),
    TRUE, FALSE
  )) %>%
  filter(Species_wrong_format == TRUE)

capitalization_check

## Check for duplicates
duplicated_species <- df_tax_clean %>%
  count(Species) %>%
  filter(n > 1)

duplicated_species

## Detecting misspellings
similar_names <- stringdist_inner_join(
  df_tax_clean %>% select(Species),
  df_tax_clean %>% select(Species),
  by = "Species",
  method = "lv",
  max_dist = 2   # Tolerance level (adjust if desired)
) %>%
  filter(Species.x != Species.y)

similar_names

## Check for unexpected NAs
na_check <- df_tax_clean %>%
  summarise(across(everything(), ~ sum(is.na(.))))

## Extracting the genus from snake species and creating a column with the information
df_tax <- df_tax %>%
  mutate(
    Genus = word(Species, 1)
  )


#### Creating a dataframe with taxon information by network
taxon_networks <- df_tax %>%
  group_by(Code) %>%
  summarise(
    Genus       = n_distinct(Genus,       na.rm = TRUE),
    Subfamily   = n_distinct(Subfamily,   na.rm = TRUE),
    Family      = n_distinct(Family,      na.rm = TRUE),
    Superfamily = n_distinct(Superfamily, na.rm = TRUE),
    Suborder    = n_distinct(Suborder,    na.rm = TRUE),
    .groups = "drop"
  )


## Calculating the taxonomic diversity index (Delta+) 
### Taxonomy classification (Species, Genus, Subfamily, Family, Superfamily e Suborder)
data <- read.csv("file.csv", sep = "", stringsAsFactors = FALSE)

taxon_snakes <- data %>%
  select(-1) %>%  
  distinct(across(1), .keep_all = TRUE) %>% 
  tibble::column_to_rownames(var = colnames(.)[1]) 

  taxon_networks <- data %>%
  select(Code, Species) %>%
  count(Code, Species) %>% 
  pivot_wider(
    names_from = Species,
    values_from = n,
    values_fill = 0   
  )  %>% tibble::column_to_rownames(var = colnames(.)[1]) 
  
  
# Step 1: Calculate the taxonomic distances between the snakes
taxdis <- taxa2dist(taxon_snakes, varstep = FALSE, check = TRUE)

plot(hclust(taxdis), hang = -1, main = "Dendrogram Taxonomic Diversity", cex = 0.4)

# Step 2: Based on the taxonomic distances between species, calculate the taxonomic diversity index

(index <- taxondive(taxon_networks, taxdis))

# Summary 
sidx <- summary(index)

# Dataframe containing the results 
taxondive_df <- sidx %>%
  as.data.frame() %>%
  rownames_to_column(var = "Code") %>%
  filter(Code != "Expected")

