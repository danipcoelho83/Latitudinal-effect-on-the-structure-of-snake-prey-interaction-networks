
# Latitudinal effect on the structure of snake-prey interaction networks is mediated by snake species richness
# Pinto-Coelho, D., Maia, K.P., Alencar, L.R.V., Martins, M. and Guimarães, P.R
# Date: November, 2025
# Author: Daniela Pinto-Coelho
# Aim: Using path analysis, i.e., structural equation models (SEM), to explore the importance of indirect effects of latitude on snake-prey network structure.


# Used packages
library(dplyr)
library(sf)
library(spdep) 
library(purrr)
library(spdep)
library(nlme) 
library(piecewiseSEM) 
library(ggplot2)
library(ggrepel) 


## defining the working directory
setwd("path")

## loading file 
df <- read.csv2("file.csv", sep = ";", row.names = 1)

str(df)


## Transforming geographic coordinates into a spatial object

df_sf <- st_as_sf(df,
  coords = c("Longitude", "Latitude"),
  crs = 4326  # WGS84 (graus decimais)
)


# Defining the spatial neighborhood structure 

(coords <- st_coordinates(df_sf))

knn_4  <- knearneigh(coords, k = 4)
nb_4   <- knn2nb(knn_4)

plot(knn2nb(knn_4), coords)
points(coords, pch = 16)
title(main="K nearest neighbours, k = 4")

lw_4 <- nb2listw(nb_4, style = "W")  
summary(lw_4) 

### Moran I test
run_moran <- function(var, var_name) {
  cat("\n====================================\n")
  cat("Moran's I para", var_name, "\n")
  print(moran.test(var, lw_4))
}

run_moran(df_clean$Richness, "Richness")
run_moran(df_clean$zC,        "C (Conectance)")
run_moran(df_clean$zN,       "zN (Nestedness)")
run_moran(df_clean$zM,       "zM (Modularity)")
run_moran(df_clean$zH2,      "zH2 (Complementary specialization)")
run_moran(df_clean$zDelta,   "zDelta (Txonomic diversity)")
run_moran(df_clean$zVarSize, "zVarSize (Body mass variance)")


vars_to_test <- c("Richness", "zC", "zN", "zM", "zH2", "zDelta", "zVarSize")

moran_results <- purrr::map_dfr(
  vars_to_test,
  ~ {
    v  <- df_clean[[.x]]
    mt <- moran.test(v, lw_4)
    
    est <- mt$estimate

    data.frame(
      Variable   = .x,
      Moran_I    = est[["Moran I statistic"]],
      Expected_I = est[["Expectation"]],
      Variance_I = est[["Variance"]],
      SD_I       = sqrt(est[["Variance"]]),
      p_value    = mt$p.value
    )
  }
)

moran_results


### Testing spatial autocorrelation in the residuals of the equations

# 1) Latitude -> Richness
m_richness <- lm(Richness ~ Latitude, data = df_clean)

# 2) Latitude -> Size variation among snakes
m_varsize <- lm(zVarSize ~ Latitude, data = df_clean)

# 3) Latitude -> Taxonomic distinctness
m_delta <- lm(zDelta ~ Latitude, data = df_clean)

# 4) Richness + Taxonomic distinctness + Size variation -> Conecctance
m_zC <- lm(zC ~ Richness + zDelta + zVarSize, data = df_clean)

# 5) Richness + Taxonomic distinctness + Size variation -> H2'
m_zH2 <- lm(zH2 ~ Richness + zDelta + zVarSize, data = df_clean)

# 6) Richness + Taxonomic distinctness + Size variation -> Nestedness
m_zN <- lm(zN ~ Richness + zDelta + zVarSize, data = df_clean)

# 7) Richness + Taxonomic distinctness + Size variation -> Modularity
m_zM <- lm(zM ~ Richness + zDelta + zVarSize, data = df_clean)


summary(m_richness) 
summary(m_varsize) 
summary(m_delta) 
summary(m_zC)
summary(m_zH2) 
summary(m_zN) 
summary(m_zM) 


moran_res <- function(model, listw, name) {
  res <- residuals(model)
  mt  <- moran.test(res, listw)
  data.frame(
    Equation   = name,
    Moran_I    = mt$estimate[["Moran I statistic"]],
    Expected_I = mt$estimate[["Expectation"]],
    Variance_I = mt$estimate[["Variance"]],
    SD_I       = sqrt(mt$estimate[["Variance"]]),
    p_value    = mt$p.value
  )
}


moran_residuals <- dplyr::bind_rows(
  moran_res(m_richness, lw_4, "Richness ~ Latitude"),
  moran_res(m_varsize, lw_4, "zVarSize ~ Latitude"),
  moran_res(m_delta,   lw_4, "zDelta ~ Latitude"),
  moran_res(m_zC,      lw_4, "zC ~ Richness + zDelta + zVarSize"),
  moran_res(m_zH2,     lw_4, "zH2 ~ Richness + zDelta + zVarSize"),
  moran_res(m_zN,      lw_4, "zN ~ Richness + zDelta + zVarSize"),
  moran_res(m_zM,      lw_4, "zM ~ Richness + zDelta + zVarSize")
)

moran_residuals



##### Readjusting the model by incorporating spatial correction

correlation = corExp(form = ~ Longitude + Latitude, nugget = TRUE) 


## Equations with spatial correlation detected in the residuals (p < 0.05 or marginal value).
m_delta_gls <- gls(
  zDelta ~ Latitude,
  correlation = corExp(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
)

m_zC_gls <- gls(
  zC ~ Richness + zDelta + zVarSize,
  correlation = corExp(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
)

m_zH2_gls <- gls(
  zH2 ~ Richness + zDelta + zVarSize,
  correlation = corExp(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
)

m_zN_gls <- gls(
  zN ~ Richness + zDelta + zVarSize,
  correlation = corExp(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
)

m_zM_gls <- gls(
  zM ~ Richness + zDelta + zVarSize,
  correlation = corExp(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
)


moran_res_gls <- function(model, listw, name) {
  res <- residuals(model, type = "normalized")
  mt  <- moran.test(res, listw)
  data.frame(
    Equation   = name,
    Moran_I    = mt$estimate[["Moran I statistic"]],
    Expected_I = mt$estimate[["Expectation"]],
    Variance_I = mt$estimate[["Variance"]],
    SD_I       = sqrt(mt$estimate[["Variance"]]),
    p_value    = mt$p.value
  )
}

moran_residuals_gls <- dplyr::bind_rows(
  moran_res_gls(m_delta_gls, lw_4, "zDelta ~ Latitude (GLS)"),
  moran_res_gls(m_zC_gls,   lw_4, "zC ~ Richness + zDelta + zVarSize (GLS)"),
  moran_res_gls(m_zH2_gls,   lw_4, "zH2 ~ Richness + zDelta + zVarSize (GLS)"),
  moran_res_gls(m_zN_gls,    lw_4, "zN ~ Richness + zDelta + zVarSize (GLS)"),
  moran_res_gls(m_zM_gls,    lw_4, "zM ~ Richness + zDelta + zVarSize (GLS)")
)

moran_residuals_gls


## The equation predicting connectance continued to show spatial correlation in the residuals. Testing whether the distribution of values follows a model other than the exponential one.

m_C_gls_exp <- gls(
  zC ~ Richness + zDelta + zVarSize,
  correlation = corExp(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
) 


m_C_gls_spher <- gls(
  zC ~ Richness + zDelta + zVarSize,
  correlation = corSpher(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
) 

m_C_gls_gaus <- gls(
  zC ~ Richness + zDelta + zVarSize,
  correlation = corGaus(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
) 

m_C_gls_quad <- gls(
  zC ~ Richness + zDelta + zVarSize,
  correlation = corRatio(form = ~ Longitude + Latitude, nugget = TRUE),
  data = df_clean
) 

AIC(m_C_gls_exp, m_C_gls_spher, m_C_gls_gaus, m_C_gls_quad)



## Path analysis with spatial effect

sem_spatial <- psem(
  
  m_richness_lm, # Richness ~ Latitude
  m_varsize_lm,  # zVarSize ~ Latitude
  # spatial GLS
  m_delta_gls, # zDelta ~ Latitude
  m_zC_gls,     # zC ~ Richness + zDelta + zVarSize
  m_zH2_gls,    # zH2 ~ Richness + zDelta + zVarSize
  m_zN_gls,     # zN ~ Richness + zDelta + zVarSize
  m_zM_gls,     # zM ~ Richness + zDelta + zVarSize
  data = df_clean
)


summary(sem_spatial)

coefs(sem_spatial)
(coefs_std <- coefs(sem_spatial, standardize = "scale")) 


df_paths <- coefs(sem_spatial, standardize = "scale") %>%
  as.data.frame() %>%
  select(Response, Predictor, Std.Estimate, P.Value)

df_paths



#### Path diagram

df_paths <- coefs(sem_spatial, standardize = "scale") %>%
  as.data.frame() %>%
  select(Response, Predictor, Std.Estimate, P.Value)


nodes <- tibble::tibble(
  name = c("Latitude", "Richness", "zDelta", "zVarSize",
           "zC", "zH2", "zN", "zM"),
  label = c("Latitude",
            "Rich",
            "TaxDiv",
            "VarSize",
            "Conn",
            "H2'",
            "Nest",
            "Mod"),
  x = c(0,-1,0,1,-1.5,-0.5,0.5,1.5),
  y = c(3,2,2,2,1,1,1,1)
)


edges <- df_paths %>%
  left_join(nodes, by = c("Predictor" = "name")) %>%
  rename(x_from = x, y_from = y, label_from = label) %>%
  left_join(nodes, by = c("Response" = "name")) %>%
  rename(x_to = x, y_to = y, label_to = label)

edges_plot <- edges %>%
  mutate(
    sign = ifelse(Std.Estimate > 0, "positive", "negative"),
    sig  = ifelse(P.Value < 0.05, "significant", "ns"),
    weight = abs(Std.Estimate)
  )



edges_labels <- edges_plot %>%
  mutate(
    x_mid = (x_from + x_to) / 2,
    y_mid = (y_from + y_to) / 2,
    coef_label = sprintf("%.2f", Std.Estimate),
    x_mid = dplyr::case_when(
  Predictor == "Latitude" & Response == "Richness" ~ x_mid - 0.23,
  Predictor == "Latitude" & Response == "zVarSize" ~ x_mid + 0.23,
  Predictor == "Richness" & Response == "zN" ~ x_mid - 0.25,
  Predictor == "Richness" & Response == "zC" ~ x_mid - 0.18,
  Predictor == "Richness" & Response == "zH2" ~ x_mid - 0.25,
  Predictor == "Richness" & Response == "zN" ~ x_mid - 0.31,
      TRUE ~ x_mid - 0.15),
    y_mid = dplyr::case_when(
  Predictor == "Richness" & Response == "zN" ~ y_mid + 0.04,
  Predictor == "Richness" & Response == "zH2" ~ y_mid + 0.13,
  Predictor == "Richness" & Response == "zC" ~ y_mid + 0.04,
      TRUE ~ y_mid
    )
  ) %>%
  filter(P.Value < 0.05)  


(gg_sem <- ggplot() +
  geom_segment(
    data = edges_plot,
    aes(x = x_from, y = y_from,
        xend = x_to, yend = y_to,
        size = weight,
        color = sign,
        linetype = sig,
        alpha = sig),
    arrow   = arrow(length = unit(0.2, "cm"), 
                    type = "closed"),
    lineend = "round"
  ) +
  geom_label(
    data = nodes,
    aes(x = x, y = y, label = label),
    fill         = "white",
    color        = "black",
    size         = 4.7,
    label.size   = 1.5,
    label.padding = unit(0.6, "lines"),
    label.r      = unit(0.7, "lines")
  ) +
  geom_text(
    data = edges_labels,
    aes(x = x_mid, y = y_mid, label = coef_label),
    size     = 4.2,
    fontface = "bold" ) +
  scale_size_continuous(range = c(0.5, 2.7), guide = "none") +
  scale_color_manual(
    values = c("positive" = "#1f78b4",   # azul
               "negative" = "#e31a1c"),  # vermelho
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c("significant" = "solid", "ns" = "dashed"),
    guide = "none"
  ) +
  scale_alpha_manual(
    values = c("significant" = 1, "ns" = 0.35),
    guide = "none"
  ) +
  coord_equal(xlim = c(-2, 2), ylim = c(0.5, 3.5), expand = FALSE) +
  theme_void())

