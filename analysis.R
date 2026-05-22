# EP2020-32 and Lo82 need be removed because the plants are not homogeneous. 

# Please remove data from container 20 and 47 since their data are not usable.

# for traits “Area_mm”, “Perimeter_mm”, you can sum these two parts. But for
# the other traits (Compactness, RGB….), you can do average of these two parts.

# ---------------------------------------------------------------------------
# 1. Project overview
# This script evaluates the accuracy of DMDc-based predictions of phenotypes
# in held-out time points for the IPK DROMAMED phenomic dataset.
# --------------------------------------------------------------------------- 

# 1.1 Helper functions ----------------------------------------------------------------------
# Utility functions for weather-driven calculations and light conversions.
# These are used when aggregating environmental sensor data into daily summaries.
gdd <- function(Tmin, Tmax, base_temp = 10) {
  avg_temp <- (Tmin + Tmax) / 2
  pmax(avg_temp - base_temp, 0)
}

vpd <- function(temperature_c, rh_percent) {
  sat_vap_press <- 0.6108 * exp(17.27 * temperature_c / (temperature_c + 237.3))
  sat_vap_press * (1 - rh_percent / 100)
}

# PPFD is instantaneous photon flux density in µmol/m^2/s
# DLI is the daily total in mol/m^2/day

ppfd_to_dli <- function(ppfd, interval_seconds = 60) {
  # ppfd: numeric vector of µmol/m^2/s values sampled at regular intervals
  # interval_seconds: sampling interval in seconds
  total_umol <- sum(ppfd * interval_seconds, na.rm = TRUE)
  total_umol / 1e6
}

dli_from_mean_ppfd <- function(mean_ppfd) {
  # mean_ppfd: average µmol/m^2/s over the day
  mean_ppfd * 86400 / 1e6
}

dli_from_irregular_times <- function(ppfd, datetime) {
  # ppfd: numeric vector of µmol/m^2/s
  # datetime: POSIXct vector of timestamps
  dt <- as.numeric(difftime(datetime[-1], datetime[-length(datetime)], units = "secs"))
  total_umol <- sum(ppfd[-length(ppfd)] * dt, na.rm = TRUE)
  total_umol / 1e6
}

ppfd_from_dli <- function(dli, period_seconds = 86400) {
  dli * 1e6 / period_seconds
}

# Impute missing phenotype values within one or more genotypes by PlantID and Position.
# The helper expands each PlantID/Position group to include requested DAS,
# then interpolates trait values using a natural spline.
impute_plant_phenotypes <- function(df, genotypes, das_to_impute, trait_cols, id_cols = c("PlantID", "Position")) {
  df_geno <- df %>% filter(Lines %in% genotypes)
  if (nrow(df_geno) == 0L) return(df)

  df_expanded <- df_geno %>%
    mutate(across(all_of(id_cols), as.character)) %>%
    group_by(across(all_of(c("Lines", id_cols)))) %>%
    tidyr::complete(DAS = sort(unique(c(DAS, das_to_impute)))) %>%
    fill(all_of(c("Lines", id_cols)), .direction = "downup") %>%
    ungroup()

  imputed <- df_expanded %>%
    group_by(across(all_of(id_cols))) %>%
    arrange(DAS, .by_group = TRUE) %>%
    group_modify(~ {
      x <- .x$DAS
      for (trait in trait_cols) {
        y <- .x[[trait]]
        missing_idx <- which(is.na(y) & x %in% das_to_impute)
        observed_idx <- which(!is.na(y))
        if (length(observed_idx) >= 2 && length(missing_idx) > 0) {
          spl <- splinefun(x[observed_idx], y[observed_idx], method = "natural")
          y[missing_idx] <- spl(x[missing_idx])
          .x[[trait]] <- y
        }
      }
      .x
    }) %>%
    ungroup()

  bind_rows(df %>% filter(!Lines %in% genotypes), imputed)
}


# Normalize each control input row to [0,1] independently.
# This preserves the relative shape of each environmental time series while
# putting all control variables onto the same scale for DMDc and VIF analysis.
# Use this before model fitting so the DMDc estimate of B is not distorted by
# variable-specific amplitude differences.
normalize_rows_minmax <- function(mat) {
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  out <- matrix(NA_real_, nrow = nrow(mat), ncol = ncol(mat))
  for (i in seq_len(nrow(mat))) {
    row <- mat[i, ]
    mn <- min(row, na.rm = TRUE)
    mx <- max(row, na.rm = TRUE)
    rng <- mx - mn
    if (is.finite(rng) && rng > 0) {
      out[i, ] <- (row - mn) / rng
    } else {
      out[i, ] <- 0
    }
  }
  rownames(out) <- rownames(mat)
  colnames(out) <- colnames(mat)
  out
}

# 1.1.2 Variance Inflation Factor helpers ---------------------------------------------
# These functions identify multicollinearity among environmental control factors.
# In DMDc, the control matrix is appended to the state matrix when estimating B.
# If two or more control variables are highly collinear, the regression problem
# becomes ill-conditioned and B estimates become unstable or non-identifiable.
#
# calc_control_vif() computes the standard variance inflation factor for each
# row of the control matrix, treating rows as variables and columns as time
# observations. Large VIF values indicate that a control input can be predicted
# from the other inputs, and therefore contributes little independent information.
#
# iterative_control_vif() is a conservative selection helper. It removes the
# highest-VIF input iteratively until all remaining variables have VIF below a
# chosen threshold. This is useful for building a more stable control input set
# before fitting DMDc, especially when the raw environmental matrix contains
# highly correlated summaries like multiple temperature, humidity, or soil metrics.
#
# Use these helpers to preprocess Y_control_input and reduce redundancy in the
# control space before running the core DMD/DMDc comparison pipeline.
#
# Example:
#   vif_df <- calc_control_vif(Y_control_input)
#   keepers <- iterative_control_vif(Y_control_input, threshold = 5)$kept
#   Y_control_input <- Y_control_input[keepers, ]
#
# Interpretation of the VIF values:
#   VIF = 1      -> no multicollinearity for that input
#   VIF 1-5      -> low to moderate collinearity
#   VIF 5-10     -> moderately high collinearity, proceed with caution
#   VIF > 10     -> strong collinearity, variable is likely redundant
#   VIF = Inf    -> near perfect linear dependence with other controls
#
# For DMDc, high VIFs mean the corresponding control input is not independent
# of the remaining inputs, which makes the estimated B coefficients unstable.
# Removing or combining high-VIF variables helps produce a cleaner, better-
# conditioned control matrix.
#
# Calculate VIF for each control input row in a matrix with rows = variables.
# If return_summary = TRUE, also return a per-factor summary list of the regression
# used to compute each variable's R^2 and VIF.
calc_control_vif <- function(Y_mat, tol = 1e-8, use = "complete.obs", return_summary = FALSE) {
  if (!is.matrix(Y_mat)) Y_mat <- as.matrix(Y_mat)
  if (nrow(Y_mat) < 2L) {
    stop("Need at least two control variables to compute VIF.")
  }
  if (ncol(Y_mat) < 3L) {
    stop("Need at least three observations/time points to fit regressions.")
  }

  var_names <- rownames(Y_mat)
  if (is.null(var_names)) {
    var_names <- paste0("U", seq_len(nrow(Y_mat)))
  }

  X <- t(Y_mat)

  summaries <- vector("list", length = ncol(X))
  names(summaries) <- var_names
  vifs <- numeric(ncol(X))

  for (j in seq_len(ncol(X))) {
    y <- X[, j]
    Xj <- X[, -j, drop = FALSE]
    fit <- lm(y ~ Xj, na.action = na.exclude)
    fit_sm <- summary(fit)
    summaries[[j]] <- list(
      coefficients = fit_sm$coefficients,
      r.squared = fit_sm$r.squared,
      adj.r.squared = fit_sm$adj.r.squared,
      sigma = fit_sm$sigma
    )
    r2 <- fit_sm$r.squared
    if (is.na(r2)) {
      vifs[j] <- NA_real_
    } else if (r2 >= 1 - tol) {
      vifs[j] <- Inf
    } else {
      vifs[j] <- 1 / (1 - r2)
    }
  }

  vif_df <- data.frame(
    Variable = var_names,
    VIF = vifs,
    stringsAsFactors = FALSE
  )[order(vifs, decreasing = TRUE), ]

  if (isTRUE(return_summary)) {
    list(vif = vif_df, summaries = summaries)
  } else {
    vif_df
  }
}

# Iteratively remove the highest-VIF variable until all remaining VIFs are below the threshold.
# protected_vars can be used to lock specific factors in place and avoid removing them,
# even if their VIF exceeds the threshold.
iterative_control_vif <- function(Y_mat, threshold = 5, tol = 1e-8, use = "complete.obs", protected_vars = character(0), return_summary = TRUE) {
  if (!is.matrix(Y_mat)) Y_mat <- as.matrix(Y_mat)
  protected_vars <- intersect(protected_vars, rownames(Y_mat))

  if (isTRUE(return_summary)) {
    calc_out <- calc_control_vif(Y_mat, tol = tol, use = use, return_summary = TRUE)
    vif_df <- calc_out$vif
    summaries <- calc_out$summaries
  } else {
    vif_df <- calc_control_vif(Y_mat, tol = tol, use = use, return_summary = FALSE)
    summaries <- NULL
  }

  removed <- character(0)
  current_mat <- Y_mat

  while (any(vif_df$VIF > threshold, na.rm = TRUE) && nrow(current_mat) > length(protected_vars) + 1L) {
    candidates <- setdiff(vif_df$Variable, protected_vars)
    if (length(candidates) == 0L) break

    worst <- candidates[which.max(vif_df$VIF[match(candidates, vif_df$Variable)])]
    if (is.na(worst) || vif_df$VIF[match(worst, vif_df$Variable)] <= threshold) break

    removed <- c(removed, worst)
    current_mat <- current_mat[rownames(current_mat) != worst, , drop = FALSE]

    if (isTRUE(return_summary)) {
      calc_out <- calc_control_vif(current_mat, tol = tol, use = use, return_summary = TRUE)
      vif_df <- calc_out$vif
      summaries <- calc_out$summaries
    } else {
      vif_df <- calc_control_vif(current_mat, tol = tol, use = use, return_summary = FALSE)
    }
  }

  list(
    kept = rownames(current_mat),
    removed = removed,
    vif = vif_df,
    summaries = summaries,
    protected = protected_vars
  )
}

# --------------------------------------------------------------------------- 


# 1.2 Load libraries and set paths --------------------------------------------------------
library("tidyverse")
source("dynamicGP/R/tools/genotype_names.R")
devtools::load_all("dynamicGP")
base_dir <- "Dynamic_Mode_Decomposition_Project/DMDc/DROMAMED"
fig_dir <- file.path(base_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Experimental timeline ------------------------------------------------------------------
start_date <- as.Date("8/2/2023", format = "%m/%d/%Y")
start_DAS <- 9

end_date <- as.Date("10/25/2023", format = "%m/%d/%Y")
end_DAS <- 93

date_df <- data.frame(
  Date = seq.Date(start_date, end_date, by = "days"),
  DAS = seq(start_DAS, end_DAS, by = 1)
)


# 3. Air and light sensor data -----------------------------------------------------------
thl_raw <- readxl::read_excel(file.path(base_dir, "raw", "T_L_H_PS_con.xlsx"))

th_raw <- thl_raw %>%
  dplyr::select(Datum, Uhrzeit, `°C`, `%RH`) %>%
  rename(Temperature = `°C`, Humidity = `%RH`)

l_raw <- thl_raw %>%
  dplyr::select(Date, `Light intensity (µmol/sm2)`) %>%
  rename(Light_Intensity = `Light intensity (µmol/sm2)`) %>%
  filter(!is.na(Light_Intensity))

th_standardized <- th_raw %>%
  mutate(
    DateTime = as.POSIXct(paste(Datum, hms::as_hms(Uhrzeit)),
                              format = "%d.%m.%Y %H:%M:%S",
                              tz = "UTC"),   
    Date = as.Date(Datum, format = "%d.%m.%Y"), 
    Time = hms::as_hms(Uhrzeit),
    DAS = as.integer(Date - start_date) + start_DAS
  ) %>%
  select(DateTime, Date, Time, DAS, Temperature, Humidity)

l_standardized <- l_raw %>%
  mutate(
    DateTime = as.POSIXct(paste(Date, "12:00:00"),
                              format = "%d.%m.%Y %H:%M:%S",
                              tz = "UTC"), # Use noon as the timestamp for daily light summaries
    Time = hms::as_hms(DateTime),
    Date = as.Date(Date, format = "%d.%m.%Y"),
    DAS = as.integer(Date - start_date) + start_DAS,
# previous file had corrupted values to date format greater than 40000, which is the number of days since 1900-01-01 in Excel's date system. These are likely errors and should be set to NA.
#    Light_Intensity = if_else(
#      Light_Intensity > 40000,
#      NA_real_,
#      Light_Intensity
#    ),
   Light_Intensity = if_else(
     Light_Intensity < 0,
     0,
     Light_Intensity
   )    
  )%>%
  select(DateTime, Date, Time, DAS, Light_Intensity)

l_timestep <- median(diff(l_standardized$DateTime))
th_timestep <- median(diff(th_standardized$DateTime))

thl_merged <- full_join(
  th_standardized,
  l_standardized,
  by = c("DateTime", "Date", "Time", "DAS")
) %>%
  arrange(DateTime, Date, Time, DAS)

thl_long <- thl_merged %>%
  pivot_longer(
    cols = c(Temperature, Humidity, Light_Intensity),
    names_to = "Variable",
    values_to = "Value"
  )

p_thl <- ggplot(thl_long %>% filter(!is.na(Value)),
                aes(x = DateTime, y = Value, color = Variable, group = Variable)) +
  geom_line() +
  facet_wrap(~ Variable, scales = "free_y", ncol = 1, strip.position = "left") +
  scale_x_datetime(date_labels = "%Y-%m-%d", date_breaks = "7 days") +
  labs(
    title = "Temperature, Humidity and Light over Time",
    x = "Date",
    y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.placement = "outside",
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )

# Save the combined temperature/humidity/light time series plot
print(p_thl)
ggsave(filename = file.path(fig_dir, "thl_time_series.svg"), 
       plot = p_thl, 
       width = 12, 
       height = 6, 
       device = "svg")


thl_agg <- thl_merged %>%
  mutate(
    VPD = vpd(Temperature, Humidity),
  ) %>%
  group_by(Date, DAS) %>%
  summarize(
    Temperature.mean   = mean(Temperature,   na.rm = TRUE),
    Temperature.sd     = sd(Temperature,     na.rm = TRUE),
    Temperature.max    = max(Temperature,    na.rm = TRUE),
    Temperature.min    = min(Temperature,    na.rm = TRUE),
    Temperature.median = median(Temperature, na.rm = TRUE),

    Humidity.mean   = mean(Humidity,   na.rm = TRUE),
    Humidity.sd     = sd(Humidity,     na.rm = TRUE),
    Humidity.max    = max(Humidity,    na.rm = TRUE),
    Humidity.min    = min(Humidity,    na.rm = TRUE),
    Humidity.median = median(Humidity, na.rm = TRUE),

    Light_Intensity.mean   = mean(Light_Intensity,   na.rm = TRUE),
    Light_Intensity.sd     = sd(Light_Intensity,     na.rm = TRUE),
    Light_Intensity.max    = max(Light_Intensity,    na.rm = TRUE),
    Light_Intensity.min    = min(Light_Intensity,    na.rm = TRUE),
    Light_Intensity.median = median(Light_Intensity, na.rm = TRUE),

    VPD.mean   = mean(VPD,   na.rm = TRUE),
    VPD.sd     = sd(VPD,     na.rm = TRUE),
    VPD.max    = max(VPD,    na.rm = TRUE),
    VPD.min    = min(VPD,    na.rm = TRUE),
    VPD.median = median(VPD, na.rm = TRUE),

    DLI = dli_from_irregular_times(Light_Intensity[!is.na(Light_Intensity)], datetime = DateTime[!is.na(Light_Intensity)]),

    GDD_delta = gdd(Temperature.min, Temperature.max, base_temp = 10),
    .groups = "drop"
  ) %>%
  mutate(
    GDD_cumulative = cumsum(GDD_delta),
  ) %>%
  arrange(Date, DAS)


# soil parameters
soil_temp_raw <- read.csv(file.path(base_dir, "raw", "All_T_containers.csv"))
soil_temp_standardized <- soil_temp_raw %>%
  mutate(
    Date = as.Date(Date, format = "%d/%m/%Y"),
    soil_temp_top.mean    = Mtop,
    soil_temp_top.sd      = Sdtop, 
    soil_temp_bottom.mean = Mbottom,
    soil_temp_bottom.sd   = Sdbottom, 
  ) %>%
  select(Date, DAS, soil_temp_top.mean:soil_temp_bottom.sd) %>%
  collect()

soil_moisture_raw <- read.csv(file.path(base_dir, "raw", "All_VWC_containers.csv"))
soil_moisture_standardized <- soil_moisture_raw %>%
  mutate(
    Date = as.Date(Date, format = "%d/%m/%Y"), 
    soil_moisture_top.mean    = Mtop,
    soil_moisture_top.sd      = Sdtop, 
    soil_moisture_bottom.mean = Mbottom,
    soil_moisture_bottom.sd   = Sdbottom,
  ) %>%
  select(Date, DAS, soil_moisture_top.mean:soil_moisture_bottom.sd) %>%
  collect()


# 5. Collect and merge environmental covariates -------------------------------------------
environmental_factors <- thl_agg %>%
  #select(Date, DAS, Temperature.mean, Humidity.mean, Light_Intensity.mean, VPD.mean, DLI, GDD_cumulative) %>%
  left_join(soil_temp_standardized, by = c("Date", "DAS")) %>%
  left_join(soil_moisture_standardized, by = c("Date", "DAS"))

# Plot the completed environmental factors table
env_factors_long <- environmental_factors %>%
  pivot_longer(
  cols = -c(DAS, Date),
    names_to = "Variable",
    values_to = "Value"
  )

p_env_factors <- ggplot(env_factors_long, aes(x = Date, y = Value)) +
  geom_line(color = "steelblue", na.rm = TRUE) +
  facet_wrap(~ Variable, scales = "free_y", ncol = 4, strip.position = "left") +
  labs(
    title = "Completed Environmental Factors over Time",
    x = "Date",
    y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.placement = "outside",
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )

# Save the completed environmental factors plot
print(p_env_factors)
ggsave(filename = file.path(fig_dir, "environmental_factors_over_time.svg"), plot = p_env_factors, width = 12, height = 8, device = "svg")


# Extract only numeric environmental control variables for the DMDc input matrix.
# The DAS and Date columns are metadata and are not part of the control signal.
env_mat <- environmental_factors[, !(names(environmental_factors) %in% c("DAS", "Date"))]

# Convert the environmental data frame into a numeric matrix so that
# it can be transposed and handled in DMDc/ICA routines.
env_mat <- data.matrix(env_mat)

# Build the raw control matrix with rows = variables and columns = DAS.
# This matrix is saved here and normalized later using the train/test split.
Y_control_input <- t(env_mat)
colnames(Y_control_input) <- as.numeric(environmental_factors$DAS)
saveRDS(Y_control_input, file.path(base_dir, "Environment", "environmental_control_input_matrix.rds"))

# 7. PCA and ICA of environmental control inputs ---------------------------------------
# Run on the raw (un-normalized) Y_control_input [features x DAS].
# fastICA expects observations as rows, so we transpose to [DAS x features].
if (!requireNamespace("fastICA", quietly = TRUE)) install.packages("fastICA")

# Choose n_ica_comp from PCA, then run ICA on the reduced dimensionality set.
# This improves numerical stability by avoiding ICA on a highly collinear control matrix.
pca_env <- prcomp(t(Y_control_input), center = TRUE, scale. = FALSE)
cumvar <- cumsum(pca_env$sdev^2) / sum(pca_env$sdev^2)
n_ica_comp <- max(2L, which(cumvar >= 0.95)[1L])
message("Using ", n_ica_comp, " ICA components (explain ",
        round(cumvar[n_ica_comp] * 100, 1), "% of variance)")

# Create PCA score data for the first n_ica_comp principal components.
# These are plotted to inspect the dominant modes of variability in the inputs.
pca_scores_df <- as.data.frame(pca_env$x[, seq_len(n_ica_comp), drop = FALSE])
colnames(pca_scores_df) <- paste0("PC", seq_len(n_ica_comp))
pca_scores_df$DAS <- as.numeric(colnames(Y_control_input))

pca_scores_long <- pivot_longer(pca_scores_df, cols = -DAS,
                                 names_to = "Component", values_to = "Score")
pca_scores_long$Component <- factor(pca_scores_long$Component,
                                     levels = paste0("PC", seq_len(n_ica_comp)))

# variance explained label per PC
var_explained_pct <- round(100 * pca_env$sdev^2 / sum(pca_env$sdev^2), 1)[seq_len(n_ica_comp)]
pc_labels <- setNames(
  paste0("PC", seq_len(n_ica_comp), " (", var_explained_pct, "%)"),
  paste0("PC", seq_len(n_ica_comp))
)

p_pca_scores <- ggplot(pca_scores_long, aes(x = DAS, y = Score)) +
  geom_line(color = "darkorange") +
  facet_wrap(~ Component, scales = "free_y", nrow = n_ica_comp,
             labeller = labeller(Component = pc_labels)) +
  labs(title = "PCA Scores of Environmental Control Inputs",
       x = "DAS", y = "Score") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(face = "bold"))

ggsave(filename = file.path(fig_dir, "pca_scores.svg"),
       plot = p_pca_scores, width = 10, height = 20, device = "svg")

# PC loadings heatmap — which original variables drive each PC.
# This helps interpret whether temperature, light, humidity, or soil metrics dominate each principal direction.
pca_load_df <- as.data.frame(pca_env$rotation[, seq_len(n_ica_comp), drop = FALSE])
colnames(pca_load_df) <- paste0("PC", seq_len(n_ica_comp))
pca_load_df$Variable <- rownames(pca_load_df)

pca_load_long <- pivot_longer(pca_load_df, cols = -Variable,
                               names_to = "Component", values_to = "Loading")

p_pca_load <- ggplot(pca_load_long, aes(x = Variable, y = Component, fill = Loading)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(title = "PCA Loadings — Environmental Variables", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(filename = file.path(fig_dir, "pca_loadings.svg"),
       plot = p_pca_load, width = 14, height = 8, device = "svg")

# Run ICA on the same raw control inputs, using the reduced component count selected above.
# The ICA output can highlight independent latent environmental modes beyond PCA.
ica_result <- fastICA::fastICA(t(Y_control_input), n.comp = n_ica_comp)

# S [DAS x n.comp]: time course of each independent component
ica_comp_df <- as.data.frame(ica_result$S)
colnames(ica_comp_df) <- paste0("IC", seq_len(n_ica_comp))
ica_comp_df$DAS <- as.numeric(colnames(Y_control_input))

ica_comp_long <- pivot_longer(ica_comp_df, cols = -DAS,
                               names_to = "Component", values_to = "Value")

p_ica_comp <- ggplot(ica_comp_long, aes(x = DAS, y = Value)) +
  geom_line(color = "steelblue") +
  facet_wrap(~ Component, scales = "free_y", nrow = n_ica_comp) +
  labs(title = "ICA Components of Environmental Control Inputs",
       x = "DAS", y = "Score") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(face = "bold"))

ggsave(filename = file.path(fig_dir, "ica_components.svg"),
       plot = p_ica_comp, width = 10, height = 20, device = "svg")

# A [n.comp x features]: mixing matrix — how much each original variable contributes
ica_mix_df <- as.data.frame(t(ica_result$A))  # [features x n.comp]
colnames(ica_mix_df) <- paste0("IC", seq_len(n_ica_comp))
ica_mix_df$Variable <- rownames(Y_control_input)

ica_mix_long <- pivot_longer(ica_mix_df, cols = -Variable,
                              names_to = "Component", values_to = "Loading")

p_ica_mix <- ggplot(ica_mix_long, aes(x = Variable, y = Component, fill = Loading)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(title = "ICA Mixing Matrix — Environmental Variables",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(filename = file.path(fig_dir, "ica_mixing_matrix.svg"),
       plot = p_ica_mix, width = 14, height = 8, device = "svg")


# 8. Load phenotypic and photosynthetic observations --------------------------------------
# Load and standardize raw phenotypic observations for analysis.
# The first dataset is produced before any imputation, and the heatmap is
# based on these raw standardized values.
phenotypes_raw <- read.csv(file.path(base_dir, "raw", "Phenotypic_traits.csv"))

phenotypes_standardized_raw <- phenotypes_raw %>%
  filter(!Lines %in% c("Lo82", "EP2020-32")) %>%
  mutate(
    Date = as.Date(Measuring.Date, format = "%d/%m/%Y"),
    Genotype = Lines
  ) %>%
  group_by(Genotype, Date, DAS, PlantID) %>%
  summarize(
    Area_mm      = sum(AREA_MM, na.rm = TRUE),
    Perimeter_mm = sum(PERIMETER_MM, na.rm = TRUE),
    Compactness  = mean(COMPACTNESS, na.rm = TRUE),
    SOL          = mean(SOL, na.rm = TRUE),
    RGB1         = mean(RGB1, na.rm = TRUE),
    RGB2         = mean(RGB2, na.rm = TRUE),
    RGB3         = mean(RGB3, na.rm = TRUE),
    RGB4         = mean(RGB4, na.rm = TRUE),
    RGB5         = mean(RGB5, na.rm = TRUE),
    RGB6         = mean(RGB6, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(Genotype, Date, DAS) %>%
  summarize(
    Area_mm      = mean(Area_mm, na.rm = TRUE),
    Perimeter_mm = mean(Perimeter_mm, na.rm = TRUE),
    Compactness  = mean(Compactness, na.rm = TRUE),
    SOL          = mean(SOL, na.rm = TRUE),
    RGB1         = mean(RGB1, na.rm = TRUE),
    RGB2         = mean(RGB2, na.rm = TRUE),
    RGB3         = mean(RGB3, na.rm = TRUE),
    RGB4         = mean(RGB4, na.rm = TRUE),
    RGB5         = mean(RGB5, na.rm = TRUE),
    RGB6         = mean(RGB6, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  select(Genotype, Date, DAS, Area_mm:RGB6) %>%
  left_join(date_df, by = c("Date", "DAS")) %>%
  arrange(Date, DAS) %>%
  collect()

# photosynthetic parameters
PSII_raw <- read.csv(file.path(base_dir, "raw", "PSII_combined.csv"))
FvFm_raw <- read.csv(file.path(base_dir, "raw", "FvFm_combined.csv"))

PSII_standardized <- PSII_raw %>%
  filter(!Lines %in% c("Lo82", "EP2020-32")) %>%
  mutate(
    Date = as.Date(DAS - start_DAS, origin = start_date),
    Genotype = Lines,
  ) %>%
  group_by(Genotype, Date, DAS) %>%
  summarize(PSII = mean(PSII, na.rm = TRUE), 
  .groups = "drop") %>%
  collect()

FvFm_standardized <- FvFm_raw %>%
  filter(!Lines %in% c("Lo82", "EP2020-32")) %>%
  mutate(
    Date = as.Date(DAS - start_DAS, origin = start_date),
    Genotype = Lines,
  ) %>%
  group_by(Genotype, Date, DAS) %>%
  summarize(FvFm = mean(FvFm, na.rm = TRUE), 
  .groups = "drop") %>%
  collect()

complete_genotypes <- sort(unique(phenotypes_standardized_raw$Genotype))
complete_n <- length(complete_genotypes)

phenotype_traits_long <- phenotypes_standardized_raw %>%
  pivot_longer(
    cols = c(Area_mm, Perimeter_mm, Compactness, SOL,
             RGB1, RGB2, RGB3, RGB4, RGB5, RGB6),
    names_to = "Variable",
    values_to = "Value"
  )

# Combine phenotypic and photosynthetic traits into a single long table for
# completeness analysis across DAS.
photosynthesis_traits_long <- bind_rows(
  PSII_standardized %>% mutate(Variable = "PSII") %>% rename(Value = PSII),
  FvFm_standardized %>% mutate(Variable = "FvFm") %>% rename(Value = FvFm)
)

trait_completeness <- bind_rows(phenotype_traits_long, photosynthesis_traits_long) %>%
  filter(!is.na(Value)) %>%
  group_by(Variable, DAS) %>%
  summarize(
    n_genotypes = n_distinct(Genotype),
    complete = n_genotypes == complete_n,
    .groups = "drop"
  )

p_trait_completeness <- ggplot(trait_completeness,
                               aes(x = DAS, y = Variable, fill = complete)) +
  geom_tile(colour = "white") +
  scale_fill_manual(values = c("TRUE" = "#1b9e77", "FALSE" = "#d95f02"),
                    labels = c("Incomplete", "Complete"),
                    name = "Complete data") +
  scale_x_continuous(expand = expansion(add = 0.5), breaks = start_DAS:end_DAS, limits = c(start_DAS, end_DAS)) +
  labs(
    title = "Trait completeness by DAS",
    x = "DAS",
    y = "Trait"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    #axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    panel.grid = element_blank()
  )

# Save the trait completeness heatmap as SVG
print(p_trait_completeness)
ggsave(filename = file.path(fig_dir, "trait_completeness_heatmap.svg"), 
       plot = p_trait_completeness, 
       width = 16, 
       height = 9, 
       device = "svg")

# 8.1 Prepare phenotype imputation data ----------------------------------------------------
# Now produce a second phenotypes_standardized dataset with imputed values.
# Ensure positions A1/A2 exist for requested DAS groups before interpolation.
phenotypes_raw <- phenotypes_raw %>%
  mutate(PlantID = as.character(PlantID))

position_expansion <- phenotypes_raw %>%
  mutate(
    Position = as.character(Position),
    PlantID  = as.character(PlantID)
  ) %>%
  filter(DAS %in% c(20, 53, 62) | (Lines == "H110" & DAS %in% c(48, 54, 56))) %>%
  select(-Position) %>%
  distinct() %>%
  crossing(Position = c("A1", "A2"))

phenotypes_raw_impute <- bind_rows(phenotypes_raw, position_expansion) %>%
  distinct() %>%
  filter(
    Position != "",
    !Lines %in% c("Lo82", "EP2020-32")
  )

# 8.2 Impute missing phenotype values for requested genotypes and DAS points.
# This creates a complete phenotype dataset for the selected interpolation targets.
phenotypes_raw_impute <- impute_plant_phenotypes(
  phenotypes_raw_impute,
  genotypes = "H110",
  das_to_impute = c(48, 54, 56),
  trait_cols = c("AREA_MM", "PERIMETER_MM", "COMPACTNESS", "SOL", "RGB1", "RGB2", "RGB3", "RGB4", "RGB5", "RGB6")
)

phenotypes_raw_impute <- impute_plant_phenotypes(
  phenotypes_raw_impute,
  genotypes = unique(phenotypes_raw_impute$Lines),
  das_to_impute = c(20, 53, 62), # 63, 38, 28, 19 are additional DAS points with missing data for some genotypes that we want to impute for completeness when doing replicates as sample
  trait_cols = c("AREA_MM", "PERIMETER_MM", "COMPACTNESS", "SOL", "RGB1", "RGB2", "RGB3", "RGB4", "RGB5", "RGB6")
)

# 8.3 Clean and aggregate imputed phenotype data into the standardized trait table.
phenotypes_standardized <- phenotypes_raw_impute %>%
  #filter() %>%
  mutate(
    Date = as.Date(DAS - start_DAS, origin = start_date),#as.Date(Measuring.Date, format = "%d/%m/%Y"),
    Genotype = Lines,
    AREA_MM      = if_else(AREA_MM == 0, NA_real_, AREA_MM),
    PERIMETER_MM = if_else(PERIMETER_MM == 0, NA_real_, PERIMETER_MM)
  ) %>%
  group_by(Genotype, Date, DAS, PlantID) %>%
  summarize(
    Area_mm      = sum(AREA_MM, na.rm = TRUE),
    Perimeter_mm = sum(PERIMETER_MM, na.rm = TRUE),
    Compactness  = mean(COMPACTNESS, na.rm = TRUE),
    SOL          = mean(SOL, na.rm = TRUE),
    RGB1         = mean(RGB1, na.rm = TRUE),
    RGB2         = mean(RGB2, na.rm = TRUE),
    RGB3         = mean(RGB3, na.rm = TRUE),
    RGB4         = mean(RGB4, na.rm = TRUE),
    RGB5         = mean(RGB5, na.rm = TRUE),
    RGB6         = mean(RGB6, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(Genotype, Date, DAS) %>%
  summarize(
    Area_mm      = mean(Area_mm, na.rm = TRUE),
    Perimeter_mm = mean(Perimeter_mm, na.rm = TRUE),
    Compactness  = mean(Compactness, na.rm = TRUE),
    SOL          = mean(SOL, na.rm = TRUE),
    RGB1         = mean(RGB1, na.rm = TRUE),
    RGB2         = mean(RGB2, na.rm = TRUE),
    RGB3         = mean(RGB3, na.rm = TRUE),
    RGB4         = mean(RGB4, na.rm = TRUE),
    RGB5         = mean(RGB5, na.rm = TRUE),
    RGB6         = mean(RGB6, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  select(Genotype, Date, DAS, Area_mm:RGB6) %>%
  left_join(date_df, by = c("Date", "DAS")) %>%
  arrange(Date, DAS) %>%
  collect()

# for replicates as samples comparison
phenotypes_standardized <- phenotypes_raw_impute %>%
  mutate(
    Date = as.Date(DAS - start_DAS, origin = start_date),#as.Date(Measuring.Date, format = "%d/%m/%Y"),
    AREA_MM      = if_else(AREA_MM == 0, NA_real_, AREA_MM),
    PERIMETER_MM = if_else(PERIMETER_MM == 0, NA_real_, PERIMETER_MM)
  ) %>%
  group_by(Lines, Date, DAS, PlantID, Position) %>%
  summarize(
    Area_mm      = mean(AREA_MM, na.rm = TRUE),
    Perimeter_mm = mean(PERIMETER_MM, na.rm = TRUE),
    Compactness  = mean(COMPACTNESS, na.rm = TRUE),
    SOL          = mean(SOL, na.rm = TRUE),
    RGB1         = mean(RGB1, na.rm = TRUE),
    RGB2         = mean(RGB2, na.rm = TRUE),
    RGB3         = mean(RGB3, na.rm = TRUE),
    RGB4         = mean(RGB4, na.rm = TRUE),
    RGB5         = mean(RGB5, na.rm = TRUE),
    RGB6         = mean(RGB6, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(SampleID = paste(Lines, PlantID, Position, sep = "_")) %>%
  select(SampleID, Date, DAS, Area_mm:RGB6) %>%
  left_join(date_df, by = c("Date", "DAS")) %>%
  arrange(Date, DAS) %>%
  collect()


# 8.4 Reshape standardized phenotype data into a 3D analysis array.
# The output array has dimensions trait x DAS x genotype.
trait_names <- c("Area_mm", "Perimeter_mm", "Compactness", "SOL",
                 "RGB1", "RGB2", "RGB3", "RGB4", "RGB5", "RGB6")

phenotypes_long <- phenotypes_standardized %>%
  drop_na() %>%
  pivot_longer(
    cols = all_of(trait_names),
    names_to = "Trait",
    values_to = "Value"
  )

phenotypes_array <- reshape2::acast(
  phenotypes_long,
  Trait ~ DAS ~ Genotype,
  value.var = "Value"
)

dimnames(phenotypes_array)[[3]] <- sanitize_genotype_names(dimnames(phenotypes_array)[[3]])

# saveRDS(phenotypes_array, file.path(base_dir, "Phenotypes", "phenotype_array_imputed_gaps_replicates_as_samples.rds"))


# 8.5 Plot phenotype trajectories and compute trajectory properties.
plot_trajectories(phenotypes_array, plots_dir = file.path(fig_dir, "phenotype_trajectories_imputed_gaps"), save_plots = TRUE,width = 12, height = 8)
trajectory_props <- trajectory_properties(phenotypes_array, plots_dir = file.path(fig_dir, "trajectory_properties_imputed_gaps"))

# 11. Train/test split and DMD/DMDc model comparison ------------------------------------
# Train on the first 41 time points, test on the last 41 time points.
# Phenotypes are scaled with min-max normalisation for X and min-max normalisation for controls.

phenotypes_array <- readRDS(file.path(base_dir, "Phenotypes", "phenotype_array_imputed_gaps.rds"))
Y_control_input <- readRDS(file.path(base_dir, "Environment", "environmental_control_input_matrix.rds"))
tag <- "all_factors_replicates"

# bio_relevant_factors <- c("GDD_delta", "DLI", "VPD.mean", "soil_moisture_top.mean")
# Y_control_input <- Y_control_input[rownames(Y_control_input) %in% bio_relevant_factors, , drop = FALSE]
# tag <- "bio_relevant_factors"

# Normalize control inputs before the split so the same scaling applies to the
# full predictor matrix used in the current analysis.
Y_control_input <- normalize_rows_minmax(Y_control_input)

## # VIF calculation for the control variables to check for multicollinearity before DMDc modeling.
## Y_control_input <- readRDS(file.path(base_dir, "Environment", "environmental_control_input_matrix.rds"))
## factors <- rownames(Y_control_input)
## factors_rm <- c("Temperature.sd",     "Humidity.sd",     "Light_Intensity.sd",     "VPD.sd", "soil_temp_top.sd", "soil_temp_bottom.sd", "soil_moisture_top.sd", "soil_moisture_bottom.sd",
##                 "Temperature.median", "Humidity.median", "Light_Intensity.median", "VPD.median",
##                 "GDD_cumulative")
## factors_ak <- c("GDD_delta", "DLI", "VPD.mean", "soil_moisture_top.mean")              
## Y_control_input <- Y_control_input[!rownames(Y_control_input) %in% factors_rm, , drop = FALSE]
## 
## Y_control_input <- normalize_rows_minmax(Y_control_input)
## 
## vif <- calc_control_vif(Y_control_input, return_summary = TRUE) #[!rownames(Y_control_input) %in% c("Temperature.max", "Temperature.min"), ]
## vif_df <- vif$vif
## # vif$summaries[["DLI"]]
## 
## keepers <- iterative_control_vif(Y_control_input, threshold = 5, protected_vars = factors_ak, return_summary = TRUE)
## factors_keep <- keepers$kept
## vif_df <- keepers$vif
## summaries <- keepers$summaries
## summaries[["VPD.mean"]]
## Y_control_input_reduced <- Y_control_input[factors_keep, ]
## Y_control_input_reduced <- Y_control_input_reduced[which(rowSums(Y_control_input_reduced) != 0), ]
## 
## Y_control_input_norm <- norm(Y_control_input, type = "F")
## Y_control_input_reduced_norm <- norm(Y_control_input_reduced, type = "F")
## 
## Y_control_input_reduced_norm / Y_control_input_norm
## 
## Y_control_input <- Y_control_input_reduced
## saveRDS(Y_control_input, file.path(base_dir, "Environment", "environmental_control_input_matrix_minmax_reduced_factors_vif5.rds"))
Y_control_input <- readRDS(file.path(base_dir, "Environment", "environmental_control_input_matrix_minmax_reduced_factors_vif5.rds"))
tag <- "reduced_factors_vif5"


# The model comparison is run on a fixed train/test split; the test period is the final
# part of the time series after the first n_train DAS.
total_time <- dim(phenotypes_array)[2]
DAS_labels <- dimnames(phenotypes_array)[[2]]

DAS_idx <- c(
  pre_stress_1  = 17,
  post_stress_1 = 38,
  pre_stress_2  = 59
)

for (tag in c("all_factors", "reduced_factors_vif5")) {

  if (tag == "all_factors") {
    Y_control_input <- readRDS(file.path(base_dir, "Environment", "environmental_control_input_matrix.rds"))
    Y_control_input <- normalize_rows_minmax(Y_control_input)
  } else if (tag == "reduced_factors_vif5") {
    Y_control_input <- readRDS(file.path(base_dir, "Environment", "environmental_control_input_matrix_minmax_reduced_factors_vif5.rds"))
  } else {
    stop("Unknown factor set: ", tag)
  }

  for (i in seq_along(DAS_idx)) {

    # Use the first n_train time points for model fitting and the remainder for testing.
    n_train <- which(DAS_labels == DAS_idx[i])
    n_test <- total_time - n_train # n_train #
#    if (total_time < n_train + n_test) {
#      stop(paste0("Not enough time points for a ", n_train, "/", n_test, " train/test split: found ", total_time))
#    }
    train_cols <- seq_len(n_train)
    test_cols <- seq.int(total_time - n_test, total_time) # train_cols #
    X_train <- phenotypes_array[, train_cols, , drop = FALSE]
    X_test  <- phenotypes_array[, test_cols, ,  drop = FALSE]
    Y_train <- Y_control_input[,  train_cols,   drop = FALSE]
    Y_test  <- Y_control_input[,  test_cols,    drop = FALSE]

    # Define a set of model configurations to compare in the current train/test split.
    # Each spec controls whether the model uses environmental control inputs.
    model_specs <- list(
      list(name = "direct-dmdc",   method = "direct",        use_control = TRUE,  dir = file.path("direct-dmdc",   tag, paste0(names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test))),    
      list(name = "standard-dmdc", method = "standard-dmdc", use_control = TRUE,  dir = file.path("standard-dmdc", tag, paste0(names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test))),
      list(name = "schur-dmdc",    method = "schur-dmdc",    use_control = TRUE,  dir = file.path("schur-dmdc",    tag, paste0(names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test)))
    )

    if (tag == "all_factors") {
      model_specs <- c(
        model_specs,
        list(
          list(name = "direct-dmd",    method = "direct",    use_control = FALSE, dir = file.path("direct-dmd",         paste0(names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test))),
          list(name = "schur-dmd",     method = "schur-dmd", use_control = FALSE, dir = file.path("schur-dmd",          paste0(names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test)))
        )
      )
    }

    # Initialize the cumulative results data frame for this scenario.
    res_full_snap <- res_full_long <- data.frame()

    for (spec in model_specs) {
      base_method_dir <- file.path(fig_dir, spec$dir)
      dir.create(base_method_dir, recursive = TRUE, showWarnings = FALSE)

      # Fit the DMD or DMDc model on the training data.
      # The control matrix Y_train is included only for the methods that use control inputs.
      components <- dmdecomp(
        X_train,
        Y_arr = if (spec$use_control) Y_train else NULL,
        method = spec$method,
        norm_method = "minmax",
        norm_method_u = "none",
        plot_diagnostics = TRUE,
        plots_dir = file.path(base_method_dir, "components")
      )

      # Prepare the test input for reconstruction. If the model uses control inputs,
      # pass the normalized test-period controls; otherwise leave it NULL.
      Y_test_norm <- if (spec$use_control) Y_test else NULL
      X_test_norm <- dynamicGP:::.apply_norm_to_arr(X_test, components$norm_params)

      # Reconstruct the test trajectories using the fitted DMD/DMDc components.
      reconstruction <- reconstruct_dmd(
        A_arr = components$A_arr,
        B_arr = if (spec$use_control) components$B_arr else NULL,
        Y_arr = Y_test_norm,
        X_obs = X_test_norm,
        plot_reconstruction = TRUE,
        return_single_step = TRUE,
        plot_stacked_influence = spec$use_control,
        plot_forward_propagation = TRUE,
        n_steps = n_test,
        save_plots = TRUE,
        plots_dir = file.path(base_method_dir, "reconstruction")
      )

      # Extract multi-step and iterative one-step-ahead predictions from the reconstruction output.
      X_pred_multi <- reconstruction$X_pred_arr[,       -1, , drop = FALSE]
      X_pred_one   <- reconstruction$X_pred_1step_arr[, -1, , drop = FALSE]

      # Evaluate the multi-step and iterative reconstruction accuracy using compare_arrays.
      # Results include trait/genotype RV, Mantel correlations, and time-point prediction metrics.
      res_re <- compare_arrays(
        X_test_norm[, -1, , drop = FALSE],
        X_pred_multi, #[, -n_test + 1, , drop = FALSE],
        rv_by_trait = TRUE,
        rv_by_geno = TRUE,
        mantel_by_trait = TRUE,
        mantel_by_geno = TRUE,
        tp_by_geno = TRUE,
        save_plots = TRUE,
        plots_dir = file.path(base_method_dir, "comparison")
      )

      res_it <- compare_arrays(
        X_test_norm[, -1, , drop = FALSE],
        X_pred_one,
        rv_by_trait = TRUE,
        rv_by_geno = TRUE,
        mantel_by_trait = TRUE,
        mantel_by_geno = TRUE,
        tp_by_geno = TRUE,
        save_plots = TRUE,
        plots_dir = file.path(base_method_dir, "comparison_it")
      )

      # Save predicted trajectories for visual comparison of observed, recursive, and iterative reconstructions.
      plot_trajectories(
        list(obs = X_test_norm, re = X_pred_multi, it = X_pred_one),
        plots_dir = file.path(base_method_dir, "trajectories"),
        save_plots = TRUE,
        width = 12,
        height = 8
      )

      # Collect and label the evaluation results for this model specification.
      res_loop_snap <- bind_rows(
          res_re$snapshot %>% mutate(Configuration = "recursive"),
          res_it$snapshot %>% mutate(Configuration = "iterative")
        ) %>%
        mutate(
          Method = spec$name,
          tp.tr = n_train,
          tp.ts = n_test, 
          Training.Period = names(DAS_idx)[i],
          r = ifelse(Method %in% c("direct-dmd", "direct-dmdc"), NA_real_, median(components$r_vec)),
          p = ifelse(Method %in% c("direct-dmd", "direct-dmdc"), NA_real_, median(components$p_vec))
        )
      
      res_full_snap <- bind_rows(res_full_snap, res_loop_snap)

      res_loop_long <- bind_rows(
          res_re$longitudinal %>% mutate(Configuration = "recursive"),
          res_it$longitudinal %>% mutate(Configuration = "iterative")
        ) %>%
        mutate(
          Method = spec$name,
          tp.tr = n_train,
          tp.ts = n_test, 
          Training.Period = names(DAS_idx)[i],
          r = ifelse(Method %in% c("direct-dmd", "direct-dmdc"), NA_real_, median(components$r_vec)),
          p = ifelse(Method %in% c("direct-dmd", "direct-dmdc"), NA_real_, median(components$p_vec))
        )
      
      res_full_long <- bind_rows(res_full_long, res_loop_long)

    }

    # Persist the combined evaluation results for the current stress/recovery scenario.
    write.csv(res_full_snap, file.path(base_dir, "Results", paste0("model_comparison_results_DAS_", names(DAS_idx)[i], "_", tag,      "_reconstruction_accuracy.csv")), row.names = FALSE)
    write.csv(res_full_long, file.path(base_dir, "Results", paste0("model_comparison_results_DAS_", names(DAS_idx)[i], "_", tag, "_long_reconstruction_accuracy.csv")), row.names = FALSE)

  }
}

# 12. Results visualization ---------------------------------------------------------------
# Load all snapshot and longitudinal CSV files from the Results directory.
# Each file encodes the factor set (all_factors vs reduced_factors_vif5) in its name.
# A factor_set column is derived from the filename so that DMDc methods can be
# compared across factor sets, while DMD-only methods have no factor set.

results_dir <- file.path(base_dir, "Results")

snap_files <- list.files(results_dir, pattern = "\\.csv$", full.names = TRUE)
long_files <- list.files(results_dir, pattern = "_long\\.csv$", full.names = TRUE)
snap_files <- snap_files[!snap_files %in% long_files]

# Helper: extract factor_set tag from the filename
extract_factor_set <- function(path) {
  if (grepl("all_factors", path))            "all_factors"
  else if (grepl("reduced_factors_vif5", path)) "reduced_factors_vif5"
  else                                        "unknown"
}

# Read and label all snapshot results
snap_all <- lapply(snap_files, function(f) {
  read.csv(f) %>% mutate(factor_set = extract_factor_set(f))
}) %>% bind_rows()
snap_all$Method          <- factor(snap_all$Method,          levels = c("direct-dmd", "schur-dmd", "direct-dmdc", "standard-dmdc", "schur-dmdc"))
snap_all$Configuration   <- factor(snap_all$Configuration,   levels = c("recursive", "iterative"))
snap_all$Training.Period <- factor(snap_all$Training.Period, levels = names(DAS_idx))

# Read and label all longitudinal results
long_all <- lapply(long_files, function(f) {
  read.csv(f) %>% mutate(factor_set = extract_factor_set(f))
}) %>% bind_rows()
long_all$Method          <- factor(long_all$Method,          levels = c("direct-dmd", "schur-dmd", "direct-dmdc", "standard-dmdc", "schur-dmdc"))
long_all$Configuration   <- factor(long_all$Configuration,   levels = c("recursive", "iterative"))
long_all$Training.Period <- factor(long_all$Training.Period, levels = names(DAS_idx))

# For DMD methods (no control inputs), the factor_set is not meaningful.
# Collapse duplicate DMD rows across factor sets so they appear once in plots.
dmd_methods <- c("direct-dmd", "schur-dmd")
snap_all <- snap_all %>%
  filter(!(Method %in% dmd_methods & factor_set == "reduced_factors_vif5")) %>%
  mutate(factor_set = ifelse(Method %in% dmd_methods, "dmd_only", factor_set))

long_all <- long_all %>%
  filter(!(Method %in% dmd_methods & factor_set == "reduced_factors_vif5")) %>%
  mutate(factor_set = ifelse(Method %in% dmd_methods, "dmd_only", factor_set))

# Build a readable model label combining Method and factor_set for DMDc methods.
# as.character() is needed because Method is a factor; ifelse() drops factor
# attributes and returns integer codes without the coercion.
snap_all <- snap_all %>%
  mutate(Model = ifelse(factor_set == "dmd_only", as.character(Method),
                        paste0(as.character(Method), "\n(", factor_set, ")")))

long_all <- long_all %>%
  mutate(Model = ifelse(factor_set == "dmd_only", as.character(Method),
                        paste0(as.character(Method), "\n(", factor_set, ")")))

# Output directory for result plots
res_fig_dir <- file.path(fig_dir, "results_summary")
dir.create(res_fig_dir, recursive = TRUE, showWarnings = FALSE)

# Colour palette: one colour per unique model label
model_levels <- unique(c(snap_all$Model, long_all$Model))
model_colours <- setNames(
  scales::hue_pal()(length(model_levels)),
  model_levels
)

snap_all$Model <- factor(snap_all$Model, levels = model_levels[c(4:5, 1, 6, 2, 7, 3, 8)])
# 12.1 Snapshot figures -------------------------------------------------------------------
# PCC by trait — faceted by Training.Period; one file per Configuration

snap_all %>% group_by(Method, factor_set, Configuration) %>% summarize(PCC.mean = mean(pcc), MSE.mean = mean(mse)) %>% arrange(Configuration) %>% select(Configuration, Method, factor_set, PCC.mean, MSE.mean)
# 
#    Configuration Method        factor_set           PCC.mean MSE.mean
#    <fct>         <fct>         <chr>                   <dbl>    <dbl>
#  1 recursive     direct-dmd    dmd_only               0.0586  6.02e52
#  2 recursive     schur-dmd     dmd_only               0.255   1.74e 8
#  3 recursive     direct-dmdc   all_factors            0.155   2.85e13
#  4 recursive     direct-dmdc   reduced_factors_vif5   0.0957  1.43e43
#  5 recursive     standard-dmdc all_factors            0.313   4.14e 2
#  6 recursive     standard-dmdc reduced_factors_vif5   0.295   4.12e 2
#  7 recursive     schur-dmdc    all_factors            0.313   4.14e 2
###  8 recursive     schur-dmdc    reduced_factors_vif5   0.315   4.13e 2
#  9 iterative     direct-dmd    dmd_only               0.0934  1.91e 4
# 10 iterative     schur-dmd     dmd_only               0.386   3.80e 2
# 11 iterative     direct-dmdc   all_factors            0.154   4.95e 2
# 12 iterative     direct-dmdc   reduced_factors_vif5   0.127   1.15e 3
# 13 iterative     standard-dmdc all_factors            0.350   4.07e 2
# 14 iterative     standard-dmdc reduced_factors_vif5   0.299   3.90e 2
# 15 iterative     schur-dmdc    all_factors            0.348   4.08e 2
# 16 iterative     schur-dmdc    reduced_factors_vif5   0.296   3.98e 2

for (cfg in c("recursive", "iterative")) {
  p_snap_pcc_trait <- ggplot(
    snap_all %>% filter(!is.na(pcc), Configuration == cfg),
    aes(x = Method, y = pcc, fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) + 
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25, position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, colour = "black", position = position_dodge(width = 0.9), aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    #facet_grid(trait ~ Training.Period, scales = "free_y") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7")) +
    coord_cartesian(ylim = c(-0.75, 1)) +
    labs(
      title = paste0("Snapshot accuracy (PCC) by trait — ", cfg),
      x = NULL, y = "Pearson correlation (PCC)"
    ) +
    theme_bw(base_size = 9) + 
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      #legend.position = "none",
      strip.text = element_text(size = 7, face = "bold")
    )
  ggsave(file.path(res_fig_dir, paste0("snapshot_pcc_by_trait_", cfg, ".svg")),
        p_snap_pcc_trait, width = 10, height = 8, device = "svg")
}

# MSE by trait — one file per Configuration
for (cfg in c("recursive", "iterative")) {
  p_snap_mse_trait <- ggplot(
    snap_all %>% filter(!is.na(mse), Configuration == cfg),
    aes(x = Method, y = log(mse), fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) + 
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25, position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, colour = "black", position = position_dodge(width = 0.9), aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    #facet_grid(trait ~ Training.Period, scales = "free_y") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7")) +
    labs(
      title = paste0("Snapshot accuracy (MSE) by trait — ", cfg),
      x = NULL, y = "Mean squared error (MSE)"
    ) +
    theme_bw(base_size = 9) + 
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      legend.position = "none",
      strip.text = element_text(size = 7, face = "bold")
    )
  ggsave(file.path(res_fig_dir, paste0("snapshot_mse_by_trait_", cfg, ".svg")),
         p_snap_mse_trait, width = 10, height = 8, device = "svg")
}

# Mean PCC aggregated across traits — one tile per Model x Training.Period; one file per Configuration
snap_mean_pcc <- snap_all %>%
  filter(!is.na(pcc)) %>%
  group_by(Model, Training.Period, Configuration, factor_set, trait) %>%
  summarize(mean_pcc = mean(pcc, na.rm = TRUE), .groups = "drop")

for (cfg in c("recursive", "iterative")) {
  p_snap_heatmap <- ggplot(
    snap_mean_pcc %>% filter(Configuration == cfg),
    aes(x = trait, y = Model, fill = mean_pcc)
  ) +
    geom_tile(colour = "white", linewidth = 0.4) +
    facet_grid(~ Training.Period, scales = "free_y") + 
    geom_hline(yintercept = 2.5, linetype = "dashed", color = "grey50") +  
    geom_text(aes(label = round(mean_pcc, 2)), size = 2.5) +
    scale_fill_gradient2(low = "firebrick", mid = "white", high = "steelblue",
                         midpoint = 0, name = "Mean PCC", limits = c(-1, 1)) +
    labs(title = paste0("Mean snapshot PCC across traits — ", cfg),
         x = "Trait", y = "Method (factor set)") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      strip.text = element_text(face = "bold")
    )
  ggsave(file.path(res_fig_dir, paste0("snapshot_mean_pcc_heatmap_", cfg, ".svg")),
         p_snap_heatmap, width = 14, height = 6, device = "svg")
}

# 12.2 Longitudinal figures ---------------------------------------------------------------
# PCC distribution across test time steps — one file per Configuration
# long_mean_pcc <- long_all %>%
#   filter(!is.na(pcc)) %>%
#   group_by(Model, Training.Period, Configuration, factor_set, time_step) %>%
#   summarize(mean_pcc = mean(pcc, na.rm = TRUE), .groups = "drop")

# long_all %>% group_by(Method, factor_set, Configuration) %>% summarize(PCC.mean = mean(pcc), MSE.mean = mean(mse)) %>% arrange(Configuration) %>% select(Configuration, Method, factor_set, PCC.mean, MSE.mean)

for (cfg in c("recursive", "iterative")) {
  p_long_pcc_box <- ggplot(
    long_all %>% filter(Configuration == cfg),
    aes(x = Method, y = pcc, fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) + 
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25, position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, colour = "black", position = position_dodge(width = 0.9), aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    #facet_grid(trait ~ Training.Period, scales = "free_y") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7")) +
    #coord_cartesian(ylim = c(-0.75, 1)) +
    labs(
      title = paste0("Longitudinal accuracy (PCC) by trait — ", cfg),
      x = NULL, y = "Pearson correlation (PCC)"
    ) +
    theme_bw(base_size = 9) + 
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      #legend.position = "none",
      strip.text = element_text(size = 7, face = "bold")
    )
  ggsave(file.path(res_fig_dir, paste0("longitudinal_pcc_boxplot_", cfg, ".svg")),
         p_long_pcc_box, width = 10, height = 8, device = "svg")
}

# Longitudinal MSE distribution across test time steps — one file per Configuration
# long_mean_mse <- long_all %>%
#   filter(!is.na(mse), is.finite(mse)) %>%
#   group_by(Model, Training.Period, Configuration, factor_set, time_step) %>%
#   summarize(mean_mse = mean(mse, na.rm = TRUE), .groups = "drop")

for (cfg in c("recursive", "iterative")) {
  p_long_mse_box <- ggplot(
    long_all %>% filter(Configuration == cfg),
    aes(x = Method, y = log(mse), fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) + 
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25, position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, colour = "black", position = position_dodge(width = 0.9), aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    #facet_grid(trait ~ Training.Period, scales = "free_y") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7")) +
    labs(
      title = paste0("Longitudinal accuracy (MSE) by trait — ", cfg),
      x = NULL, y = "Mean squared error (MSE)"
    ) +
    theme_bw(base_size = 9) + 
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      legend.position = "none",
      strip.text = element_text(size = 7, face = "bold")
    )
  ggsave(file.path(res_fig_dir, paste0("longitudinal_mse_boxplot_", cfg, ".svg")),
         p_long_mse_box, width = 10, height = 8, device = "svg")
}

# Mean snapshot accuracy over time — PCC and MSE, one file per Configuration
snap_mean_pcc_time <- snap_all %>%
  filter(!is.na(pcc)) %>%
  mutate(time_step = as.numeric(time_step)) %>%
  group_by(Model, Training.Period, Configuration, factor_set, time_step, Method) %>%
  summarize(mean_pcc = mean(pcc, na.rm = TRUE), .groups = "drop")

snap_mean_mse_time <- snap_all %>%
  filter(!is.na(mse), is.finite(mse)) %>%
  mutate(time_step = as.numeric(time_step)) %>%
  group_by(Model, Training.Period, Configuration, factor_set, time_step, Method) %>%
  summarize(mean_mse = mean(mse, na.rm = TRUE), .groups = "drop")

for (cfg in c("recursive", "iterative")) {
  p_snap_pcc_time <- ggplot(
    snap_mean_pcc_time %>% filter(Configuration == cfg),
    aes(x = time_step, y = mean_pcc, colour = Method, group = Model, linetype = factor_set)
  ) +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.8) +
    facet_wrap(~ Training.Period, ncol = 1) +
    coord_cartesian(ylim = c(-0.2, 1)) +
    scale_linetype_manual(values = c("dmd_only" = "solid", "all_factors" = "dashed", "reduced_factors_vif5" = "dotted")) +
    #scale_colour_manual(values = model_colours) +
    labs(
      title = paste0("Mean snapshot PCC over time — ", cfg),
      x = "Time step (DAS)", y = "Mean PCC"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 7),
      strip.text = element_text(face = "bold"),
      legend.title = element_blank()
    ) +
    guides(colour = guide_legend(nrow = 2))
  ggsave(file.path(res_fig_dir, paste0("snapshot_pcc_over_time_", cfg, ".svg")),
         p_snap_pcc_time, width = 14, height = 10, device = "svg")

  p_snap_mse_time <- ggplot(
    snap_mean_mse_time %>% filter(Configuration == cfg),
    aes(x = time_step, y = log(mean_mse), colour = Method, group = Model, linetype = factor_set)
  ) +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.8) +
    facet_wrap(~ Training.Period, ncol = 1) +
    scale_linetype_manual(values = c("dmd_only" = "solid", "all_factors" = "dashed", "reduced_factors_vif5" = "dotted")) +
    #scale_colour_manual(values = model_colours) +
    labs(
      title = paste0("Mean snapshot MSE over time — ", cfg),
      x = "Time step (DAS)", y = "Log Mean MSE"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 7),
      strip.text = element_text(face = "bold"),
      legend.title = element_blank()
    ) +
    guides(colour = guide_legend(nrow = 2))
  ggsave(file.path(res_fig_dir, paste0("snapshot_mse_over_time_", cfg, ".svg")),
         p_snap_mse_time, width = 14, height = 10, device = "svg")
}

# PCC by trait panel — mean over time per trait; one file per Configuration
long_trait_pcc <- long_all %>%
  filter(!is.na(pcc)) %>%
  group_by(Model, Training.Period, Configuration, factor_set, trait) %>%
  summarize(mean_pcc = mean(pcc, na.rm = TRUE), .groups = "drop")

for (cfg in c("recursive", "iterative")) {
  p_long_pcc_trait <- ggplot(
    long_trait_pcc %>% filter(Configuration == cfg),
    aes(x = Model, y = mean_pcc, fill = Model)
  ) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    facet_grid(trait ~ Training.Period, scales = "free_y") +
    scale_fill_manual(values = model_colours) +
    labs(
      title = paste0("Mean longitudinal PCC by trait — ", cfg),
      x = NULL, y = "Mean PCC over test period"
    ) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      legend.position = "none",
      strip.text = element_text(size = 7, face = "bold")
    )
  ggsave(file.path(res_fig_dir, paste0("longitudinal_pcc_by_trait_", cfg, ".svg")),
         p_long_pcc_trait, width = 20, height = 22, device = "svg")
}

message("Result figures saved to: ", res_fig_dir)


