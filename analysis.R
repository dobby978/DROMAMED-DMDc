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
    n_test <- total_time - n_train
    if (total_time < n_train + n_test) {
      stop(paste0("Not enough time points for a ", n_train, "/", n_test, " train/test split: found ", total_time))
    }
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
          list(name = "direct-dmd",    method = "direct",        use_control = FALSE, dir = file.path("direct-dmd",         paste0(names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test))),
          list(name = "schur-dmd",     method = "schur-dmd",     use_control = FALSE, dir = file.path("schur-dmd",          paste0(names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test)))
        )
      )
    }

    for (spec in model_specs) {
      base_method_dir <- file.path(fig_dir, spec$dir)
      dir.create(base_method_dir, recursive = TRUE, showWarnings = FALSE)

      # ------------------------------------------------------------------
      # 1. Fit model on training data (shared by both evaluations below).
      # ------------------------------------------------------------------
      components <- dmdecomp(
        X_train,
        Y_arr = if (spec$use_control) Y_train else NULL,
        method = spec$method,
        norm_method = "minmax",
        norm_method_u = "none",
        plot_diagnostics = TRUE,
        plots_dir = file.path(base_method_dir, "components")
      )

      # Helper: attach shared metadata columns to a result data frame.
      add_meta <- function(df) {
        df %>% mutate(
          Method          = spec$name,
          tp.tr           = n_train,
          tp.ts           = n_test,
          Training.Period = names(DAS_idx)[i],
          r = ifelse(spec$name %in% c("direct-dmd", "direct-dmdc"), NA_real_, median(components$r_vec)),
          p = ifelse(spec$name %in% c("direct-dmd", "direct-dmdc"), NA_real_, median(components$p_vec))
        )
      }

      # ------------------------------------------------------------------
      # 2. Testing accuracy
      # reconstruct_dmd returns X_pred_arr[, 1:(n_steps+1), ] where col 1
      # is the initial condition (== X_obs[,1,]).  Drop it with [,-1,] so
      # predictions align with X_test_norm[,-1,]  (t = 2 … n_test+1).
      # ------------------------------------------------------------------
      Y_test_norm <- if (spec$use_control) Y_test else NULL
      X_test_norm <- dynamicGP:::.apply_norm_to_arr(X_test, components$norm_params)

      recon_test <- reconstruct_dmd(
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

      # Both arrays already have the initial condition removed; X_test_obs
      # is sliced the same way so all three share the same time axis.
      X_pred_test_multi <- recon_test$X_pred_arr
      X_pred_test_one   <- recon_test$X_pred_1step_arr
      #X_test_obs        <- X_test_norm[,                 -1, , drop = FALSE]

#      res_re_test <- compare_arrays(
#        X_test_norm[,       -1, , drop = FALSE], 
#        X_pred_test_multi[, -1, , drop = FALSE],
#        rv_by_trait = TRUE, rv_by_geno = TRUE,
#        mantel_by_trait = TRUE, mantel_by_geno = TRUE,
#        tp_by_geno = TRUE, save_plots = TRUE,
#        plots_dir = file.path(base_method_dir, "comparison"),
#        label = paste0("testing_accuracy:_recursive_", spec$name, "_", names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test)
#      )
#      res_it_test <- compare_arrays(
#        X_test_norm[,     -1, , drop = FALSE], 
#        X_pred_test_one[, -1, , drop = FALSE],
#        rv_by_trait = TRUE, rv_by_geno = TRUE,
#        mantel_by_trait = TRUE, mantel_by_geno = TRUE,
#        tp_by_geno = TRUE, save_plots = TRUE,
#        plots_dir = file.path(base_method_dir, "comparison_it"),
#        label = paste0("testing_accuracy:_iterative_", spec$name, "_", names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test)
#      )

      plot_trajectories(
        list(obs = X_test_norm, re = X_pred_test_multi, it = X_pred_test_one),
        plots_dir = file.path(base_method_dir, "trajectories"),
        save_plots = TRUE, width = 12, height = 8
      )

#      spec_test_snap <- add_meta(bind_rows(
#        res_re_test$snapshot    %>% mutate(Configuration = "recursive"),
#        res_it_test$snapshot    %>% mutate(Configuration = "iterative")
#      ))
#      spec_test_long <- add_meta(bind_rows(
#        res_re_test$longitudinal %>% mutate(Configuration = "recursive"),
#        res_it_test$longitudinal %>% mutate(Configuration = "iterative")
#      ))

      # ------------------------------------------------------------------
      # 3. Training accuracy
      # reconstruct_dmd with n_steps = n_train-1 returns X_pred_arr with
      # dim[2] = n_train.  Col 1 is the initial condition; drop it so
      # predictions align with X_train_norm[,-1,]  (t = 2 … n_train).
      # ------------------------------------------------------------------
      Y_train_norm <- if (spec$use_control) Y_train else NULL
      X_train_norm <- dynamicGP:::.apply_norm_to_arr(X_train, components$norm_params)

      recon_train <- reconstruct_dmd(
        A_arr = components$A_arr,
        B_arr = if (spec$use_control) components$B_arr else NULL,
        Y_arr = Y_train_norm,
        X_obs = X_train_norm,
        plot_reconstruction = TRUE,
        return_single_step = TRUE,
        plot_stacked_influence = spec$use_control,
        plot_forward_propagation = TRUE,
        n_steps = n_train - 1L,
        save_plots = TRUE,
        plots_dir = file.path(base_method_dir, "reconstruction_training")
      )

      X_pred_train_multi <- recon_train$X_pred_arr
      X_pred_train_one   <- recon_train$X_pred_1step_arr

#      res_re_train <- compare_arrays(
#        X_train_norm[,       -1, , drop = FALSE], 
#        X_pred_train_multi[, -1, , drop = FALSE],
#        rv_by_trait = TRUE, rv_by_geno = TRUE,
#        mantel_by_trait = TRUE, mantel_by_geno = TRUE,
#        tp_by_geno = TRUE, save_plots = TRUE,
#        plots_dir = file.path(base_method_dir, "comparison_training"),
#        label = paste0("training_accuracy:_recursive_", spec$name, "_", names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test)
#      )
#      res_it_train <- compare_arrays(
#        X_train_norm[,     -1, , drop = FALSE], 
#        X_pred_train_one[, -1, , drop = FALSE],
#        rv_by_trait = TRUE, rv_by_geno = TRUE,
#        mantel_by_trait = TRUE, mantel_by_geno = TRUE,
#        tp_by_geno = TRUE, save_plots = TRUE,
#        plots_dir = file.path(base_method_dir, "comparison_it_training"),
#        label = paste0("training_accuracy:_iterative_", spec$name, "_", names(DAS_idx)[i], "_tp.tr=", n_train, "_tp.ts=", n_test)
#      )
#
      plot_trajectories(
        list(obs = X_train_norm, re = X_pred_train_multi, it = X_pred_train_one),
        plots_dir = file.path(base_method_dir, "trajectories_training"),
        save_plots = TRUE, width = 12, height = 8
      )
#
#      spec_train_snap <- add_meta(bind_rows(
#        res_re_train$snapshot    %>% mutate(Configuration = "recursive"),
#        res_it_train$snapshot    %>% mutate(Configuration = "iterative")
#      ))
#      spec_train_long <- add_meta(bind_rows(
#        res_re_train$longitudinal %>% mutate(Configuration = "recursive"),
#        res_it_train$longitudinal %>% mutate(Configuration = "iterative")
#      ))
#
#      # Save per-method results for this spec / period / tag.
#      method_key  <- paste0(names(DAS_idx)[i], "_", tag, "_", spec$name)
#      results_dir <- file.path(base_dir, "Results")
#     dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
#     write.csv(spec_test_snap,  file.path(results_dir, paste0("results_", method_key, "_testing.csv")),       row.names = FALSE)
#     write.csv(spec_test_long,  file.path(results_dir, paste0("results_", method_key, "_testing_long.csv")),  row.names = FALSE)
#     write.csv(spec_train_snap, file.path(results_dir, paste0("results_", method_key, "_training.csv")),      row.names = FALSE)
#     write.csv(spec_train_long, file.path(results_dir, paste0("results_", method_key, "_training_long.csv")), row.names = FALSE)
    }
  }
}


# 12. Results visualization ---------------------------------------------------------------
# Load all snapshot and longitudinal CSV files from the Results directory.
# Each file encodes the factor set (all_factors vs reduced_factors_vif5) in its name.
# A factor_set column is derived from the filename so that DMDc methods can be
# compared across factor sets, while DMD-only methods have no factor set.

results_dir <- file.path(base_dir, "Results")

snap_files <- list.files(results_dir, pattern = "_testing.csv$",      full.names = TRUE)
long_files <- list.files(results_dir, pattern = "_testing_long.csv$", full.names = TRUE)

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

snap_all$Model <- factor(snap_all$Model, levels = model_levels[c(1, 3, 2, 6, 5, 7, 4, 8)])
# 12.1 Snapshot figures -------------------------------------------------------------------
# PCC by trait — faceted by Training.Period; one file per Configuration

snap_all %>% filter(!factor_set == "all_factors", !Method == "schur-dmdc") %>%
  group_by(Method, factor_set, Configuration) %>% 
  summarize(
    PCC.mean = mean(pcc),
    PCC.sd   = sd(pcc), 
    MSE.mean = mean(mse),
    MSE.sd   = sd(mse)) %>% 
  arrange(Configuration) %>% 
  select(Configuration, factor_set, PCC.mean, PCC.sd, MSE.mean, MSE.sd) %>%
  as.data.frame()
  
# # Groups:   Method, factor_set [4]
#   Configuration Method        factor_set           PCC.mean PCC.sd MSE.mean  MSE.sd
#   <fct>         <fct>         <chr>                   <dbl>  <dbl>    <dbl>   <dbl>
# 1 recursive     direct-dmd    dmd_only               0.0586  0.319  6.02e52 1.16e54
# 2 recursive     schur-dmd     dmd_only               0.255   0.352  1.74e 8 1.16e 9
# 3 recursive     direct-dmdc   reduced_factors_vif5   0.0957  0.300  1.43e43 2.54e44
#### 4 recursive     standard-dmdc reduced_factors_vif5   0.295   0.310  4.12e 2 3.08e 3
# 5 iterative     direct-dmd    dmd_only               0.0934  0.336  1.91e 4 8.54e 4
# 6 iterative     schur-dmd     dmd_only               0.386   0.305  3.80e 2 2.78e 3
# 7 iterative     direct-dmdc   reduced_factors_vif5   0.127   0.333  1.15e 3 5.51e 3
# 8 iterative     standard-dmdc reduced_factors_vif5   0.299   0.326  3.90e 2 2.91e 3
#
#           Method Configuration Training.Period           factor_set     PCC.mean    PCC.sd     MSE.mean       MSE.sd
# 1     direct-dmd     recursive    pre_stress_1             dmd_only  0.039233416 0.2936784 1.301116e+53 1.699681e+54
# 2     direct-dmd     recursive   post_stress_1             dmd_only -0.009183098 0.3270324 4.483777e+40 4.033080e+41
# 3     direct-dmd     recursive    pre_stress_2             dmd_only  0.213437658 0.3086587 2.089662e+00 6.875797e+00
# 4      schur-dmd     recursive    pre_stress_1             dmd_only  0.233059827 0.3192060 3.748457e+08 1.679836e+09
# 5      schur-dmd     recursive   post_stress_1             dmd_only  0.174094590 0.3738768 8.706430e+02 2.313834e+03
#### 6      schur-dmd     recursive    pre_stress_2             dmd_only  0.437465383 0.3229641 1.478884e+00 6.715053e+00
# 7    direct-dmdc     recursive    pre_stress_1 reduced_factors_vif5  0.090050648 0.2862269 2.086681e+23 2.427953e+24
# 8    direct-dmdc     recursive   post_stress_1 reduced_factors_vif5  0.020077638 0.3028284 4.294264e+43 4.382588e+44
# 9    direct-dmdc     recursive    pre_stress_2 reduced_factors_vif5  0.232303777 0.2772408 5.219839e+00 1.590394e+01
# 10 standard-dmdc     recursive    pre_stress_1 reduced_factors_vif5  0.180314504 0.3069437 8.809149e+02 4.476825e+03
# 11 standard-dmdc     recursive   post_stress_1 reduced_factors_vif5  0.379228780 0.2957461 1.214068e+01 8.445332e+01
# 12 standard-dmdc     recursive    pre_stress_2 reduced_factors_vif5  0.418990825 0.2427100 1.311052e+00 6.988169e+00
# 13    direct-dmd     iterative    pre_stress_1             dmd_only -0.004835467 0.2823000 4.084188e+04 1.219715e+05
# 14    direct-dmd     iterative   post_stress_1             dmd_only  0.108379911 0.3017211 4.948469e+02 1.588406e+03
# 15    direct-dmd     iterative    pre_stress_2             dmd_only  0.292137740 0.4027907 7.536688e+00 1.933875e+01
# 16     schur-dmd     iterative    pre_stress_1             dmd_only  0.306486514 0.3009753 8.126081e+02 4.041003e+03
# 17     schur-dmd     iterative   post_stress_1             dmd_only  0.447401108 0.3008215 1.074118e+01 7.239107e+01
# 18     schur-dmd     iterative    pre_stress_2             dmd_only  0.464986255 0.2783233 1.191507e+00 6.241792e+00
# 19   direct-dmdc     iterative    pre_stress_1 reduced_factors_vif5  0.114670107 0.3318118 2.154325e+03 7.861816e+03
# 20   direct-dmdc     iterative   post_stress_1 reduced_factors_vif5  0.095524690 0.2976917 4.563393e+02 1.606442e+03
# 21   direct-dmdc     iterative    pre_stress_2 reduced_factors_vif5  0.208616164 0.3757096 8.179125e+00 1.838766e+01
# 22 standard-dmdc     iterative    pre_stress_1 reduced_factors_vif5  0.158175047 0.2974662 8.334266e+02 4.229506e+03
# 23 standard-dmdc     iterative   post_stress_1 reduced_factors_vif5  0.385966927 0.3165876 1.159912e+01 8.077778e+01
# 24 standard-dmdc     iterative    pre_stress_2 reduced_factors_vif5  0.477206234 0.2594641 1.269164e+00 6.804298e+00

for (cfg in c("recursive", "iterative")) {
  p_snap_pcc_trait <- ggplot(
    snap_all %>% filter(!is.na(pcc), 
                        Configuration == cfg, 
                        !factor_set == "all_factors",
                        !Method == "schur-dmdc"),
    aes(x = Method, y = pcc, fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) + 
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25, position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, colour = "black", position = position_dodge(width = 0.9), aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    facet_grid(~ Training.Period, scales = "free_y") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7"),
                      labels = c("DMD", "DMDc", "all_factors")) +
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
    snap_all %>% filter(!is.na(mse), 
                        Configuration == cfg, 
                        !factor_set == "all_factors",
                        !Method == "schur-dmdc"),
    aes(x = Method, y = log(mse), fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) + 
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25, position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, colour = "black", position = position_dodge(width = 0.9), aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    facet_grid(~ Training.Period, scales = "free_y") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7"),
                      labels = c("DMD", "DMDc", "all_factors")) +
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
  filter(!is.na(pcc),
         !factor_set == "all_factors",
         !Method == "schur-dmdc") %>%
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

long_all %>% filter(!factor_set == "all_factors", !Method == "schur-dmdc") %>%
  group_by(Method, factor_set, Configuration) %>% 
  summarize(
    PCC.mean = mean(pcc),
    PCC.sd   = sd(pcc), 
    MSE.mean = mean(mse),
    MSE.sd   = sd(mse)) %>% 
  arrange(Configuration) %>% 
  select(Configuration, Method, factor_set, PCC.mean, PCC.sd, MSE.mean, MSE.sd) %>%
  as.data.frame()

# # Groups:   Method, factor_set [4]
#   Configuration Method        factor_set           PCC.mean PCC.sd MSE.mean  MSE.sd
#   <fct>         <fct>         <chr>                   <dbl>  <dbl>    <dbl>   <dbl>
# 1 recursive     direct-dmd    dmd_only              -0.0654  0.534  4.34e52 6.11e53
# 2 recursive     schur-dmd     dmd_only              -0.0898  0.630  1.25e 8 8.61e 8
# 3 recursive     direct-dmdc   reduced_factors_vif5   0.0199  0.585  1.43e43 1.79e44
# 4 recursive     standard-dmdc reduced_factors_vif5  -0.0255  0.417  2.98e 2 1.67e 3
# 5 iterative     direct-dmd    dmd_only               0.136   0.650  1.38e 4 8.70e 4
# 6 iterative     schur-dmd     dmd_only               0.426   0.544  2.75e 2 1.53e 3
# 7 iterative     direct-dmdc   reduced_factors_vif5   0.121   0.656  8.73e 2 4.43e 3
# 8 iterative     standard-dmdc reduced_factors_vif5   0.334   0.538  2.82e 2 1.60e 3
#
#    Configuration Training.Period        Method           factor_set    PCC.mean    PCC.sd     MSE.mean       MSE.sd
# 1      recursive    pre_stress_1    direct-dmd             dmd_only  0.01810878 0.2300420 1.301116e+53 1.055013e+54
# 2      recursive   post_stress_1    direct-dmd             dmd_only -0.02162466 0.5034905 4.483777e+40 2.673960e+41
# 3      recursive    pre_stress_2    direct-dmd             dmd_only -0.19262963 0.7246916 2.089662e+00 5.751192e+00
# 4      recursive    pre_stress_1     schur-dmd             dmd_only  0.14118883 0.4683221 3.748457e+08 1.461084e+09
# 5      recursive   post_stress_1     schur-dmd             dmd_only -0.16679357 0.6129301 8.706430e+02 4.159273e+03
# 6      recursive    pre_stress_2     schur-dmd             dmd_only -0.24377494 0.7187278 1.478884e+00 5.056718e+00
# 7      recursive    pre_stress_1   direct-dmdc reduced_factors_vif5  0.24806971 0.4600210 2.086681e+23 2.009784e+24
# 8      recursive   post_stress_1   direct-dmdc reduced_factors_vif5 -0.01046575 0.4827044 4.294264e+43 3.086408e+44
# 9      recursive    pre_stress_2   direct-dmdc reduced_factors_vif5 -0.17787497 0.7028334 5.219839e+00 2.772806e+01
# 10     recursive    pre_stress_1 standard-dmdc reduced_factors_vif5  0.08721698 0.2574512 8.809149e+02 2.805225e+03
# 11     recursive   post_stress_1 standard-dmdc reduced_factors_vif5 -0.21572406 0.5259087 1.214068e+01 5.103579e+01
# 12     recursive    pre_stress_2 standard-dmdc reduced_factors_vif5  0.05203638 0.3531275 1.311052e+00 5.317434e+00
# 13     iterative    pre_stress_1    direct-dmd             dmd_only  0.04147271 0.6165444 4.084188e+04 1.471732e+05
# 14     iterative   post_stress_1    direct-dmd             dmd_only  0.08086099 0.6028840 4.948469e+02 2.539725e+03
# 15     iterative    pre_stress_2    direct-dmd             dmd_only  0.28599224 0.7012686 7.536688e+00 3.025126e+01
# 16     iterative    pre_stress_1     schur-dmd             dmd_only  0.41921026 0.5480838 8.126081e+02 2.575775e+03
# 17     iterative   post_stress_1     schur-dmd             dmd_only  0.39457369 0.5010550 1.074118e+01 4.302013e+01
# 18     iterative    pre_stress_2     schur-dmd             dmd_only  0.46527954 0.5799073 1.191507e+00 4.738318e+00
# 19     iterative    pre_stress_1   direct-dmdc reduced_factors_vif5  0.06089388 0.6237299 2.154325e+03 7.052158e+03
# 20     iterative   post_stress_1   direct-dmdc reduced_factors_vif5  0.08850411 0.6288592 4.563393e+02 2.592443e+03
# 21     iterative    pre_stress_2   direct-dmdc reduced_factors_vif5  0.21336103 0.7059556 8.179125e+00 2.687060e+01
# 22     iterative    pre_stress_1 standard-dmdc reduced_factors_vif5  0.38467956 0.5472866 8.334266e+02 2.684541e+03
# 23     iterative   post_stress_1 standard-dmdc reduced_factors_vif5  0.23976964 0.5099589 1.159912e+01 4.824123e+01
# 24     iterative    pre_stress_2 standard-dmdc reduced_factors_vif5  0.37856997 0.5465582 1.269164e+00 5.158244e+00

for (cfg in c("recursive", "iterative")) {
  p_long_pcc_box <- ggplot(
    long_all %>% filter(Configuration == cfg, 
                        !factor_set == "all_factors",
                        !Method == "schur-dmdc"),
    aes(x = Method, y = pcc, fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) + 
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25, position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, colour = "black", position = position_dodge(width = 0.9), aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    facet_grid(~ Training.Period, scales = "free_y") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7"),
                      labels = c("DMD", "DMDc", "all_factors")) +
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
    long_all %>% filter(Configuration == cfg, 
                        !factor_set == "all_factors",
                        !Method == "schur-dmdc"),
    aes(x = Method, y = log(mse), fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) + 
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25, position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, colour = "black", position = position_dodge(width = 0.9), aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8, size = 3, fontface = "bold", colour = "grey20") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7"),
                      labels = c("DMD", "DMDc", "all_factors")) +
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




# 12.3 Training accuracy figures ---------------------------------------------------------------
results_train_dir <- file.path(base_dir, "Results")

snap_train_files <- list.files(results_train_dir, pattern = "_training.csv$",      full.names = TRUE)
long_train_files <- list.files(results_train_dir, pattern = "_training_long.csv$", full.names = TRUE)

snap_train_all <- lapply(snap_train_files, function(f) {
  read.csv(f) %>% mutate(factor_set = extract_factor_set(f))
}) %>% bind_rows()

long_train_all <- lapply(long_train_files, function(f) {
  read.csv(f) %>% mutate(factor_set = extract_factor_set(f))
}) %>% bind_rows()

snap_train_all$Method          <- factor(snap_train_all$Method,          levels = c("direct-dmd", "schur-dmd", "direct-dmdc", "standard-dmdc", "schur-dmdc"))
snap_train_all$Configuration   <- factor(snap_train_all$Configuration,   levels = c("recursive", "iterative"))
snap_train_all$Training.Period <- factor(snap_train_all$Training.Period, levels = names(DAS_idx))

long_train_all$Method          <- factor(long_train_all$Method,          levels = c("direct-dmd", "schur-dmd", "direct-dmdc", "standard-dmdc", "schur-dmdc"))
long_train_all$Configuration   <- factor(long_train_all$Configuration,   levels = c("recursive", "iterative"))
long_train_all$Training.Period <- factor(long_train_all$Training.Period, levels = names(DAS_idx))

dmd_methods <- c("direct-dmd", "schur-dmd")
snap_train_all <- snap_train_all %>%
  filter(!(Method %in% dmd_methods & factor_set == "reduced_factors_vif5")) %>%
  mutate(factor_set = ifelse(Method %in% dmd_methods, "dmd_only", factor_set))

long_train_all <- long_train_all %>%
  filter(!(Method %in% dmd_methods & factor_set == "reduced_factors_vif5")) %>%
  mutate(factor_set = ifelse(Method %in% dmd_methods, "dmd_only", factor_set))

snap_train_all <- snap_train_all %>%
  mutate(Model = ifelse(factor_set == "dmd_only", as.character(Method),
                        paste0(as.character(Method), "\n(", factor_set, ")")))

long_train_all <- long_train_all %>%
  mutate(Model = ifelse(factor_set == "dmd_only", as.character(Method),
                        paste0(as.character(Method), "\n(", factor_set, ")")))

# Mean snapshot accuracy over time — PCC and MSE, one file per Configuration
snap_train_mean_pcc_time <- snap_train_all %>%
  filter(!is.na(pcc)) %>%
  mutate(time_step = as.numeric(time_step)) %>%
  group_by(Model, Training.Period, Configuration, factor_set, time_step, Method) %>%
  summarize(mean_pcc = mean(pcc, na.rm = TRUE), .groups = "drop")

snap_train_mean_mse_time <- snap_train_all %>%
  filter(!is.na(mse), is.finite(mse)) %>%
  mutate(time_step = as.numeric(time_step)) %>%
  group_by(Model, Training.Period, Configuration, factor_set, time_step, Method) %>%
  summarize(mean_mse = mean(mse, na.rm = TRUE), .groups = "drop")


res_fig_dir_train <- file.path(fig_dir, "results_training_summary")
dir.create(res_fig_dir_train, recursive = TRUE, showWarnings = FALSE)

for (cfg in c("recursive", "iterative")) {
  p_train_snap_pcc <- ggplot(
    snap_train_all %>% filter(!is.na(pcc), Configuration == cfg),
    aes(x = Method, y = pcc, fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) +
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25,
                 position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5,
                 colour = "black", position = position_dodge(width = 0.9),
                 aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8,
             size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8,
             size = 3, fontface = "bold", colour = "grey20") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7")) +
    coord_cartesian(ylim = c(-0.75, 1)) +
    labs(
      title = paste0("Training accuracy (PCC) by trait — ", cfg),
      x = NULL, y = "Pearson correlation (PCC)"
    ) +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      strip.text = element_text(size = 7, face = "bold")
    )

  ggsave(file.path(res_fig_dir_train, paste0("training_snapshot_pcc_by_trait_", cfg, ".svg")),
         p_train_snap_pcc, width = 10, height = 8, device = "svg")

  p_train_snap_mse <- ggplot(
    snap_train_all %>% filter(!is.na(mse), Configuration == cfg),
    aes(x = Method, y = log(mse), fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) +
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25,
                 position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5,
                 colour = "black", position = position_dodge(width = 0.9),
                 aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8,
             size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8,
             size = 3, fontface = "bold", colour = "grey20") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7")) +
    labs(
      title = paste0("Training accuracy (MSE) by trait — ", cfg),
      x = NULL, y = "Log Mean squared error (MSE)"
    ) +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      strip.text = element_text(size = 7, face = "bold")
    )

  ggsave(file.path(res_fig_dir_train, paste0("training_snapshot_mse_by_trait_", cfg, ".svg")),
         p_train_snap_mse, width = 10, height = 8, device = "svg")


  p_train_long_pcc <- ggplot(
    long_train_all %>% filter(Configuration == cfg),
    aes(x = Method, y = pcc, fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) +
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25,
                 position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5,
                 colour = "black", position = position_dodge(width = 0.9),
                 aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8,
             size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8,
             size = 3, fontface = "bold", colour = "grey20") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7")) +
    labs(
      title = paste0("Training longitudinal accuracy (PCC) — ", cfg),
      x = NULL, y = "Pearson correlation (PCC)"
    ) +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      strip.text = element_text(size = 7, face = "bold")
    )

  ggsave(file.path(res_fig_dir_train, paste0("training_longitudinal_pcc_boxplot_", cfg, ".svg")),
         p_train_long_pcc, width = 10, height = 8, device = "svg")

  p_train_long_mse <- ggplot(
    long_train_all %>% filter(Configuration == cfg),
    aes(x = Method, y = log(mse), fill = factor_set)
  ) +
    geom_violin(linewidth = 0.25) +
    geom_boxplot(outlier.size = 0.5, linewidth = 0.25, width = 0.25,
                 position = position_dodge(width = 0.9), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5,
                 colour = "black", position = position_dodge(width = 0.9),
                 aes(group = factor_set, fill = factor_set)) +
    geom_vline(xintercept = 2.5, linetype = "dashed", color = "grey50") +
    annotate("text", x = 1.5, y = Inf, label = "DMD",  vjust = 1.8,
             size = 3, fontface = "bold", colour = "grey20") +
    annotate("text", x = 4,   y = Inf, label = "DMDc", vjust = 1.8,
             size = 3, fontface = "bold", colour = "grey20") +
    scale_fill_manual(values = c("#7C77B9", "#DBCBD8", "#14FFF7")) +
    labs(
      title = paste0("Training longitudinal accuracy (MSE) — ", cfg),
      x = NULL, y = "Log Mean squared error (MSE)"
    ) +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      strip.text = element_text(size = 7, face = "bold")
    )

  ggsave(file.path(res_fig_dir_train, paste0("training_longitudinal_mse_boxplot_", cfg, ".svg")),
         p_train_long_mse, width = 10, height = 8, device = "svg")
  

  p_snap_train_pcc_time <- ggplot(
    snap_train_mean_pcc_time %>% filter(Configuration == cfg),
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

  ggsave(file.path(res_fig_dir_train, paste0("training_snapshot_pcc_over_time_", cfg, ".svg")),
         p_snap_train_pcc_time, width = 14, height = 10, device = "svg")

  p_snap_train_mse_time <- ggplot(
    snap_train_mean_mse_time %>% filter(Configuration == cfg),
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
  ggsave(file.path(res_fig_dir_train, paste0("training_snapshot_mse_over_time_", cfg, ".svg")),
         p_snap_train_mse_time, width = 14, height = 10, device = "svg")
}



# Mean snapshot accuracy over time — PCC and MSE, one file per Configuration
# Use distinct plot labels for train/test source without relying on tr.ts in plotting.
snap_mean_pcc_time_merged <- bind_rows(
  snap_train_mean_pcc_time %>% mutate(Source = "training"),
  snap_mean_pcc_time %>% mutate(Source = "testing")
)

snap_mean_mse_time_merged <- bind_rows(
  snap_train_mean_mse_time %>% mutate(Source = "training"),
  snap_mean_mse_time %>% mutate(Source = "testing")
)

# Break positions for the train/test boundary in each facet.
snap_break_points <- snap_train_mean_pcc_time %>%
  group_by(Configuration, Training.Period) %>%
  summarize(break_x = max(time_step) + 0.5, .groups = "drop")

tr.ts_label_buffer <- 3
train_test_labels <- snap_break_points %>%
  slice(rep(seq_len(n()), each = 2)) %>%
  mutate(Source = rep(c("training", "testing"), length.out = n()),
         x = ifelse(Source == "training", break_x - tr.ts_label_buffer, break_x + tr.ts_label_buffer),
         y = 1.1,
         label = ifelse(Source == "training", "\u21D0 Training", "Testing \u21D2")) %>%
  select(Configuration, Training.Period, Source, x, y, label)

red_period_labels <- tibble(
  x = c(28, 76),
  y = 1.1,
  label = c("Stress Period 1", "Stress Period 2")
)

red_period_boxes <- geom_rect(
      data = data.frame(xmin = c(17 + 0.5, 59 + 0.5), xmax = c(39 - 0.5, 93 - 0.5), ymin = -Inf, ymax = Inf),
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE,
      fill = "red",
      alpha = 0.08
    )

train_test_labels_mse <- train_test_labels %>% mutate(y = Inf)
red_period_labels_mse <- red_period_labels %>% mutate(y = Inf)

res_fig_dir_train <- file.path(fig_dir, "results_training_summary")
dir.create(res_fig_dir_train, recursive = TRUE, showWarnings = FALSE)

snap_mean_pcc_time_merged <- snap_mean_pcc_time_merged %>%
  filter(!Method == "schur-dmdc",
         !factor_set == "all_factors")

snap_mean_mse_time_merged <- snap_mean_mse_time_merged %>%
  filter(!Method == "schur-dmdc",
         !factor_set == "all_factors")

for (cfg in c("recursive", "iterative")) {
  p_snap_train_pcc_time <- ggplot(
    snap_mean_pcc_time_merged %>% filter(Configuration == cfg),
    aes(x = time_step, y = mean_pcc, colour = Method, group = interaction(Model, Source), linetype = factor_set)
  ) +
    red_period_boxes +
    geom_text(
      data = train_test_labels %>% filter(Configuration == cfg),
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      colour = "black",
      size = 3,
      fontface = "bold"
    ) +
    geom_text(
      data = red_period_labels,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      colour = "darkred",
      size = 3,
      fontface = "bold"
    ) +
    geom_hline(
      aes(yintercept = 0),
      inherit.aes = FALSE,
      linetype = "solid",
      colour = "black",
      linewidth = 0.4
    ) +
    geom_vline(
      data = snap_break_points %>% filter(Configuration == cfg),
      aes(xintercept = break_x),
      inherit.aes = FALSE,
      linetype = "dashed",
      colour = "grey40",
      linewidth = 0.75
    ) +
    scale_x_continuous(breaks = seq(10, 93, by = 5), labels = seq(10, 93, by = 5)) +
    scale_y_continuous(breaks = seq(-0.2, 1, by = 0.2), labels = sprintf("%.1f", seq(-0.2, 1, by = 0.2))) +    
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.8) +
    facet_wrap(~ Training.Period, ncol = 1) +
    coord_cartesian(ylim = c(-0.2, 1.1)) +
    scale_linetype_manual(values = c("dmd_only" = "solid", "reduced_factors_vif5" = "dashed"), # "all_factors" = "dashed",
                          labels = c("dmd_only" = "DMD",   "reduced_factors_vif5" = "DMDc")) + # "all_factors" = "dashed",
    #scale_colour_manual(values = model_colours) +
    labs(
      title = paste0("Mean snapshot PCC over time — ", cfg),
      x = "Days After Sowing", y = "Mean PCC"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 7),
      strip.text = element_text(face = "bold"),
      legend.title = element_blank()
    ) +
    guides(colour = guide_legend(nrow = 2))

  ggsave(file.path(res_fig_dir_train, paste0("merged_snapshot_pcc_over_time_", cfg, ".svg")),
         p_snap_train_pcc_time, width = 14, height = 10, device = "svg")

  p_snap_train_mse_time <- ggplot(
    snap_mean_mse_time_merged %>% filter(Configuration == cfg),
    aes(x = time_step, y = log(mean_mse), colour = Method, group = interaction(Model, Source), linetype = factor_set)
  ) +
    red_period_boxes +
    geom_text(
      data = train_test_labels_mse %>% filter(Configuration == cfg),
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      colour = "black",
      size = 3,
      fontface = "bold",
      vjust = 2
    ) +
    geom_text(
      data = red_period_labels_mse,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      colour = "darkred",
      size = 3,
      fontface = "bold",
      vjust = 2
    ) +
    geom_hline(
      aes(yintercept = 0),
      inherit.aes = FALSE,
      linetype = "solid",
      colour = "black",
      linewidth = 0.4
    ) +
    geom_vline(
      data = snap_break_points %>% filter(Configuration == cfg),
      aes(xintercept = break_x),
      inherit.aes = FALSE,
      linetype = "dotted",
      colour = "grey40",
      linewidth = 0.75
    ) +
    scale_x_continuous(breaks = seq(10, 93, by = 5), labels = seq(10, 93, by = 5)) +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.8) +
    facet_wrap(~ Training.Period, ncol = 1, scales = "free_y") +
    scale_linetype_manual(values = c("dmd_only" = "solid", "reduced_factors_vif5" = "dashed"), # "all_factors" = "dashed",
                          labels = c("dmd_only" = "DMD", "reduced_factors_vif5" = "DMDc")) + # "all_factors" = "dashed",
    #scale_colour_manual(values = model_colours) +
    labs(
      title = paste0("Mean snapshot MSE over time — ", cfg),
      x = "Days After Sowing", y = "Log Mean MSE"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 7),
      strip.text = element_text(face = "bold"),
      legend.title = element_blank()
    ) +
    guides(colour = guide_legend(nrow = 2))
  ggsave(file.path(res_fig_dir_train, paste0("merged_snapshot_mse_over_time_", cfg, ".svg")),
         p_snap_train_mse_time, width = 14, height = 10, device = "svg")
}

# 12.4 Testing PCC decay rate figures ---------------------------------------------
# Decay rate = (PCC_end - PCC_start) / test_duration.
# Already expressed per test-day, so comparable across training periods.
# ROI variant divides by training_length: decay per test-day per training-day.
testing_pcc_decay <- snap_mean_pcc_time_merged %>%
  filter(Source == "testing") %>%
  mutate(time_step = as.numeric(time_step)) %>%
  group_by(Configuration, Training.Period, Method, Model, factor_set) %>%
  arrange(time_step) %>%
  summarize(
    start_pcc     = first(mean_pcc),
    end_pcc       = last(mean_pcc),
    test_start    = min(time_step),
    test_duration = max(time_step) - min(time_step),
    decay_rate    = ifelse(test_duration > 0, (end_pcc - start_pcc) / test_duration, NA_real_),
    .groups = "drop"
  ) %>%
  left_join(
    snap_break_points %>%
      mutate(training_length = break_x - 0.5) %>%
      select(Configuration, Training.Period, training_length),
    by = c("Configuration", "Training.Period")
  ) %>%
  mutate(decay_rate_roi = decay_rate / training_length)

for (cfg in c("recursive", "iterative")) {
  p_test_pcc_decay <- ggplot(
    testing_pcc_decay %>% filter(Configuration == cfg),
    aes(x = Method, y = decay_rate, fill = factor_set)
  ) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "black", alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    facet_wrap(~ Training.Period, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = c("dmd_only" = "#7C77B9", "all_factors" = "#DBCBD8", "reduced_factors_vif5" = "#14FFF7")) +
    labs(
      title = paste0("Testing PCC decay rate over time — ", cfg),
      subtitle = "(PCC_end − PCC_start) / test duration; comparable across training periods",
      x = NULL,
      y = "Decay rate (ΔPCC per test day)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank()
    )

  ggsave(file.path(res_fig_dir_train, paste0("merged_testing_pcc_decay_rate_", cfg, ".svg")),
         p_test_pcc_decay, width = 14, height = 10, device = "svg")

  p_test_pcc_decay_roi <- ggplot(
    testing_pcc_decay %>% filter(Configuration == cfg),
    aes(x = Method, y = decay_rate_roi, fill = factor_set)
  ) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "black", alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    facet_wrap(~ Training.Period, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = c("dmd_only" = "#7C77B9", "all_factors" = "#DBCBD8", "reduced_factors_vif5" = "#14FFF7")) +
    labs(
      title = paste0("Testing PCC decay rate (ROI) — ", cfg),
      subtitle = "Decay per test-day per training-day: return on training investment",
      x = NULL,
      y = "Decay ROI (ΔPCC / test day / training DAS)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank()
    )

  ggsave(file.path(res_fig_dir_train, paste0("merged_testing_pcc_decay_rate_roi_", cfg, ".svg")),
         p_test_pcc_decay_roi, width = 14, height = 10, device = "svg")
}

# 12.5 AUC-PCC and useful forecast horizon figures ------------------------------------
# mean_pcc_test  = AUC / test_duration  — PRIMARY; comparable across periods.
# auc_pcc_roi    = AUC / training_length — ROI: yield per training day.
# horizon_rel    = first_crossing_DAS - test_start — removes test-start confound.
# horizon_frac   = horizon_rel / test_duration — fraction of test useful (0-1).

pcc_threshold_high <- 0.5
pcc_threshold_zero <- 0.0
pcc_threshold_low <- 0.25

testing_pcc_ts <- snap_mean_pcc_time_merged %>%
  filter(Source == "testing") %>%
  mutate(time_step = as.numeric(time_step)) %>%
  arrange(Configuration, Training.Period, Method, Model, factor_set, time_step)

forecast_summary <- testing_pcc_ts %>%
  group_by(Configuration, Training.Period, Method, Model, factor_set) %>%
  summarize(
    test_start    = min(time_step),
    test_duration = max(time_step) - min(time_step),
    auc_pcc = {
      ts <- time_step; pcc <- mean_pcc
      sum(diff(ts) * (head(pcc, -1) + tail(pcc, -1)) / 2, na.rm = TRUE)
    },
    horizon_abs_05 = {
      idx <- which(mean_pcc < pcc_threshold_high)
      if (length(idx) == 0) max(time_step) else time_step[min(idx)]
    },
    horizon_abs_0 = {
      idx <- which(mean_pcc < pcc_threshold_zero)
      if (length(idx) == 0) max(time_step) else time_step[min(idx)]
    },
    .groups = "drop"
  ) %>%
  left_join(
    snap_break_points %>%
      mutate(training_length = break_x - 0.5) %>%
      select(Configuration, Training.Period, training_length),
    by = c("Configuration", "Training.Period")
  ) %>%
  mutate(
    mean_pcc_test   = auc_pcc / test_duration,
    auc_pcc_roi     = auc_pcc / training_length,
    horizon_rel_05  = horizon_abs_05 - test_start,
    horizon_rel_0   = horizon_abs_0  - test_start,
    horizon_frac_05 = horizon_rel_05 / test_duration,
    horizon_frac_0  = horizon_rel_0  / test_duration
  )

fill_scale <- scale_fill_manual(
  values = c("dmd_only" = "#7C77B9", "all_factors" = "#DBCBD8", "reduced_factors_vif5" = "#14FFF7")
)

for (cfg in c("recursive", "iterative")) {
  d <- forecast_summary %>% filter(Configuration == cfg)

  # --- PRIMARY: Mean PCC over test period ---
  p_mean_pcc <- ggplot(d, aes(x = Method, y = mean_pcc_test, fill = factor_set)) +
    geom_col(position = position_dodge(0.8), width = 0.75, colour = "black", alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    facet_wrap(~ Training.Period, ncol = 1, scales = "free_y") +
    fill_scale +
    labs(
      title = paste0("Mean testing PCC over test period — ", cfg),
      subtitle = "AUC-PCC / test duration; comparable across training periods",
      x = NULL, y = "Mean PCC"
    ) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom", legend.title = element_blank())

  ggsave(file.path(res_fig_dir_train, paste0("forecast_mean_pcc_test_", cfg, ".svg")),
         p_mean_pcc, width = 14, height = 10, device = "svg")

  # --- ROI: AUC / training_length ---
  p_auc_roi <- ggplot(d, aes(x = Method, y = auc_pcc_roi, fill = factor_set)) +
    geom_col(position = position_dodge(0.8), width = 0.75, colour = "black", alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    facet_wrap(~ Training.Period, ncol = 1, scales = "free_y") +
    fill_scale +
    labs(
      title = paste0("AUC-PCC per training day (ROI) — ", cfg),
      subtitle = "Accuracy yield per training day invested",
      x = NULL, y = "AUC-PCC per training DAS"
    ) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom", legend.title = element_blank())

  ggsave(file.path(res_fig_dir_train, paste0("forecast_auc_pcc_roi_", cfg, ".svg")),
         p_auc_roi, width = 14, height = 10, device = "svg")

  # --- Horizon: days from test start, PCC < 0.5 ---
  p_h05 <- ggplot(d, aes(x = Method, y = horizon_rel_05, fill = factor_set)) +
    geom_col(position = position_dodge(0.8), width = 0.75, colour = "black", alpha = 0.85) +
    facet_wrap(~ Training.Period, ncol = 1, scales = "free_y") +
    fill_scale +
    labs(
      title = paste0("Useful horizon (PCC < ", pcc_threshold_high, "), days from test start — ", cfg),
      subtitle = paste0("Days elapsed from start of testing until PCC drops below ", pcc_threshold_high),
      x = NULL, y = "Days from test start"
    ) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom", legend.title = element_blank())

  ggsave(file.path(res_fig_dir_train, paste0("forecast_horizon_rel_pcc_threshold_high_", cfg, ".svg")),
         p_h05, width = 14, height = 10, device = "svg")

  # --- Horizon: fraction of test period, PCC < 0.5 ---
  p_h05_frac <- ggplot(d, aes(x = Method, y = horizon_frac_05, fill = factor_set)) +
    geom_col(position = position_dodge(0.8), width = 0.75, colour = "black", alpha = 0.85) +
    coord_cartesian(ylim = c(0, 1)) +
    facet_wrap(~ Training.Period, ncol = 1) +
    fill_scale +
    labs(
      title = paste0("Useful horizon fraction (PCC < ", pcc_threshold_high, ") — ", cfg),
      subtitle = paste0("Fraction of test period where PCC remained >= ", pcc_threshold_high),
      x = NULL, y = "Fraction of test period"
    ) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom", legend.title = element_blank())

  ggsave(file.path(res_fig_dir_train, paste0("forecast_horizon_frac_pcc_threshold_high_", cfg, ".svg")),
         p_h05_frac, width = 14, height = 10, device = "svg")

  # --- Horizon: fraction of test period, PCC < 0 ---
  p_h0_frac <- ggplot(d, aes(x = Method, y = horizon_frac_0, fill = factor_set)) +
    geom_col(position = position_dodge(0.8), width = 0.75, colour = "black", alpha = 0.85) +
    coord_cartesian(ylim = c(0, 1)) +
    facet_wrap(~ Training.Period, ncol = 1) +
    fill_scale +
    labs(
      title = paste0("Useful horizon fraction (PCC < ", pcc_threshold_low, ") — ", cfg),
      subtitle = paste0("Fraction of test period where PCC remained >= ", pcc_threshold_low),
      x = NULL, y = "Fraction of test period"
    ) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom", legend.title = element_blank())

  ggsave(file.path(res_fig_dir_train, paste0("forecast_horizon_frac_pcc_threshold_low_", cfg, ".svg")),
         p_h0_frac, width = 14, height = 10, device = "svg")
}

# 12.6 Relative difference: schur-dmd vs standard-dmdc at each time step ---------------
# Both training and testing windows are included so the comparison spans the full
# observed DAS range.
# delta_pcc      = standard_dmdc_pcc - schur_dmd_pcc  (positive = standard-dmdc better)
# log_mse_ratio  = log(schur_dmd_mse / standard_dmdc_mse) (positive = standard-dmdc lower MSE)

rel_diff_pcc_ts <- snap_mean_pcc_time_merged %>%
  filter(Method %in% c("schur-dmd", "standard-dmdc")) %>%
  select(Configuration, Training.Period, Source, time_step, Method, mean_pcc) %>%
  pivot_wider(names_from = Method, values_from = mean_pcc) %>%
  filter(!is.na(`schur-dmd`), !is.na(`standard-dmdc`)) %>%
  mutate(
    delta_pcc    = `standard-dmdc` - `schur-dmd`,
    rel_diff_pcc = delta_pcc / (abs(`schur-dmd`) + 1e-8),
    pct_diff_pcc = rel_diff_pcc * 100
  )

rel_diff_mse_ts <- snap_mean_mse_time_merged %>%
  filter(Method %in% c("schur-dmd", "standard-dmdc")) %>%
  select(Configuration, Training.Period, Source, time_step, Method, mean_mse) %>%
  pivot_wider(names_from = Method, values_from = mean_mse) %>%
  filter(!is.na(`schur-dmd`), !is.na(`standard-dmdc`)) %>%
  mutate(
    log_mse_ratio = log(`schur-dmd` / `standard-dmdc`),
    pct_diff_mse  = (1 - `standard-dmdc` / `schur-dmd`) * 100
  )

for (cfg in c("recursive", "iterative")) {

  # --- PCC absolute difference ---
  p_rel_pcc <- ggplot(
    rel_diff_pcc_ts %>% filter(Configuration == cfg),
    aes(x = time_step, y = delta_pcc, colour = Source, linetype = Source)
  ) +
    red_period_boxes +
    geom_hline(yintercept = 0, linetype = "solid", colour = "black", linewidth = 0.4) +
    geom_vline(
      data = snap_break_points %>% filter(Configuration == cfg),
      aes(xintercept = break_x),
      inherit.aes = FALSE,
      linetype = "dashed", colour = "grey40", linewidth = 0.75
    ) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.0) +
    facet_wrap(~ Training.Period, ncol = 1) +
    scale_x_continuous(breaks = seq(10, 93, by = 5)) +
    scale_colour_manual(values = c("training" = "#E87722", "testing" = "#2171B5")) +
    scale_linetype_manual(values = c("training" = "dashed", "testing" = "solid")) +
    labs(
      title = paste0("PCC difference: standard-dmdc \u2212 schur-dmd \u2014 ", cfg),
      subtitle = "Positive = standard-dmdc achieves higher PCC at that time step",
      x = "Days After Sowing", y = "\u0394PCC  (standard-dmdc \u2212 schur-dmd)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      legend.title = element_blank()
    )

  ggsave(file.path(res_fig_dir_train, paste0("diff_pcc_schurdmd_vs_standarddmdc_", cfg, ".svg")),
         p_rel_pcc, width = 14, height = 10, device = "svg")

  # --- MSE log-ratio ---
  p_rel_mse <- ggplot(
    rel_diff_mse_ts %>% filter(Configuration == cfg),
    aes(x = time_step, y = log_mse_ratio, colour = Source, linetype = Source)
  ) +
    red_period_boxes +
    geom_hline(yintercept = 0, linetype = "solid", colour = "black", linewidth = 0.4) +
    geom_vline(
      data = snap_break_points %>% filter(Configuration == cfg),
      aes(xintercept = break_x),
      inherit.aes = FALSE,
      linetype = "dashed", colour = "grey40", linewidth = 0.75
    ) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.0) +
    facet_wrap(~ Training.Period, ncol = 1) +
    scale_x_continuous(breaks = seq(10, 93, by = 5)) +
    scale_colour_manual(values = c("training" = "#E87722", "testing" = "#2171B5")) +
    scale_linetype_manual(values = c("training" = "dashed", "testing" = "solid")) +
    labs(
      title = paste0("MSE log-ratio: log(MSE_schur-dmd / MSE_standard-dmdc) \u2014 ", cfg),
      subtitle = "Positive = standard-dmdc achieves lower MSE at that time step",
      x = "Days After Sowing", y = "log(MSE_schur-dmd / MSE_standard-dmdc)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      legend.title = element_blank()
    )

  ggsave(file.path(res_fig_dir_train, paste0("diff_mse_schurdmd_vs_standarddmdc_", cfg, ".svg")),
         p_rel_mse, width = 14, height = 10, device = "svg")

  # --- PCC relative difference (%) ---
  p_pct_pcc <- ggplot(
    rel_diff_pcc_ts %>% filter(Configuration == cfg),
    aes(x = time_step, y = pct_diff_pcc, colour = Source, linetype = Source)
  ) +
    red_period_boxes +
    geom_hline(yintercept = 0, linetype = "solid", colour = "black", linewidth = 0.4) +
    geom_vline(
      data = snap_break_points %>% filter(Configuration == cfg),
      aes(xintercept = break_x),
      inherit.aes = FALSE,
      linetype = "dashed", colour = "grey40", linewidth = 0.75
    ) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.0) +
    facet_wrap(~ Training.Period, ncol = 1, scales = "free_y") +
    scale_x_continuous(breaks = seq(10, 93, by = 5)) +
    scale_colour_manual(values = c("training" = "#E87722", "testing" = "#2171B5")) +
    scale_linetype_manual(values = c("training" = "dashed", "testing" = "solid")) +
    labs(
      title = paste0("PCC relative difference (%) \u2014 ", cfg),
      subtitle = "(standard-dmdc \u2212 schur-dmd) / |schur-dmd| \u00d7 100; positive = standard-dmdc better",
      x = "Days After Sowing", y = "Relative \u0394PCC (%)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      legend.title = element_blank()
    )

  ggsave(file.path(res_fig_dir_train, paste0("pct_diff_pcc_schurdmd_vs_standarddmdc_", cfg, ".svg")),
         p_pct_pcc, width = 14, height = 10, device = "svg")

  # --- MSE relative reduction (%) ---
  p_pct_mse <- ggplot(
    rel_diff_mse_ts %>% filter(Configuration == cfg),
    aes(x = time_step, y = pct_diff_mse, colour = Source, linetype = Source)
  ) +
    red_period_boxes +
    geom_hline(yintercept = 0, linetype = "solid", colour = "black", linewidth = 0.4) +
    geom_vline(
      data = snap_break_points %>% filter(Configuration == cfg),
      aes(xintercept = break_x),
      inherit.aes = FALSE,
      linetype = "dashed", colour = "grey40", linewidth = 0.75
    ) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.0) +
    facet_wrap(~ Training.Period, ncol = 1, scales = "free_y") +
    scale_x_continuous(breaks = seq(10, 93, by = 5)) +
    scale_colour_manual(values = c("training" = "#E87722", "testing" = "#2171B5")) +
    scale_linetype_manual(values = c("training" = "dashed", "testing" = "solid")) +
    labs(
      title = paste0("MSE reduction (%) \u2014 ", cfg),
      subtitle = "(1 \u2212 MSE_standard-dmdc / MSE_schur-dmd) \u00d7 100; positive = standard-dmdc lower MSE",
      x = "Days After Sowing", y = "MSE reduction (%)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      legend.title = element_blank()
    )

  ggsave(file.path(res_fig_dir_train, paste0("pct_diff_mse_schurdmd_vs_standarddmdc_", cfg, ".svg")),
         p_pct_mse, width = 14, height = 10, device = "svg")
}


# === Overall snapshot accuracy (recursive, testing) ===
# # A tibble: 8 × 6
#   Method        factor_set           mean_pcc median_pcc sd_pcc mean_mse
#   <chr>         <chr>                   <dbl>      <dbl>  <dbl>    <dbl>
# 1 schur-dmdc    reduced_factors_vif5    0.315      0.316  0.312  4.13e 2
# 2 schur-dmdc    all_factors             0.313      0.276  0.298  4.14e 2
# 3 standard-dmdc all_factors             0.313      0.278  0.296  4.14e 2
# 4 standard-dmdc reduced_factors_vif5    0.295      0.293  0.31   4.12e 2
# 5 schur-dmd     dmd_only                0.255      0.202  0.352  1.74e 8
# 6 direct-dmdc   all_factors             0.155      0.112  0.313  2.85e13
# 7 direct-dmdc   reduced_factors_vif5    0.096      0.07   0.3    1.43e43
# 8 direct-dmd    dmd_only                0.059      0.06   0.319  6.02e52
# 
# === By Training.Period (recursive, testing) ===
# # A tibble: 24 × 5
#    Method        factor_set           Training.Period mean_pcc mean_mse
#    <chr>         <chr>                <chr>              <dbl>    <dbl>
#  1 schur-dmdc    reduced_factors_vif5 post_stress_1      0.38   1.21e 1
#  2 standard-dmdc reduced_factors_vif5 post_stress_1      0.379  1.21e 1
#  3 standard-dmdc all_factors          post_stress_1      0.344  1.22e 1
#  4 schur-dmdc    all_factors          post_stress_1      0.341  1.22e 1
#  5 schur-dmd     dmd_only             post_stress_1      0.174  8.71e 2
#  6 direct-dmdc   all_factors          post_stress_1      0.099  8.56e13
#  7 direct-dmdc   reduced_factors_vif5 post_stress_1      0.02   4.29e43
#  8 direct-dmd    dmd_only             post_stress_1     -0.009  4.48e40
#  9 direct-dmdc   all_factors          pre_stress_1       0.266  8.77e 2
# 10 standard-dmdc all_factors          pre_stress_1       0.239  8.84e 2
# 11 schur-dmdc    all_factors          pre_stress_1       0.236  8.84e 2
# 12 schur-dmd     dmd_only             pre_stress_1       0.233  3.75e 8
# 13 schur-dmdc    reduced_factors_vif5 pre_stress_1       0.219  8.83e 2
# 14 standard-dmdc reduced_factors_vif5 pre_stress_1       0.18   8.81e 2
# 15 direct-dmdc   reduced_factors_vif5 pre_stress_1       0.09   2.09e23
# 16 direct-dmd    dmd_only             pre_stress_1       0.039  1.30e53
# 17 schur-dmdc    all_factors          pre_stress_2       0.441  1.31e 0
# 18 schur-dmd     dmd_only             pre_stress_2       0.437  1.48e 0
# 19 standard-dmdc all_factors          pre_stress_2       0.43   1.32e 0
# 20 schur-dmdc    reduced_factors_vif5 pre_stress_2       0.427  1.31e 0
# 21 standard-dmdc reduced_factors_vif5 pre_stress_2       0.419  1.31e 0
# 22 direct-dmdc   reduced_factors_vif5 pre_stress_2       0.232  5.22e 0
# 23 direct-dmd    dmd_only             pre_stress_2       0.213  2.09e 0
# 24 direct-dmdc   all_factors          pre_stress_2      -0.007  4.13e 8
# 
# === Mean PCC per time_step — top methods (recursive, testing) ===


# === Overall snapshot accuracy (recursive, testing, focus methods) ===
# # A tibble: 4 × 6
#   Method        factor_set           mean_pcc median_pcc sd_pcc mean_mse
#   <chr>         <chr>                   <dbl>      <dbl>  <dbl>    <dbl>
# 1 standard-dmdc reduced_factors_vif5    0.295      0.293  0.31   4.12e 2
# 2 schur-dmd     dmd_only                0.255      0.202  0.352  1.74e 8
# 3 direct-dmdc   reduced_factors_vif5    0.096      0.07   0.3    1.43e43
# 4 direct-dmd    dmd_only                0.059      0.06   0.319  6.02e52

# # Groups:   Method, factor_set [4]
#   Configuration Method        factor_set           PCC.mean MSE.mean
#   <fct>         <fct>         <chr>                   <dbl>    <dbl>
# 1 recursive     direct-dmd    dmd_only               0.0586  6.02e52
# 2 recursive     schur-dmd     dmd_only               0.255   1.74e 8
# 3 recursive     direct-dmdc   reduced_factors_vif5   0.0957  1.43e43
# 4 recursive     standard-dmdc reduced_factors_vif5   0.295   4.12e 2
# 5 iterative     direct-dmd    dmd_only               0.0934  1.91e 4
# 6 iterative     schur-dmd     dmd_only               0.386   3.80e 2
# 7 iterative     direct-dmdc   reduced_factors_vif5   0.127   1.15e 3
# 8 iterative     standard-dmdc reduced_factors_vif5   0.299   3.90e 2
# 
# === By Training.Period ===
# # A tibble: 12 × 5
#    Method        factor_set           Training.Period mean_pcc mean_mse
#    <chr>         <chr>                <chr>              <dbl>    <dbl>
#  1 standard-dmdc reduced_factors_vif5 post_stress_1      0.379  1.21e 1
#  2 schur-dmd     dmd_only             post_stress_1      0.174  8.71e 2
#  3 direct-dmdc   reduced_factors_vif5 post_stress_1      0.02   4.29e43
#  4 direct-dmd    dmd_only             post_stress_1     -0.009  4.48e40
#  5 schur-dmd     dmd_only             pre_stress_1       0.233  3.75e 8
#  6 standard-dmdc reduced_factors_vif5 pre_stress_1       0.18   8.81e 2
#  7 direct-dmdc   reduced_factors_vif5 pre_stress_1       0.09   2.09e23
#  8 direct-dmd    dmd_only             pre_stress_1       0.039  1.30e53
#  9 schur-dmd     dmd_only             pre_stress_2       0.437  1.48e 0
# 10 standard-dmdc reduced_factors_vif5 pre_stress_2       0.419  1.31e 0
# 11 direct-dmdc   reduced_factors_vif5 pre_stress_2       0.232  5.22e 0
# 12 direct-dmd    dmd_only             pre_stress_2       0.213  2.09e 0
# 
# === PCC trajectory (mean across traits/genotypes) per time step ===
# 
# === PCC start / end / mean per method x training period ===
# # A tibble: 12 × 11
#    Method        factor_set           Training.Period test_start test_end test_duration pcc_start pcc_end pcc_mean   decay frac_positive
#    <chr>         <chr>                <chr>                <dbl>    <dbl>         <dbl>     <dbl>   <dbl>    <dbl>   <dbl>         <dbl>
#  1 standard-dmdc reduced_factors_vif5 post_stress_1           39       92            53     0.937   0.164    0.379 -0.0146          1   
#  2 schur-dmd     dmd_only             post_stress_1           39       92            53     0.938  -0.104    0.174 -0.0197          0.44
#  3 direct-dmdc   reduced_factors_vif5 post_stress_1           39       92            53     0.703   0.175    0.02  -0.01            0.48
#  4 direct-dmd    dmd_only             post_stress_1           39       92            53     0.668   0.01    -0.009 -0.0124          0.39
#  5 schur-dmd     dmd_only             pre_stress_1            18       92            74     0.961   0.195    0.233 -0.0104          1   
#  6 standard-dmdc reduced_factors_vif5 pre_stress_1            18       92            74     0.902  -0.1      0.18  -0.0135          0.92
#  7 direct-dmdc   reduced_factors_vif5 pre_stress_1            18       92            74     0.897  -0.03     0.09  -0.0125          0.59
#  8 direct-dmd    dmd_only             pre_stress_1            18       92            74     0.753   0.025    0.039 -0.0098          0.55
#  9 schur-dmd     dmd_only             pre_stress_2            60       92            32     0.886   0.084    0.437 -0.0251          1   
# 10 standard-dmdc reduced_factors_vif5 pre_stress_2            60       92            32     0.844   0.156    0.419 -0.0215          1   
# 11 direct-dmdc   reduced_factors_vif5 pre_stress_2            60       92            32     0.87    0.001    0.232 -0.0272          0.94
# 12 direct-dmd    dmd_only             pre_stress_2            60       92            32     0.909  -0.052    0.213 -0.03            0.82


# \subsubsection*{Materials}
# 
# \textbf{Dataset} --- DROMAMED greenhouse experiment (2023). Plants of multiple maize genotypes were grown in a controlled greenhouse and imaged repeatedly from DAS (days after sowing) 9 to 93. For each plant, ten morphological traits were measured at each time point (leaf area, perimeter, compactness, colour channels RGB1--6, SOL). Two photosynthesis traits (PSII, Fv/Fm) were also collected, but not included due to low numbers of uneven time points. Concurrently, environmental sensors recorded temperature, humidity, and light intensity every minute, and soil sensors recorded soil temperature and soil moisture. Two outlier genotypes (\texttt{Lo82}, \texttt{EP2020-32}) and two faulty containers were excluded before analysis.
# 
# \subsubsection*{Environmental control matrix}
# 
# Raw sensor readings were aggregated to daily summaries (mean, min, max, etc.) and derived quantities (vapour pressure deficit, daily light integral, growing degree days, cumulative GDD). Multicollinearity among these variables was quantified using Variance Inflation Factors (VIF), and an iterative selection step reduced the set to a smaller, low-collinearity subset ($\text{VIF} < 5$). All control variables were scaled to $[0,1]$ using min-max normalisation.
# 
# \subsubsection*{Phenotype array}
# 
# Missing observations at a small number of DAS were imputed by natural-spline interpolation per plant. Trait values were then averaged across plants and reshaped into a 3-dimensional array ($(\text{trait} \times \text{DAS} \times \text{genotype})$).
# 
# \subsubsection*{Methods}
# 
# The core question is: how well can a linear dynamical model, fitted only on early growth, forecast plant traits in later, unseen time steps?
# 
# \subsubsection*{DMD / DMDc framework}
# 
# Dynamic Mode Decomposition with control (DMDc) treats the phenotype array as a linear dynamical system:
# \[X_{t+1} \approx A X_t + B u_t\]
# 
# where (X$_t$) is the trait matrix at time (t) and (y$_t$) is the environmental control vector. The matrices (A) (autonomous dynamics) and (B) (environmental response) are estimated from training data alone. Five algorithmic variants were compared:
# 
# 
# \subsubsection*{Train/test splits}
# 
# Three training cutoff points were used, each capturing a different amount of stress history:
# \begin{itemize}
# \item \texttt{pre-stress 1}: train up to DAS 17 (before the first stress episode), test DAS 18--92 (74 days)
# \item \texttt{post-stress 1}: train up to DAS 38 (after the first stress), test DAS 39--92 (53 days)
# \item \texttt{pre-stress 2}: train up to DAS 59 (before the second stress), test DAS 60--92 (32 days)
# \end{itemize}
# 
# Predictions were generated iteratively (each predicted state fed back as input for the next step), which is the hardest forecasting regime.
# 
# \subsubsection*{Evaluation metrics}
# 
# Pearson Correlation Coefficient (PCC) and Mean Squared Error (MSE) between predicted and observed trait values, computed both as a snapshot (all traits, all genotypes at each time step) and averaged over the entire test period.
# 
# \subsubsection*{Results}
# 
# \begin{itemize}
# \item \texttt{standard-dmdc} with the reduced VIF-filtered factor set was the most reliable overall (mean test PCC ($\approx 0.295$), maintaining positive correlations at 100% of test time steps across all three training splits.
# \item \texttt{schur-dmd} (no control inputs) performed comparably on shorter horizons (\texttt{pre-stress 2}: mean PCC 0.437 vs. 0.419 for \texttt{standard-dmdc}) but degraded more severely over long horizons—when trained before stress period 1 it eventually produced negative PCC at DAS 92, reflecting the absence of any environmental forcing to anchor the long-range forecast.
# \item \texttt{direct-dmdc} and \texttt{direct-dmd} performed poorly, with MSE values many orders of magnitude larger than the other methods, indicating numerical instability in the direct regression approach.
# \item PCC decays consistently over the test horizon for all methods, roughly linearly. Decay is fastest for \texttt{schur-dmd} ($\approx -0.02$ PCC/day) and slowest for \texttt{standard-dmdc} ($\approx -0.015$) PCC/day). Both start near PCC ($\approx 0.90\text{--}0.96$) at the first test time step.
# \item Within stress sub-windows, \texttt{schur-dmd} outperforms \texttt{standard-dmdc} during the first stress episode (mean PCC 0.54 vs. 0.42 for \texttt{pre-stress 1}) but falls apart during the second stress episode when trained only up to DAS 38 (mean PCC -0.05 vs. 0.22), because without a control input term the model has no mechanism to respond to renewed environmental stress.
# \end{itemize}
# 
# In the recursive prediction configuration, where each predicted state is fed back as input for the next time step, all four methods exhibited modest and highly variable accuracy. Considering snapshot PCC (which averages over traits and genotypes at each test time point), \texttt{standard-dmdc} with VIF-filtered inputs was the most reliable overall ($\text{mean PCC}=0.295$, $\text{SD}=0.310$), followed by \texttt{schur-dmd} without control inputs ($\text{mean PCC}=0.255$, $\text{SD}=0.352$); the SD values, which are comparable in magnitude to the means themselves, indicate that predictive accuracy fluctuates considerably across time steps and traits, with some time points predicted well and others poorly. \texttt{direct-dmdc} ($\text{mean PCC}=0.096$), ($\text{SD}=0.300$) and \texttt{direct-dmd} ($\text{mean PCC}=0.059$), ($\text{SD}=0.319$) were substantially weaker and additionally produced very large MSE values (means of $1.43\times 10^{43}$) and ($6.02\times 10^{52}$) respectively), reflecting accumulating numerical instability under recursive error propagation. Performance varied markedly across training periods: \texttt{standard-dmdc} was strongest when trained through \texttt{post-stress 1} (snapshot mean PCC = 0.379, SD = 0.296), whereas \texttt{schur-dmd} peaked for the shortest horizon \texttt{pre-stress 2} (0.437, SD = 0.323) but degraded more severely over longer horizons. The longitudinal PCC results (which measure correlation per individual trait at each time step) paint a starker picture: all four methods had near-zero or negative mean longitudinal PCC in recursive mode, with \texttt{standard-dmdc} the least affected (mean = -0.026, SD = 0.417) and \texttt{schur-dmd} the worst (mean = -0.090, SD = 0.630); the substantially larger SDs in the longitudinal versus snapshot setting reflect the fact that individual traits can be predicted in opposite directions at some time points, an effect that partially cancels when traits are pooled in the snapshot metric. Taken together, these results indicate that recursive forecasting is fundamentally challenging with linear DMD-based models, and that incorporating environmental control inputs—particularly a reduced, low-collinearity set—provides a meaningful but modest stabilising benefit.