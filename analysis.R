# EP2020-32 and Lo82 need be removed because the plants are not homogeneous. 

# Please remove data from container 20 and 47 since their data are not usable.

# for traits “Area_mm”, “Perimeter_mm”, you can sum these two parts. But for
# the other traits (Compactness, RGB….), you can do average of these two parts.

# ---------------------------------------------------------------------------
# This script evaluates the accuracy of DMDc-based predictions of phenotypes
# in held-out time points for the IPK DROMOAMED phenomic dataset.
# --------------------------------------------------------------------------- 

# -- Helper functions -----------------------------------------------------------------------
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
# --------------------------------------------------------------------------- 


library("tidyverse")
source("dynamicGP/R/tools/genotype_names.R")
devtools::load_all("dynamicGP")
base_dir <- "Dynamic_Mode_Decomposition_Project/DMDc/DROMAMED"
fig_dir <- file.path(base_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

start_date <- as.Date("8/2/2023", format = "%m/%d/%Y")
start_DAS <- 9

end_date <- as.Date("10/25/2023", format = "%m/%d/%Y")
end_DAS <- 93

date_df <- data.frame(
  Date = seq.Date(start_date, end_date, by = "days"),
  DAS = seq(start_DAS, end_DAS, by = 1)
)


# air and light parameters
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
    DateTime = Date,
    Time = hms::as_hms(Date),
    Date = as.Date(Date, format = "%d.%m.%Y"),
    DAS = as.integer(Date - start_date) + start_DAS,
    Light_Intensity = if_else(
      Light_Intensity > 40000,
      NA_real_,
      Light_Intensity
    ),
    Light_Intensity = if_else(
      Light_Intensity < 0,
      0,
      Light_Intensity
    )    
  ) %>%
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


# collect all environmental data into a single dataframe for easier analysis and visualization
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

# ICA of environmental control inputs -----------------------------------------------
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


# -- Phenotypic and photosynthetic parameters -----------------------------------------------------------------------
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

phenotypes_raw_impute <- impute_plant_phenotypes(
  phenotypes_raw_impute,
  genotypes = "H110",
  das_to_impute = c(48, 54, 56),
  trait_cols = c("AREA_MM", "PERIMETER_MM", "COMPACTNESS", "SOL", "RGB1", "RGB2", "RGB3", "RGB4", "RGB5", "RGB6")
)

phenotypes_raw_impute <- impute_plant_phenotypes(
  phenotypes_raw_impute,
  genotypes = unique(phenotypes_raw_impute$Lines),
  das_to_impute = c(20, 53, 62),
  trait_cols = c("AREA_MM", "PERIMETER_MM", "COMPACTNESS", "SOL", "RGB1", "RGB2", "RGB3", "RGB4", "RGB5", "RGB6")
)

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

# Reshape the imputed phenotype data into a 3D array: trait x DAS x genotype.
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

# saveRDS(phenotypes_array, file.path(base_dir, "Phenotypes", "phenotype_array_imputed_gaps.rds"))

plot_trajectories(phenotypes_array, plots_dir = file.path(fig_dir, "phenotype_trajectories_imputed_gaps"), save_plots = TRUE,width = 12, height = 8)
trajectory_props <- trajectory_properties(phenotypes_array, plots_dir = file.path(fig_dir, "trajectory_properties_imputed_gaps"))

# Train/test split for method comparison ------------------------------------------------
# Train on the first 41 time points, test on the last 41 time points.
# Phenotypes are scaled with z-score normalisation for X and min-max normalisation for controls.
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

Y_control_input <- readRDS(file.path(base_dir, "Environment", "environmental_control_input_matrix.rds"))

# Normalize control inputs before the split so the same scaling applies to the
# full predictor matrix used in the current analysis.
Y_control_input <- normalize_rows_minmax(Y_control_input)

# The model comparison is run on a fixed train/test split; the test period is the final
# part of the time series after the first n_train DAS.
total_time <- dim(phenotypes_array)[2]
DAS_labels <- dimnames(phenotypes_array)[[2]]

stress_1_DAS   <- 17
recovery_1_DAS <- 38
stress_2_DAS   <- 59

DAS_idx <- c(
  stress_1   = 17,
  recovery_1 = 38,
  stress_2   = 59
)

tag <- "all_factors"
for (i in DAS_idx) {
  # This line can be used for debugging the current DAS breakpoint selection.
  which(DAS_labels == i)

  # Use the first n_train time points for model fitting and the remainder for testing.
  n_train <- 50L
  n_test <- total_time - n_train
  if (total_time < n_train + n_test) {
    stop(paste0("Not enough time points for a ", n_train, "/", n_test, " train/test split: found ", total_time))
  }
  train_cols <- seq_len(n_train)
  test_cols <- seq.int(total_time - n_test + 1L, total_time)
  X_train <- phenotypes_array[, train_cols, , drop = FALSE]
  X_test  <- phenotypes_array[, test_cols, ,  drop = FALSE]
  Y_train <- Y_control_input[,  train_cols,   drop = FALSE]
  Y_test  <- Y_control_input[,  test_cols,    drop = FALSE]

  # Define a set of model configurations to compare in the current train/test split.
  # Each spec controls whether the model uses environmental control inputs.
  model_specs <- list(
    list(name = "direct-dmd",    method = "direct",        use_control = FALSE, dir = file.path("direct-dmd",    tag, paste0("tp.tr=", n_train, "_tp.ts=", n_test))),
    list(name = "direct-dmdc",   method = "direct",        use_control = TRUE,  dir = file.path("direct-dmdc",   tag, paste0("tp.tr=", n_train, "_tp.ts=", n_test))),
    list(name = "schur-dmd",     method = "schur-dmd",     use_control = FALSE, dir = file.path("schur-dmd",     tag, paste0("tp.tr=", n_train, "_tp.ts=", n_test))),
    list(name = "standard-dmdc", method = "standard-dmdc", use_control = TRUE,  dir = file.path("standard-dmdc", tag, paste0("tp.tr=", n_train, "_tp.ts=", n_test))),
    list(name = "schur-dmdc",    method = "schur-dmdc",    use_control = TRUE,  dir = file.path("schur-dmdc",    tag, paste0("tp.tr=", n_train, "_tp.ts=", n_test)))
  )

  # Initialize the cumulative results data frame for this scenario.
  res_full <- data.frame()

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
    X_pred_multi <- reconstruction$X_pred_arr[, -1, , drop = FALSE]
    X_pred_one   <- reconstruction$X_pred_1step_arr[, -1, , drop = FALSE]

    # Evaluate the multi-step and iterative reconstruction accuracy using compare_arrays.
    # Results include trait/genotype RV, Mantel correlations, and time-point prediction metrics.
    res_re <- compare_arrays(
      X_test_norm,
      X_pred_multi,
      rv_by_trait = TRUE,
      rv_by_geno = TRUE,
      mantel_by_trait = TRUE,
      mantel_by_geno = TRUE,
      tp_by_geno = TRUE,
      save_plots = TRUE,
      plots_dir = file.path(base_method_dir, "comparison")
    )

    res_it <- compare_arrays(
      X_test_norm,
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
    res_loop <- bind_rows(
        res_re$snapshot %>% mutate(Configuration = "recursive"),
        res_it$snapshot %>% mutate(Configuration = "iterative")
      ) %>%
      mutate(
        Method = spec$name,
        tp.tr = n_train,
        tp.ts = n_test
      )
    
    res_full <- bind_rows(res_full, res_loop)
  }

  # Persist the combined evaluation results for the current stress/recovery scenario.
  write.csv(res_full, file.path(base_dir, "Results", paste0("model_comparison_results_DAS_", names(DAS_idx)[i], "_", tag, ".csv")), row.names = FALSE)
}





