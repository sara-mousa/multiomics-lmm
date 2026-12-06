###########################################################################
#PART-03: LONGITUDINAL LMM & EXPLORATORY FACTOR ANALYSIS (SELECTED FACTORS)
###########################################################################
#Load required packages 
library(MOFA2)
library(tidyverse)
library(lmerTest)
library(emmeans)
###########################################################################
#Load MOFA model and metadata
mofa_model <- readRDS("03-results/mofa_model_with_metadata.rds")
metadata <- samples_metadata(mofa_model)

#Create output directory 
dir.create("03-results/lmm_plots", showWarnings = FALSE, recursive = TRUE)
###########################################################################
#Visualize factors by diagnosis
p_violins <- plot_factor(mofa_model,
            factors = c(4, 5, 6, 10, 11),
            color_by = "diagnosis",
            group_by = "diagnosis",
            add_violin = TRUE,
            add_boxplot = TRUE,
            dot_size = 1)

print(p_violins)

ggsave("03-results/lmm_plots/factors_by_diagnosis.png",
       plot = p_violins, width = 9, height = 5, dpi = 300)

###########################################################################
#DATA PREPARATION & MERGING FOR LONGITUDINAL MODELING
###########################################################################
#Extract all latent factor (Dimensions: Samples x Factors)
latent_factors <- get_factors(mofa_model, factors = "all")[[1]]

#Build a data frame combining metadata and top factors
MOFA_trained_df <- metadata %>%
  dplyr::mutate(
    Factor4  = latent_factors[sample, "Factor4"],
    Factor5  = latent_factors[sample, "Factor5"],
    Factor6  = latent_factors[sample, "Factor6"],
    Factor10 = latent_factors[sample, "Factor10"],
    Factor11 = latent_factors[sample, "Factor11"]
  ) %>%
  tidyr::drop_na(Factor4, Factor5, Factor6, Factor10, Factor11)

###########################################################################
#FITTING LINEAR MIXED-EFFECTS MODELS (LMMs)
###########################################################################
#Fit LMM for each factor
lmm_fit_4  <- lmer(Factor4  ~ week_num * diagnosis + (1 | subject_ID), data = MOFA_trained_df)
lmm_fit_5  <- lmer(Factor5  ~ week_num * diagnosis + (1 | subject_ID), data = MOFA_trained_df)
lmm_fit_6  <- lmer(Factor6  ~ week_num * diagnosis + (1 | subject_ID), data = MOFA_trained_df)
lmm_fit_10 <- lmer(Factor10 ~ week_num * diagnosis + (1 | subject_ID), data = MOFA_trained_df)
lmm_fit_11 <- lmer(Factor11 ~ week_num * diagnosis + (1 | subject_ID), data = MOFA_trained_df)

#Run ANOVA and store results in a list
anova_list <- list(
  Factor4  = anova(lmm_fit_4),
  Factor5  = anova(lmm_fit_5),
  Factor6  = anova(lmm_fit_6),
  Factor10 = anova(lmm_fit_10),
  Factor11 = anova(lmm_fit_11)
)

print(anova_list)

#Combine anova results and apply BH-FDR
combined_fdr <- bind_rows(
  lapply(anova_list, function(tbl) {
    as.data.frame(tbl) %>% rownames_to_column(var = "term")
  }),
  .id = "Factor"
) %>%
  group_by(term) %>%
  mutate(FDR = p.adjust(`Pr(>F)`, method = "BH")) %>%
  ungroup() %>%
  arrange(term, FDR)

print(combined_fdr, n = 15)

write_csv(combined_fdr, "03-results/lmm_anova_fdr_results.csv")

#Run post-hoc tests and results comparison
#Factors 4 & 10 show significant interaction (Compare slopes over time within each model)
#ONLY for factors with FDR < 0.05 in 'week_num:diagnosis'
emtrends(lmm_fit_4, pairwise ~ diagnosis, var = "week_num")
emtrends(lmm_fit_10, pairwise ~ diagnosis, var = "week_num")

#Factors 5, 6, & 11 show no significant interaction (Compare overall group means)
emmeans(lmm_fit_5,  pairwise ~ diagnosis)
emmeans(lmm_fit_6,  pairwise ~ diagnosis)
emmeans(lmm_fit_11, pairwise ~ diagnosis)

###########################################################################
#VISUALIZATIONS
###########################################################################
##1-LMM-PREDICTED LONGITUDINAL TREND VISUALIZATION

#Create a list containing all lmm models
lmm_list <- list(
  Factor4  = lmm_fit_4,
  Factor5  = lmm_fit_5,
  Factor6  = lmm_fit_6,
  Factor10 = lmm_fit_10,
  Factor11 = lmm_fit_11
)

week_grid <- list(week_num = seq(0, max(MOFA_trained_df$week_num), by = 1))

#Loop over each lmm model to plot and save each factor trend
for (factor_name in names(lmm_list)) {
  p <- emmip(lmm_list[[factor_name]], diagnosis ~ week_num, at = week_grid, CIs = TRUE, plotit = FALSE) %>%
    ggplot(aes(x = week_num, y = yvar, color = diagnosis, fill = diagnosis)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = LCL, ymax = UCL), alpha = 0.2, color = NA) +
    labs(title = paste("LMM Trend:", factor_name), x = "Weeks", y = paste("Predicted", factor_name, "Score")) +
    theme_minimal()
  
  print(p)
  ggsave(paste0("03-results/lmm_plots/", tolower(factor_name), "_trend.png"), plot = p, width = 7, height = 5, dpi = 300)
}

###########################################################################
##2-TOP DRIVING FEATURES: PLOTS (FACTORS 4 & 10) & EXPORT CSV (ALL 5 FACTORS)

#Loop to plot and save Top 10 Weights for Factors 4 & 10 across all layers
layers <- c("metabolomics", "metagenomics", "metatranscriptomics")

for (fac in c(4, 10)) {
  for (l in layers) {
    p_w <- plot_top_weights(mofa_model, view = l, factor = fac, nfeatures = 10) +
      scale_x_discrete(labels = function(x) str_wrap(gsub("\\|g__", "\ng__", gsub(paste0("_", l, "$"), "", x)), width = 48)) +
      ggtitle(paste0("Factor ", fac, ": ", str_to_title(l)))
    
    print(p_w)
    ggsave(paste0("03-results/lmm_plots/factor", fac, "_weights_", l, ".png"), plot = p_w, width = 9, height = 6.5, dpi = 300)
  }
}

#Extract and Save Top 10 Features per layer for All Significant Factors
significant_factors_top_features <- get_weights(
  mofa_model,
  factors = c(4, 5, 6, 10, 11),
  scale = TRUE,
  as.data.frame = TRUE
) %>%
  group_by(factor, view) %>%
  slice_max(order_by = abs(value), n = 10) %>%
  arrange(factor, view, desc(abs(value))) %>%
  ungroup()

print(significant_factors_top_features, n = 50)
write_csv(significant_factors_top_features, "03-results/significant_factors_top_features.csv")
###########################################################################
