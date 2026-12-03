# ==============================================================================
# 01_seed_data_analyses.R  -  Seed production: models and figures
#
# Paper:   Torres A, Chen W-L, Hille Ris Lambers J, Waters S (2026).
#          Experimental flowering order shapes priority effects in
#          plant-pollinator interactions. Oikos, e12587.
#          https://doi.org/10.1002/oik.12587
#
# Sections
#   1  Seed number: negative binomial (NB2) GLMs, one per species
#   2  Seed weight: Tweedie GLMs (log link), one per species
#   3  Figure 3 (A-D)
#   4  Effect sizes
#   5  Model summary tables (xlsx)
#   Fixed effects: flowering order + round; no random effects (flowers were
#   pooled across plants and plant identity was not recorded).
#   Reference level: "Early flowering".
#
# Input:   seeds/data_clean/seed_data.csv  (from seeds/code/00_seed_data_clean.R)
# Output:  seeds/figures/Figure3.jpg
#          seeds/outputs/effect_sizes_seed.csv
#          seeds/outputs/Model_summary_seed.xlsx
# ==============================================================================

####  LIBRARIES  ###############################################################

library(tidyverse)
library(glmmTMB)
library(emmeans)
library(ggpubr)
library(hrbrthemes)
library(DHARMa)
library(broom.mixed)
library(openxlsx)
library(ggsignif)
library(here)

# Ensure output folders exist
dir.create(here("seeds", "figures"), showWarnings = FALSE)
dir.create(here("seeds", "outputs"), showWarnings = FALSE)

####  SHARED AESTHETICS  #######################################################

# Treatment colors - same palette as the bee foraging script, so figures are
# visually consistent across the paper.
treat_colors <- c(
  "cam_first" = "#5E3C99",
  "hyp_first" = "#FDAE61",
  "simult"    = "#7F7F7F"
)

# flowering_order -> treatment color mapping is species-specific, since
# "Early flowering" means cam_first for Campanula but hyp_first for
# Hypochaeris (mirrors arrival_colors_camp/hypo in the bee foraging script).
flowering_colors_camp <- c(
  "Early flowering"        = treat_colors[["cam_first"]],
  "Simultaneous flowering" = treat_colors[["simult"]],
  "Late flowering"         = treat_colors[["hyp_first"]]
)

flowering_colors_hypo <- c(
  "Early flowering"        = treat_colors[["hyp_first"]],
  "Simultaneous flowering" = treat_colors[["simult"]],
  "Late flowering"         = treat_colors[["cam_first"]]
)

base_theme <- theme_ipsum(base_size = 13) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line  = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.3),
    axis.text  = element_text(color = "black")
  )

x_labels <- c(
  "Early flowering"        = "Early\nflowering",
  "Simultaneous flowering" = "Simultaneous\nflowering",
  "Late flowering"         = "Late\nflowering"
)

####  LOAD DATA  ###############################################################

seed_data_clean <- read.csv(here("seeds", "data_clean", "seed_data.csv")) |>
  mutate(
    species         = factor(species),
    treatment       = factor(treatment, levels = c("cam_first", "simult", "hyp_first")),
    flowering_order = factor(flowering_order,
                             levels = c("Early flowering","Simultaneous flowering","Late flowering")),
    round           = as.factor(round)
  )

# Species subsets
camp_data <- seed_data_clean |> filter(species == "Campanula rotundifolia")
hypo_data <- seed_data_clean |> filter(species == "Hypochaeris radicata")

####  1 | SEED NUMBER (NB2 GLM)  #############################################
# NB2 chosen for integer count data with overdispersion.
# Fixed effects: flowering_order, round
# No random effect: one observation per plant x round combination
# Reference level: "Early flowering" (default factor order, see LOAD DATA)

model_camp_num <- glmmTMB(
  seed_number ~ flowering_order + round,
  family = nbinom2(),
  data   = camp_data |> filter(!is.na(seed_number) & is.finite(seed_number))
)
summary(model_camp_num)

model_hypo_num <- glmmTMB(
  seed_number ~ flowering_order + round,
  family = nbinom2(),
  data   = hypo_data |> filter(!is.na(seed_number) & is.finite(seed_number))
)
summary(model_hypo_num)

# DHARMa assumptions
sim_camp_num <- simulateResiduals(model_camp_num, n = 1000)
plot(sim_camp_num, main = "DHARMa - Seed number Campanula (NB2)")
testUniformity(sim_camp_num)
testDispersion(sim_camp_num)
testZeroInflation(sim_camp_num)

sim_hypo_num <- simulateResiduals(model_hypo_num, n = 1000)
plot(sim_hypo_num, main = "DHARMa - Seed number Hypochaeris (NB2)")
testUniformity(sim_hypo_num)
testDispersion(sim_hypo_num)
testZeroInflation(sim_hypo_num)

# Emmeans (response scale)
camp_emm_num <- emmeans(model_camp_num, ~ flowering_order, type = "response")
hypo_emm_num <- emmeans(model_hypo_num, ~ flowering_order, type = "response")

camp_eff_num <- as.data.frame(camp_emm_num) |>
  rename(emmean_bt = response, lower.CL_bt = asymp.LCL, upper.CL_bt = asymp.UCL)
hypo_eff_num <- as.data.frame(hypo_emm_num) |>
  rename(emmean_bt = response, lower.CL_bt = asymp.LCL, upper.CL_bt = asymp.UCL)

# Pairwise contrasts (used for effect sizes in Section 4, AND for the
# p-value bracket plots in Section 3)
pairs_camp_num <- summary(pairs(camp_emm_num)) |> as.data.frame()
pairs_hypo_num <- summary(pairs(hypo_emm_num)) |> as.data.frame()

####  2 | SEED WEIGHT (TWEEDIE GLM)  ##########################################
# Tweedie chosen to handle true zeros natively (log-link).
# Fixed effects: flowering_order, round
# No random effect: one observation per plant x round combination
# Reference level: "Early flowering" (default factor order, see LOAD DATA)

model_camp_w <- glmmTMB(
  seed_weight ~ flowering_order + round,
  family = tweedie(link = "log"),
  data   = camp_data |> filter(!is.na(seed_weight) & is.finite(seed_weight))
)
summary(model_camp_w)
family_params(model_camp_w)   # expect 1 < p < 2 (Compound Poisson-Gamma)

model_hypo_w <- glmmTMB(
  seed_weight ~ flowering_order + round,
  family = tweedie(link = "log"),
  data   = hypo_data |> filter(!is.na(seed_weight) & is.finite(seed_weight))
)
summary(model_hypo_w)
family_params(model_hypo_w)

# DHARMa assumptions
sim_camp_w <- simulateResiduals(model_camp_w, n = 1000)
plot(sim_camp_w, main = "DHARMa - Seed weight Campanula (Tweedie)")
testUniformity(sim_camp_w)
testDispersion(sim_camp_w)
testZeroInflation(sim_camp_w)

sim_hypo_w <- simulateResiduals(model_hypo_w, n = 1000)
plot(sim_hypo_w, main = "DHARMa - Seed weight Hypochaeris (Tweedie)")
testUniformity(sim_hypo_w)
testDispersion(sim_hypo_w)
testZeroInflation(sim_hypo_w)

# Emmeans (response scale)
camp_emm_w <- emmeans(model_camp_w, ~ flowering_order, type = "response")
hypo_emm_w <- emmeans(model_hypo_w, ~ flowering_order, type = "response")

camp_eff_w <- as.data.frame(camp_emm_w) |>
  rename(emmean_bt = response, lower.CL_bt = asymp.LCL, upper.CL_bt = asymp.UCL)
hypo_eff_w <- as.data.frame(hypo_emm_w) |>
  rename(emmean_bt = response, lower.CL_bt = asymp.LCL, upper.CL_bt = asymp.UCL)

# Pairwise contrasts (used for effect sizes in Section 4, AND for the
# p-value bracket plots in Section 3)
pairs_camp_w <- summary(pairs(camp_emm_w)) |> as.data.frame()
pairs_hypo_w <- summary(pairs(hypo_emm_w)) |> as.data.frame()

####  3 | PLOTS & COMBINED FIGURE  ############################################
# Two versions of each panel, same pattern as the bee foraging script:
#   - plot_A..plot_D / combined_seed: NO p-value brackets - this is what
#     gets saved to figures/.
#   - plot_A_pval..plot_D_pval / combined_seed_pval: WITH p-value brackets
#     (geom_signif) - printed for in-session review only, never saved.
# Colors follow the treatment palette (species-specific mapping of
# flowering_order -> treatment color). Species names in titles italicized.

# --- p-labels / comparisons for brackets (built from the pairs_* objects
# already computed in Sections 1 and 2) ----------------------------------------

build_signif_inputs <- function(pairs_df) {
  comparisons <- strsplit(as.character(pairs_df$contrast), " / ") |> lapply(trimws)
  p_labels <- ifelse(pairs_df$p.value < 0.001, "p < 0.001",
                     paste0("p = ", round(pairs_df$p.value, 3)))
  list(comparisons = comparisons, p_labels = p_labels)
}

sig_camp_num <- build_signif_inputs(pairs_camp_num)
sig_hypo_num <- build_signif_inputs(pairs_hypo_num)
sig_camp_w   <- build_signif_inputs(pairs_camp_w)
sig_hypo_w   <- build_signif_inputs(pairs_hypo_w)

# --- Plot A: Seed number Campanula --------------------------------------------
plot_A <- ggplot(
  camp_data |> filter(!is.na(seed_number) & is.finite(seed_number)),
  aes(x = flowering_order, y = seed_number)
) +
  geom_boxplot(fill = NA, color = "grey50", width = 0.7,
               outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(aes(color = flowering_order), alpha = 0.25, size = 2,
              position = position_jitter(width = 0.1, seed = 123)) +
  geom_pointrange(
    data = camp_eff_num,
    aes(x = flowering_order, y = emmean_bt, ymin = lower.CL_bt, ymax = upper.CL_bt,
        color = flowering_order),
    linewidth = 1.3, lineend = "round", size = 1.3
  ) +
  scale_color_manual(values = flowering_colors_camp, guide = "none") +
  scale_x_discrete(labels = x_labels) +
  ylim(0, 85) +
  labs(y = "Seed number", x = NULL, title = expression(italic("Campanula rotundifolia"))) +
  base_theme +
  theme(axis.title.y = element_text(size = 16, margin = margin(r = 15)),
        plot.title   = element_text(face = "bold", size = 14))

plot_A

plot_A_pval <- plot_A +
  geom_signif(
    comparisons = sig_camp_num$comparisons,
    annotations = sig_camp_num$p_labels,
    y_position  = c(65, 73, 81),
    tip_length = 0.01, textsize = 3.5, vjust = 0.5
  )

plot_A_pval
# NOT saved to disk - review only.

# --- Plot B: Seed number Hypochaeris ------------------------------------------
plot_B <- ggplot(
  hypo_data |> filter(!is.na(seed_number) & is.finite(seed_number)),
  aes(x = flowering_order, y = seed_number)
) +
  geom_boxplot(fill = NA, color = "grey50", width = 0.7,
               outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(aes(color = flowering_order), alpha = 0.25, size = 2,
              position = position_jitter(width = 0.1, seed = 123)) +
  geom_pointrange(
    data = hypo_eff_num,
    aes(x = flowering_order, y = emmean_bt, ymin = lower.CL_bt, ymax = upper.CL_bt,
        color = flowering_order),
    linewidth = 1.3, lineend = "round", size = 1.3
  ) +
  scale_color_manual(values = flowering_colors_hypo, guide = "none") +
  scale_x_discrete(labels = x_labels) +
  ylim(0, 45) +
  labs(y = NULL, x = NULL, title = expression(italic("Hypochaeris radicata"))) +
  base_theme +
  theme(plot.title = element_text(face = "bold", size = 14))

plot_B

plot_B_pval <- plot_B +
  geom_signif(
    comparisons = sig_hypo_num$comparisons,
    annotations = sig_hypo_num$p_labels,
    y_position  = c(34, 38.5, 43),
    tip_length = 0.01, textsize = 3.5, vjust = 0.5
  )

plot_B_pval
# NOT saved to disk - review only.

# --- Plot C: Seed weight Campanula --------------------------------------------
plot_C <- ggplot(
  camp_data |> filter(!is.na(seed_weight) & is.finite(seed_weight)),
  aes(x = flowering_order, y = seed_weight)
) +
  geom_boxplot(fill = NA, color = "grey50", width = 0.7,
               outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(aes(color = flowering_order), alpha = 0.25, size = 2,
              position = position_jitter(width = 0.1, seed = 123)) +
  geom_pointrange(
    data = camp_eff_w,
    aes(x = flowering_order, y = emmean_bt, ymin = lower.CL_bt, ymax = upper.CL_bt,
        color = flowering_order),
    linewidth = 1.3, lineend = "round", size = 1.3
  ) +
  scale_color_manual(values = flowering_colors_camp, guide = "none") +
  scale_x_discrete(labels = x_labels) +
  ylim(0, 0.0075) +
  labs(y = "Seed weight (g)", x = NULL, title = " ") +
  base_theme +
  theme(axis.title.y = element_text(size = 16, margin = margin(r = 15)))

plot_C

plot_C_pval <- plot_C +
  geom_signif(
    comparisons = sig_camp_w$comparisons,
    annotations = sig_camp_w$p_labels,
    y_position  = c(0.0057, 0.0064, 0.0071),
    tip_length = 0.01, textsize = 3.5, vjust = 0.5
  )

plot_C_pval
# NOT saved to disk - review only.

# --- Plot D: Seed weight Hypochaeris ------------------------------------------
plot_D <- ggplot(
  hypo_data |> filter(!is.na(seed_weight) & is.finite(seed_weight)),
  aes(x = flowering_order, y = seed_weight)
) +
  geom_boxplot(fill = NA, color = "grey50", width = 0.7,
               outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(aes(color = flowering_order), alpha = 0.25, size = 2,
              position = position_jitter(width = 0.1, seed = 123)) +
  geom_pointrange(
    data = hypo_eff_w,
    aes(x = flowering_order, y = emmean_bt, ymin = lower.CL_bt, ymax = upper.CL_bt,
        color = flowering_order),
    linewidth = 1.3, lineend = "round", size = 1.3
  ) +
  scale_color_manual(values = flowering_colors_hypo, guide = "none") +
  scale_x_discrete(labels = x_labels) +
  ylim(0, 0.04) +
  labs(y = NULL, x = NULL, title = " ") +
  base_theme

plot_D

plot_D_pval <- plot_D +
  geom_signif(
    comparisons = sig_hypo_w$comparisons,
    annotations = sig_hypo_w$p_labels,
    y_position  = c(0.030, 0.034, 0.038),
    tip_length = 0.01, textsize = 3.5, vjust = 0.5
  )

plot_D_pval
# NOT saved to disk - review only.

# --- Combined figure (A-D), NO p-values — this is what gets saved -------------
combined_seed <- ggarrange(
  plot_A, plot_B,
  plot_C, plot_D,
  nrow = 2, ncol = 2,
  labels        = c("A", "B", "C", "D"),
  label.x       = 0.02, label.y = 0.98,
  font.label    = list(size = 16, face = "bold"),
  align         = "hv",
  common.legend = FALSE
)

combined_seed

ggsave(
  here("seeds", "figures", "Figure3.jpg"),
  combined_seed,
  width = 12, height = 12, dpi = 300, scale = 0.95
)

# --- Combined figure (A-D), WITH p-values — review only, not saved ------------
combined_seed_pval <- ggarrange(
  plot_A_pval, plot_B_pval,
  plot_C_pval, plot_D_pval,
  nrow = 2, ncol = 2,
  labels        = c("A", "B", "C", "D"),
  label.x       = 0.02, label.y = 0.98,
  font.label    = list(size = 16, face = "bold"),
  align         = "hv",
  common.legend = FALSE
)

combined_seed_pval
# NOT saved to disk - review only.

####  4 | EFFECT SIZES  ########################################################
# Models use log-link -> pairs() returns ratios.
# ratio > 1: numerator group produces more than denominator
# pct_change = (ratio - 1) * 100: % increase of numerator over denominator

calc_effect_sizes <- function(pairs_df, eff_df, variable_name, species_name) {
  
  emm <- eff_df |> select(flowering_order, emmean_bt)
  
  pairs_df |>
    mutate(
      species     = species_name,
      variable    = variable_name,
      pct_change  = round((ratio - 1) * 100, 1),
      direction   = ifelse(ratio < 1, "less", "more"),
      significant = ifelse(p.value < 0.05, "sig", "ns"),
      p_value     = round(p.value, 3)
    ) |>
    rowwise() |>
    mutate(
      group1      = str_split(contrast, " / ")[[1]][1],
      group2      = str_split(contrast, " / ")[[1]][2],
      mean_group1 = round(emm$emmean_bt[emm$flowering_order == group1], 5),
      mean_group2 = round(emm$emmean_bt[emm$flowering_order == group2], 5),
      abs_diff    = round(mean_group1 - mean_group2, 5)
    ) |>
    ungroup() |>
    select(species, variable, contrast,
           mean_group1, mean_group2, abs_diff,
           ratio, pct_change, direction, p_value, significant)
}

ef_camp_num <- calc_effect_sizes(pairs_camp_num, camp_eff_num, "seed_number", "Campanula rotundifolia")
ef_hypo_num <- calc_effect_sizes(pairs_hypo_num, hypo_eff_num, "seed_number", "Hypochaeris radicata")
ef_camp_w   <- calc_effect_sizes(pairs_camp_w,   camp_eff_w,   "seed_weight", "Campanula rotundifolia")
ef_hypo_w   <- calc_effect_sizes(pairs_hypo_w,   hypo_eff_w,   "seed_weight", "Hypochaeris radicata")

effect_sizes_all <- bind_rows(ef_camp_num, ef_hypo_num, ef_camp_w, ef_hypo_w)
write.csv(effect_sizes_all, here("seeds", "outputs", "effect_sizes_seed.csv"), row.names = FALSE)

# ==============================================================================
# Section 5 - MODEL SUMMARY TABLES (Estimate, SE, z, p-value)
#
# One table per response variable (seed number, seed weight), with both
# species stacked within the same sheet (subtitle per species) - same format
# as the bee foraging supplementary tables.
#
# Reference level: "Early flowering" in all four models (default factor
# order set in LOAD DATA - no relevel needed).
#
# No random effects in these models (one observation per plant x round), so
# no individual-variability block is included here (unlike the bee foraging
# tables, which have bee_id as a random effect).
#
# Output: tables/Model_summary_seed.xlsx
#   Sheet 1: Seed_number   (Campanula + Hypochaeris, stacked)
#   Sheet 2: Seed_weight   (Campanula + Hypochaeris, stacked)
# ==============================================================================


##  5.1 | TERM LABELS - TEXT REPLACEMENT  #######################################

clean_term_seed <- function(x) {
  replacements <- c(
    "(Intercept)"                        = "Intercept",
    "flowering_orderSimultaneous flowering" = "Flowering order (Simultaneous flowering)",
    "flowering_orderLate flowering"      = "Flowering order (Late flowering)",
    "round2"                             = "Round"
  )
  
  for (pattern in names(replacements)) {
    x <- str_replace_all(x, fixed(pattern), replacements[[pattern]])
  }
  
  str_replace_all(x, ":", " × ")
}

##  5.2 | HELPER: EXTRACT SUMMARY TABLE  ########################################

get_summary_table_seed <- function(model) {
  broom.mixed::tidy(model, effects = "fixed") |>
    transmute(
      `Predictive variable` = clean_term_seed(term),
      Estimate  = round(estimate, 2),
      SE        = round(std.error, 2),
      z         = round(statistic, 2),
      `p-value` = case_when(
        p.value < 0.001 ~ "< 0.001",
        TRUE             ~ formatC(p.value, digits = 3, format = "f")
      )
    )
}

##  5.3 | STYLES  ################################################################

hs <- createStyle(
  textDecoration = "bold", border = "TopBottom", borderStyle = "thin",
  halign = "center"
)
title_style   <- createStyle(textDecoration = "bold", fontSize = 12)
species_style <- createStyle(textDecoration = c("bold", "italic"), fontSize = 11)

##  5.4 | HELPER TO WRITE TWO-SPECIES SHEET  #####################################

write_two_species_table_seed <- function(wb, sheet_name, title,
                                         model_camp, model_hypo,
                                         label_camp = "Campanula rotundifolia",
                                         label_hypo = "Hypochaeris radicata") {
  df_camp <- get_summary_table_seed(model_camp)
  df_hypo <- get_summary_table_seed(model_hypo)
  
  addWorksheet(wb, sheet_name)
  row <- 1
  
  writeData(wb, sheet_name, title, startRow = row)
  addStyle(wb, sheet_name, title_style, rows = row, cols = 1)
  row <- row + 2
  
  # --- Campanula ---
  writeData(wb, sheet_name, label_camp, startRow = row)
  addStyle(wb, sheet_name, species_style, rows = row, cols = 1)
  row <- row + 1
  writeData(wb, sheet_name, df_camp, startRow = row, headerStyle = hs)
  row <- row + nrow(df_camp) + 3
  
  # --- Hypochaeris ---
  writeData(wb, sheet_name, label_hypo, startRow = row)
  addStyle(wb, sheet_name, species_style, rows = row, cols = 1)
  row <- row + 1
  writeData(wb, sheet_name, df_hypo, startRow = row, headerStyle = hs)
  
  setColWidths(wb, sheet_name, cols = 1:5, widths = c(45, 12, 10, 8, 10))
}

##  5.5 | WRITE WORKBOOK  #########################################################

wb <- createWorkbook()

write_two_species_table_seed(wb, "Seed_number",
                             "Seed number ~ flowering order + round",
                             model_camp = model_camp_num,
                             model_hypo = model_hypo_num)

write_two_species_table_seed(wb, "Seed_weight",
                             "Seed weight ~ flowering order + round",
                             model_camp = model_camp_w,
                             model_hypo = model_hypo_w)

saveWorkbook(wb, here("seeds", "outputs", "Model_summary_seed.xlsx"), overwrite = TRUE)

summary(model_camp_num)
summary(model_hypo_num)
summary(model_camp_w)
summary(model_hypo_w)
