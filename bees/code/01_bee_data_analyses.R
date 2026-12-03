# ==============================================================================
# 01_bee_data_analyses.R  -  Bee foraging behaviour: models and figures
#
# Paper:   Torres A, Chen W-L, Hille Ris Lambers J, Waters S (2026).
#          Experimental flowering order shapes priority effects in
#          plant-pollinator interactions. Oikos, e12587.
#          https://doi.org/10.1002/oik.12587
#
# Sections
#   1  Visit frequency: Tweedie GLMMs (log link), one per plant species
#      1.1 flowering order (arrival) + round, (1 | bee_id)
#      1.3 treatment x stage + round, (1 | bee_id)
#   2  Colony as a fixed effect (sensitivity check)
#   3  Interspecific switches (NB2 GLMM) and handling time (Gamma GLMM)
#
# Input:   bees/data_clean/bee_data_long.csv  (from bees/code/00_bee_data_clean.R)
# Output:  bees/figures/Figure2.jpg, figures/FigureS1.jpg
#          bees/outputs/effect_sizes_visit_frequency.csv
#
# Reference levels: per-species models use that species' own early-flowering
# treatment as reference; the switches model (both species) uses "simult".
# Reported p-values for fixed effects are Wald tests against the reference;
# pairwise contrasts from emmeans are Tukey-adjusted.
# ==============================================================================

####  LIBRARIES  ###############################################################

library(tidyverse)
library(hrbrthemes)
library(ggpubr)
library(glmmTMB)
library(emmeans)
library(ggsignif)
library(car)
library(DHARMa)
library(here)

# Ensure output folders exist before anything tries to write into them
dir.create(here("bees", "figures"), showWarnings = FALSE)
dir.create(here("bees", "outputs"), showWarnings = FALSE)

####  SHARED AESTHETICS  #######################################################

treat_colors <- c(
  "cam_first" = "#5E3C99",
  "hyp_first" = "#FDAE61",
  "simult"    = "#7F7F7F"
)

treat_labels <- c(
  cam_first = "Campanula early-flowering",
  hyp_first = "Hypochaeris early-flowering",
  simult    = "Simultaneous"
)

base_plot_theme <- theme_ipsum(base_size = 13) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line        = element_line(color = "black", linewidth = 0.4),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    axis.text        = element_text(color = "black", size = 13),
    axis.title.x     = element_text(size = 16),
    axis.title.y     = element_text(size = 17, margin = margin(r = 10)),
    plot.title       = element_text(face = "bold", size = 14, hjust = 0.5),
    legend.position  = "bottom",
    legend.title     = element_text(size = 12),
    legend.text      = element_text(size = 11),
    plot.margin      = margin(t = 4, r = 4, b = 4, l = 4)
  )

compact_margins <- theme(plot.margin = margin(t = 4, r = 2, b = 4, l = 2))

pos_dodge <- position_dodge(width = 0.35)

arrival_x_labels <- c(
  "Early flowering"        = "Early\nflowering",
  "Simultaneous flowering" = "Simultaneous\nflowering",
  "Late flowering"         = "Late\nflowering"
)

####  LOAD DATA  ###############################################################

bee_data_long <- read.csv(here("bees", "data_clean", "bee_data_long.csv")) |>
  mutate(
    stage     = factor(stage,     levels = c("A","B","C","D","E")),
    # Level order chosen so that, whichever level ends up as the reference
    # via relevel() in each model below, "simult" always appears as the
    # FIRST non-reference contrast and the "late" treatment as the SECOND -
    # relevel() moves the reference to front but preserves the relative
    # order of the remaining levels, and "simult" precedes both cam_first
    # and hyp_first here.
    treatment = factor(treatment, levels = c("simult","cam_first","hyp_first")),
    arrival   = factor(arrival,   levels = c("Early flowering","Simultaneous flowering","Late flowering")),
    plant_spp = factor(plant_spp)
  )

# freq_time_tw: retains true zeros, removes Inf/NaN -> used in all frequency models
bee_data_long <- bee_data_long |>
  mutate(freq_time_tw = ifelse(!is.finite(freq_time) | freq_time < 0, NA, freq_time))

# Species subsets: exclude stages with no flowers (flower_num == 0 -> visit_num already NA)
campanula_data <- bee_data_long |>
  filter(plant_spp == "Campanula rotundifolia", flower_num > 0, !is.na(freq_time_tw))

hypochaeris_data <- bee_data_long |>
  filter(plant_spp == "Hypochaeris radicata", flower_num > 0, !is.na(freq_time_tw))

####  1 | VISIT FREQUENCY (TWEEDIE GLMM)  ######################################
# Tweedie chosen over Gamma because freq_time contains true zeros
# (bees that did not visit a species in a given stage). Tweedie handles zeros
# natively as a Compound Poisson-Gamma, avoiding pseudo-count substitution.

##  1.1 | TWEEDIE GLMM — ARRIVAL EFFECT  ######################################
# Fixed effects: arrival, round (fit SEPARATELY per plant species)
# Random effect: bee_id, intercept only
#
# Models are fitted separately per species: a combined model
# (plant_spp * arrival) had a singular fit. As a consequence, differences in
# the arrival effect BETWEEN species are not formally tested.

model_freq_camp_arrival <- glmmTMB(
  freq_time_tw ~ arrival + factor(round) + (1 | bee_id),
  data   = campanula_data,
  family = tweedie(link = "log")
)
summary(model_freq_camp_arrival)
family_params(model_freq_camp_arrival)   # expect 1 < p < 2 (Compound Poisson-Gamma)
performance::check_singularity(model_freq_camp_arrival)   # should be FALSE
performance::check_collinearity(model_freq_camp_arrival)

model_freq_hypo_arrival <- glmmTMB(
  freq_time_tw ~ arrival + factor(round) + (1 | bee_id),
  data   = hypochaeris_data,
  family = tweedie(link = "log")
)
summary(model_freq_hypo_arrival)
family_params(model_freq_hypo_arrival)   # expect 1 < p < 2 (Compound Poisson-Gamma)
performance::check_singularity(model_freq_hypo_arrival)   # should be FALSE
performance::check_collinearity(model_freq_hypo_arrival)

# Pairwise contrasts on link scale (required for geom_signif " - " separator)
emm_freq_camp_link <- emmeans(model_freq_camp_arrival, ~ arrival)
pairs(emm_freq_camp_link)

emm_freq_hypo_link <- emmeans(model_freq_hypo_arrival, ~ arrival)
pairs(emm_freq_hypo_link)

# Back-transformed estimates for plotting
campanula_eff_tw <- emmeans(model_freq_camp_arrival, ~ arrival, type = "response") |>
  as.data.frame() |>
  rename(emmean_bt = response, lower.CL_bt = asymp.LCL, upper.CL_bt = asymp.UCL)

hypochaeris_eff_tw <- emmeans(model_freq_hypo_arrival, ~ arrival, type = "response") |>
  as.data.frame() |>
  rename(emmean_bt = response, lower.CL_bt = asymp.LCL, upper.CL_bt = asymp.UCL)

# p-labels for significance brackets
pairs_camp_tw <- summary(pairs(emm_freq_camp_link)) |> as.data.frame()
pairs_hypo_tw <- summary(pairs(emm_freq_hypo_link)) |> as.data.frame()

comparisons_camp_tw <- strsplit(as.character(pairs_camp_tw$contrast), " - ") |> lapply(trimws)
comparisons_hypo_tw <- strsplit(as.character(pairs_hypo_tw$contrast), " - ") |> lapply(trimws)

p_labels_camp_tw <- ifelse(pairs_camp_tw$p.value < 0.001, "p < 0.001",
                           paste0("p = ", round(pairs_camp_tw$p.value, 3)))
p_labels_hypo_tw <- ifelse(pairs_hypo_tw$p.value < 0.001, "p < 0.001",
                           paste0("p = ", round(pairs_hypo_tw$p.value, 3)))

##  1.2 | DHARMA — ARRIVAL MODELS  ############################################

sim_freq_camp_arrival <- simulateResiduals(model_freq_camp_arrival, n = 1000)
plot(sim_freq_camp_arrival, main = "DHARMa - Visit frequency Campanula (Tweedie GLMM)")
testUniformity(sim_freq_camp_arrival)
testDispersion(sim_freq_camp_arrival)
testZeroInflation(sim_freq_camp_arrival)

sim_freq_hypo_arrival <- simulateResiduals(model_freq_hypo_arrival, n = 1000)
plot(sim_freq_hypo_arrival, main = "DHARMa - Visit frequency Hypochaeris (Tweedie GLMM)")
testUniformity(sim_freq_hypo_arrival)
testDispersion(sim_freq_hypo_arrival)
testZeroInflation(sim_freq_hypo_arrival)

##  1.3 | TWEEDIE GLMMs — STAGE x TREATMENT  ##################################
# Fixed effects: treatment x stage, round
# Random effect: bee_id
# Reference level: "early" flowering treatment FOR THAT SPECIES -
#   Campanula model  -> reference = cam_first (Campanula flowers early;
#                        already the first factor level, no relevel needed)
#   Hypochaeris model -> reference = hyp_first (Hypochaeris flowers early;
#                        releveled below, since the default factor order
#                        has cam_first first)
# Note: stageE/stageA aliased for some treatment combinations (no data) ->
# use drop1() instead of Anova() for significance testing

campanula_data_early <- campanula_data |>
  mutate(treatment = relevel(treatment, ref = "cam_first"))

hypochaeris_data_early <- hypochaeris_data |>
  mutate(treatment = relevel(treatment, ref = "hyp_first"))

model_camp_stage_tw <- glmmTMB(
  freq_time_tw ~ treatment * stage + factor(round) + (1 | bee_id),
  data   = campanula_data_early,
  family = tweedie(link = "log")
)
summary(model_camp_stage_tw)
drop1(model_camp_stage_tw, test = "Chisq")
performance::check_collinearity(model_camp_stage_tw)

# Pairwise comparisons
pairs(emmeans(model_camp_stage_tw, ~ treatment | stage), adjust = "tukey")
pairs(emmeans(model_camp_stage_tw, ~ stage | treatment), adjust = "tukey")

# ---

model_hypo_stage_tw <- glmmTMB(
  freq_time_tw ~ treatment * stage + factor(round) + (1 | bee_id),
  data   = hypochaeris_data_early,
  family = tweedie(link = "log")
)
summary(model_hypo_stage_tw)
drop1(model_hypo_stage_tw, test = "Chisq")
performance::check_collinearity(model_hypo_stage_tw)

pairs(emmeans(model_hypo_stage_tw, ~ treatment | stage), adjust = "tukey")
pairs(emmeans(model_hypo_stage_tw, ~ stage | treatment), adjust = "tukey")

# Emmeans (response scale) for stage plots
emm_camp_stage <- emmeans(model_camp_stage_tw, ~ treatment | stage, type = "response") |>
  as.data.frame() |>
  rename(mean = response, ci_low = asymp.LCL, ci_high = asymp.UCL)

emm_hypo_stage <- emmeans(model_hypo_stage_tw, ~ treatment | stage, type = "response") |>
  as.data.frame() |>
  rename(mean = response, ci_low = asymp.LCL, ci_high = asymp.UCL)

##  1.4 | PLOTS — VISIT FREQUENCY  ############################################

ylim_camp <- c(0, 0.30)
ylim_hypo <- c(0, 0.70)

arrival_theme <- theme_ipsum(base_size = 13) +
  theme(
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    axis.line        = element_line(color = "black", linewidth = 0.4),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    axis.text        = element_text(color = "black"),
    axis.title.y     = element_text(size = 16, margin = margin(r = 15)),
    panel.border     = element_blank(),
    plot.title       = element_text(face = "bold.italic", size = 14)
  )

# Colors legend — species-specific mapping of arrival -> treatment color
# (e.g. for Campanula, "Early flowering" means cam_first was the treatment;
# for Hypochaeris, "Early flowering" means hyp_first)
arrival_colors_camp <- c(
  "Early flowering"        = treat_colors[["cam_first"]],
  "Simultaneous flowering" = treat_colors[["simult"]],
  "Late flowering"         = treat_colors[["hyp_first"]]
)

arrival_colors_hypo <- c(
  "Early flowering"        = treat_colors[["hyp_first"]],
  "Simultaneous flowering" = treat_colors[["simult"]],
  "Late flowering"         = treat_colors[["cam_first"]]
)

# --- Plot A: Campanula x arrival ----------------------------------------------
plot_campanula <- ggplot(campanula_data, aes(x = arrival, y = freq_time_tw)) +
  geom_boxplot(fill = NA, color = "grey50", width = 0.7,
               outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(aes(color = arrival), alpha = 0.3, size = 1.5,
              position = position_jitter(width = 0.1)) +
  geom_pointrange(
    data = campanula_eff_tw,
    aes(x = arrival, y = emmean_bt, ymin = lower.CL_bt, ymax = upper.CL_bt,
        color = arrival),
    size = 1.2, linewidth = 1.3, lineend = "round"
  ) +
  geom_signif(
    comparisons = comparisons_camp_tw,
    annotations = p_labels_camp_tw,
    y_position  = c(0.23, 0.26, 0.29),
    tip_length = 0.01, textsize = 3.5, vjust = 0.5
  ) +
  scale_color_manual(values = arrival_colors_camp, guide = "none") +
  scale_x_discrete(labels = arrival_x_labels) +
  coord_cartesian(ylim = ylim_camp) +
  labs(y = " ", x = NULL, title = "Campanula rotundifolia") +
  arrival_theme + compact_margins

plot_campanula

# --- Plot C: Hypochaeris x arrival --------------------------------------------
plot_hypochaeris <- ggplot(hypochaeris_data, aes(x = arrival, y = freq_time_tw)) +
  geom_boxplot(fill = NA, color = "grey50", width = 0.7,
               outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(aes(color = arrival), alpha = 0.3, size = 2,
              position = position_jitter(width = 0.1)) +
  geom_pointrange(
    data = hypochaeris_eff_tw,
    aes(x = arrival, y = emmean_bt, ymin = lower.CL_bt, ymax = upper.CL_bt,
        color = arrival),
    size = 1.2, linewidth = 1.3, lineend = "round"
  ) +
  geom_signif(
    comparisons = comparisons_hypo_tw,
    annotations = p_labels_hypo_tw,
    y_position  = c(0.54, 0.60, 0.66),
    tip_length = 0.01, textsize = 3.5, vjust = 0.5
  ) +
  scale_color_manual(values = arrival_colors_hypo, guide = "none") +
  scale_x_discrete(labels = arrival_x_labels) +
  coord_cartesian(ylim = ylim_hypo) +
  labs(y = " ", x = NULL, title = "Hypochaeris radicata") +
  arrival_theme + compact_margins

plot_hypochaeris

# --- Plot B: Campanula x stage ------------------------------------------------
plot_camp_stage <- ggplot() +
  geom_jitter(data = campanula_data,
              aes(stage, freq_time_tw, color = treatment),
              alpha = 0.25, size = 2, width = 0.2) +
  geom_line(data = emm_camp_stage,
            aes(stage, mean, color = treatment, group = treatment),
            linewidth = 0.5, lineend = "round", position = pos_dodge) +
  geom_linerange(data = emm_camp_stage,
                 aes(stage, ymin = ci_low, ymax = ci_high, color = treatment),
                 linewidth = 1.1, lineend = "round", position = pos_dodge) +
  geom_point(data = emm_camp_stage,
             aes(stage, mean, color = treatment),
             size = 3, position = pos_dodge) +
  scale_color_manual(values = treat_colors, labels = treat_labels, name = "Treatment") +
  coord_cartesian(ylim = ylim_camp) +
  labs(x = NULL, y = " ", title = " ") +
  base_plot_theme + compact_margins

plot_camp_stage

# --- Plot D: Hypochaeris x stage ----------------------------------------------
plot_hypo_stage <- ggplot() +
  geom_jitter(data = hypochaeris_data,
              aes(stage, freq_time_tw, color = treatment),
              alpha = 0.25, size = 2, width = 0.2) +
  geom_line(data = emm_hypo_stage,
            aes(stage, mean, color = treatment, group = treatment),
            linewidth = 0.5, lineend = "round", position = pos_dodge) +
  geom_linerange(data = emm_hypo_stage,
                 aes(stage, ymin = ci_low, ymax = ci_high, color = treatment),
                 linewidth = 1.1, lineend = "round", position = pos_dodge) +
  geom_point(data = emm_hypo_stage,
             aes(stage, mean, color = treatment),
             size = 3, position = pos_dodge) +
  scale_color_manual(values = treat_colors, labels = treat_labels, name = "Treatment") +
  coord_cartesian(ylim = ylim_hypo) +
  labs(x = "Foraging stage", y = NULL, title = " ") +
  base_plot_theme + compact_margins

plot_hypo_stage

# --- Combined Fig 2 (A-D) — WITH p-value brackets, in-session review only ----
combined_freq <- ggarrange(
  plot_campanula,   plot_camp_stage,
  plot_hypochaeris, plot_hypo_stage,
  ncol = 2, nrow = 2,
  labels        = c("A", "B", "C", "D"),
  common.legend = TRUE,
  legend        = "bottom",
  align         = "hv"
) |>
  annotate_figure(
    left = text_grob("Visit frequency", rot = 90, face = "bold", size = 14)
  )

combined_freq
# NOT saved to disk - includes p-value brackets, for review only.

# --- Clean versions (no p-value brackets) — this is what gets saved ----------
plot_campanula_clean <- ggplot(campanula_data, aes(x = arrival, y = freq_time_tw)) +
  geom_boxplot(fill = NA, color = "grey50", width = 0.7,
               outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(aes(color = arrival), alpha = 0.3, size = 1.5,
              position = position_jitter(width = 0.1)) +
  geom_pointrange(
    data = campanula_eff_tw,
    aes(x = arrival, y = emmean_bt, ymin = lower.CL_bt, ymax = upper.CL_bt,
        color = arrival),
    size = 1.2, linewidth = 1.3, lineend = "round"
  ) +
  scale_color_manual(values = arrival_colors_camp, guide = "none") +
  scale_x_discrete(labels = arrival_x_labels) +
  coord_cartesian(ylim = ylim_camp) +
  labs(y = " ", x = NULL, title = "Campanula rotundifolia") +
  arrival_theme + compact_margins

plot_hypochaeris_clean <- ggplot(hypochaeris_data, aes(x = arrival, y = freq_time_tw)) +
  geom_boxplot(fill = NA, color = "grey50", width = 0.7,
               outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(aes(color = arrival), alpha = 0.3, size = 2,
              position = position_jitter(width = 0.1)) +
  geom_pointrange(
    data = hypochaeris_eff_tw,
    aes(x = arrival, y = emmean_bt, ymin = lower.CL_bt, ymax = upper.CL_bt,
        color = arrival),
    size = 1.2, linewidth = 1.3, lineend = "round"
  ) +
  scale_color_manual(values = arrival_colors_hypo, guide = "none") +
  scale_x_discrete(labels = arrival_x_labels) +
  coord_cartesian(ylim = ylim_hypo) +
  labs(y = " ", x = NULL, title = "Hypochaeris radicata") +
  arrival_theme + compact_margins

combined_freq_clean <- ggarrange(
  plot_campanula_clean,   plot_camp_stage,
  plot_hypochaeris_clean, plot_hypo_stage,
  ncol = 2, nrow = 2,
  labels        = c("A", "B", "C", "D"),
  common.legend = TRUE,
  legend        = "bottom",
  align         = "hv"
) |>
  annotate_figure(
    left = text_grob("Visit frequency", rot = 90, face = "bold", size = 14)
  )

combined_freq_clean

ggsave(
  here("bees", "figures", "Figure2.jpg"),
  combined_freq_clean,
  width = 12, height = 12, dpi = 300, scale = 0.9
)

##  1.5 | EFFECT SIZES — VISIT FREQUENCY  #####################################
# Tweedie log-link -> pairs() returns ratios
# ratio > 1: numerator group receives more visits than denominator
# pct_change = (ratio - 1) * 100: % increase of numerator over denominator

ef_freq_camp <- summary(pairs(emmeans(model_freq_camp_arrival, ~ arrival,
                                      type = "response"))) |>
  as.data.frame() |>
  mutate(
    species     = "Campanula rotundifolia",
    pct_change  = round((ratio - 1) * 100, 1),
    direction   = ifelse(ratio < 1, "less", "more"),
    significant = ifelse(p.value < 0.05, "sig", "ns"),
    p_value     = round(p.value, 3)
  ) |>
  select(species, contrast, ratio, pct_change, direction, p_value, significant)

ef_freq_hypo <- summary(pairs(emmeans(model_freq_hypo_arrival, ~ arrival,
                                      type = "response"))) |>
  as.data.frame() |>
  mutate(
    species     = "Hypochaeris radicata",
    pct_change  = round((ratio - 1) * 100, 1),
    direction   = ifelse(ratio < 1, "less", "more"),
    significant = ifelse(p.value < 0.05, "sig", "ns"),
    p_value     = round(p.value, 3)
  ) |>
  select(species, contrast, ratio, pct_change, direction, p_value, significant)

ef_freq_all <- bind_rows(ef_freq_camp, ef_freq_hypo)
write.csv(ef_freq_all, here("bees", "outputs", "effect_sizes_visit_frequency.csv"), row.names = FALSE)

####  2 | COLONY AS FIXED EFFECT  #############################################
# Only 3 colonies (R, B, G) — too few for a random effect.
# Fitted as fixed effect to assess systematic hive differences.
# Fit separately per species, consistent with Section 1.1.

model_camp_colony <- glmmTMB(
  freq_time_tw ~ arrival + factor(round) + colony + (1 | bee_id),
  data   = campanula_data,
  family = tweedie(link = "log")
)
summary(model_camp_colony)
Anova(model_camp_colony, type = "III")
AIC(model_freq_camp_arrival, model_camp_colony)

model_hypo_colony <- glmmTMB(
  freq_time_tw ~ arrival + factor(round) + colony + (1 | bee_id),
  data   = hypochaeris_data,
  family = tweedie(link = "log")
)
summary(model_hypo_colony)
Anova(model_hypo_colony, type = "III")
AIC(model_freq_hypo_arrival, model_hypo_colony)

####  3 | SWITCHES & HANDLING TIME  ############################################

##  3.1 | PREPARE DATASETS  ###################################################
# bee_data_long retains switches (one unique value per bee x stage);
# distinct() recovers the wide-format structure without re-pivoting

bee_data_switches <- bee_data_long |>
  distinct(round, bee_id, stage, treatment, colony, switches, bout_duration, warmup)

# Exclude NAs and stages A and E:
# stage A = no competitor present yet; stage E = experiment end
switch_data <- bee_data_switches |>
  filter(!is.na(switches), is.finite(switches), !stage %in% c("A", "E"))

# Handling time subsets (long format)
camp_handling <- bee_data_long |>
  filter(plant_spp == "Campanula rotundifolia",
         !is.na(handling_time), is.finite(handling_time))

hypo_handling <- bee_data_long |>
  filter(plant_spp == "Hypochaeris radicata",
         !is.na(handling_time), is.finite(handling_time))

##  3.2 | MODELS  ##############################################################

# Switches — NB2 GLMM additive (stages B-D)
# Not species-specific -> reference = simult (no single "early" treatment
# applies consistently across both species in this combined model)
# Interaction treatment:stage not retained: non-significant (p = 0.48) and
# causes complete separation in simult:stageB (all zeros -> numerical instability)

switch_data_simult <- switch_data |>
  mutate(treatment = relevel(treatment, ref = "simult"))

model_switch_nb <- glmmTMB(
  switches ~ treatment + stage + factor(round) + (1 | bee_id),
  data   = switch_data_simult,
  family = nbinom2(link = "log")
)
summary(model_switch_nb)
Anova(model_switch_nb, type = "III")
performance::check_collinearity(model_switch_nb)

# Handling time — Gamma GLMM, Campanula rotundifolia
# Reference = cam_first (Campanula flowers early for this species)
# stageE aliased for hyp_first and simult (no data) -> use drop1() instead of Anova()
camp_handling_early <- camp_handling |>
  mutate(treatment = relevel(treatment, ref = "cam_first"))

model_camp_ht <- glmmTMB(
  handling_time ~ treatment * stage + factor(round) + (1 | bee_id),
  data   = camp_handling_early,
  family = Gamma(link = "log")
)
summary(model_camp_ht)
drop1(model_camp_ht, test = "Chisq")
performance::check_collinearity(model_camp_ht)

# Handling time — Gamma GLMM, Hypochaeris radicata
# Reference = hyp_first (Hypochaeris flowers early for this species)
hypo_handling_early <- hypo_handling |>
  mutate(treatment = relevel(treatment, ref = "hyp_first"))

model_hypo_ht <- glmmTMB(
  handling_time ~ treatment * stage + factor(round) + (1 | bee_id),
  data   = hypo_handling_early,
  family = Gamma(link = "log")
)
summary(model_hypo_ht)
drop1(model_hypo_ht, test = "Chisq")
performance::check_collinearity(model_hypo_ht)

##  3.3 | DHARMA ASSUMPTIONS  #################################################

sim_switch <- simulateResiduals(model_switch_nb, n = 1000)
plot(sim_switch, main = "DHARMa - Switches (NB2 GLMM)")
testUniformity(sim_switch)
testDispersion(sim_switch)
testZeroInflation(sim_switch)

sim_camp_ht <- simulateResiduals(model_camp_ht, n = 1000)
plot(sim_camp_ht, main = "DHARMa - Handling time Campanula (Gamma GLMM)")
testUniformity(sim_camp_ht)
testDispersion(sim_camp_ht)

sim_hypo_ht <- simulateResiduals(model_hypo_ht, n = 1000)
plot(sim_hypo_ht, main = "DHARMa - Handling time Hypochaeris (Gamma GLMM)")
# Note: minor deviation from uniformity detected (KS p = 0.009) but dispersion
# adequate (p = 0.108); Gamma retained as results are robust to alternative families
testUniformity(sim_hypo_ht)
testDispersion(sim_hypo_ht)

##  3.4 | EMMEANS  #############################################################

emm_switch <- emmeans(model_switch_nb, ~ treatment | stage, type = "response") |>
  as.data.frame() |>
  rename(mean_sw = response, lower_sw = asymp.LCL, upper_sw = asymp.UCL)

emm_camp_ht <- emmeans(model_camp_ht, ~ treatment | stage, type = "response") |>
  as.data.frame() |>
  rename(mean_ht = response, lower_ht = asymp.LCL, upper_ht = asymp.UCL)

emm_hypo_ht <- emmeans(model_hypo_ht, ~ treatment | stage, type = "response") |>
  as.data.frame() |>
  rename(mean_ht = response, lower_ht = asymp.LCL, upper_ht = asymp.UCL)

##  3.5 | PLOTS  ###############################################################

# --- Plot A: Switches vs stage ------------------------------------------------
plot_switches <- ggplot() +
  geom_jitter(data = switch_data,
              aes(stage, switches, color = treatment),
              alpha = 0.25, size = 2, width = 0.2) +
  geom_line(data = emm_switch,
            aes(stage, mean_sw, color = treatment, group = treatment),
            linewidth = 0.6, lineend = "round", position = pos_dodge) +
  geom_linerange(data = emm_switch,
                 aes(stage, ymin = lower_sw, ymax = upper_sw, color = treatment),
                 linewidth = 1.1, lineend = "round", position = pos_dodge) +
  geom_point(data = emm_switch,
             aes(stage, mean_sw, color = treatment),
             size = 3, position = pos_dodge) +
  scale_color_manual(values = treat_colors, labels = treat_labels, name = "Treatment") +
  coord_cartesian(ylim = c(0, 6)) +
  labs(x = " ", y = "Switches", title = " ") +
  base_plot_theme + compact_margins +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 12))

plot_switches

# --- Plot B: Campanula handling time vs stage ---------------------------------
plot_camp_ht <- ggplot() +
  geom_jitter(data = camp_handling,
              aes(stage, handling_time, color = treatment),
              alpha = 0.25, size = 2, width = 0.2) +
  geom_line(data = emm_camp_ht,
            aes(stage, mean_ht, color = treatment, group = treatment),
            linewidth = 0.6, lineend = "round", position = pos_dodge) +
  geom_linerange(data = emm_camp_ht,
                 aes(stage, ymin = lower_ht, ymax = upper_ht, color = treatment),
                 linewidth = 1.1, lineend = "round", position = pos_dodge) +
  geom_point(data = emm_camp_ht,
             aes(stage, mean_ht, color = treatment),
             size = 3, position = pos_dodge) +
  scale_color_manual(values = treat_colors, labels = treat_labels, name = "Treatment") +
  coord_cartesian(ylim = c(0, NA)) +
  labs(x = NULL, y = "Handling time", title = "Campanula rotundifolia") +
  base_plot_theme + compact_margins +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 12),
        plot.title = element_text(size = 13))

plot_camp_ht

# --- Plot C: Hypochaeris handling time vs stage -------------------------------
plot_hypo_ht <- ggplot() +
  geom_jitter(data = hypo_handling,
              aes(stage, handling_time, color = treatment),
              alpha = 0.25, size = 2, width = 0.2) +
  geom_line(data = emm_hypo_ht,
            aes(stage, mean_ht, color = treatment, group = treatment),
            linewidth = 0.6, lineend = "round", position = pos_dodge) +
  geom_linerange(data = emm_hypo_ht,
                 aes(stage, ymin = lower_ht, ymax = upper_ht, color = treatment),
                 linewidth = 1.1, lineend = "round", position = pos_dodge) +
  geom_point(data = emm_hypo_ht,
             aes(stage, mean_ht, color = treatment),
             size = 3, position = pos_dodge) +
  scale_color_manual(values = treat_colors, labels = treat_labels, name = "Treatment") +
  coord_cartesian(ylim = c(0, NA)) +
  labs(x = NULL, y = " ", title = "Hypochaeris radicata") +
  base_plot_theme + compact_margins +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 12),
        plot.title = element_text(size = 13))

plot_hypo_ht

# --- Combined FigS1: switches (top) + handling time (bottom) ------------------
combined_FigS1 <- ggarrange(
  ggarrange(plot_switches,
            ncol = 1, labels = "A",
            common.legend = TRUE, legend = "right"),
  ggarrange(plot_camp_ht, plot_hypo_ht,
            ncol = 2, labels = c("B", "C"),
            common.legend = TRUE, legend = "none"),
  nrow = 2, heights = c(1, 1), align = "hv"
)

combined_FigS1

ggsave(
  here("bees", "figures", "FigureS1.jpg"),
  combined_FigS1,
  width = 12, height = 10, dpi = 300, scale = 0.9
)
