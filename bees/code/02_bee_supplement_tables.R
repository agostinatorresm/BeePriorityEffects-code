# ==============================================================================
# 02_bee_supplement_tables.R  -  Supporting information Tables S1-S4
#
# Paper:   Torres A, Chen W-L, Hille Ris Lambers J, Waters S (2026).
#          Experimental flowering order shapes priority effects in
#          plant-pollinator interactions. Oikos, e12587.
#          https://doi.org/10.1002/oik.12587
#
# Sources bees/code/01_bee_data_analyses.R, then writes one Word table per
# bee foraging model: fixed effects (term, estimate, SE, z, p-value) and the
# bee_id random-intercept standard deviation.
# Output:  bees/outputs/Supplement_Tables_Bees.docx
# ==============================================================================

library(tidyverse)
library(broom.mixed)
library(flextable)
library(officer)
library(here)


# ==============================================================================
# 0. SOURCE MODEL SCRIPT
# ==============================================================================

source(here("bees", "code", "01_bee_data_analyses.R"))

# ==============================================================================
# 1. HELPERS
# ==============================================================================

clean_term_bee <- function(x) {
  replacements <- c(
    "(Intercept)"                    = "Intercept",
    "arrivalSimultaneous flowering"  = "Simultaneous flowering",
    "arrivalLate flowering"          = "Late flowering",
    "treatmentsimult"                = "Simultaneous",
    "treatmentcam_first"             = "Campanula early",
    "treatmenthyp_first"             = "Hypochaeris early",
    "stage"                          = "Stage ",
    "factor(round)2"                 = "Round"
  )
  for (pattern in names(replacements)) {
    x <- str_replace_all(x, fixed(pattern), replacements[[pattern]])
  }
  str_replace_all(x, ":", " x ")
}

fmt_p <- function(p) {
  case_when(is.na(p)   ~ "NA",
            p < 0.001  ~ "< 0.001",
            TRUE       ~ formatC(p, digits = 3, format = "f"))
}

get_fixed_df_bee <- function(model) {
  broom.mixed::tidy(model, effects = "fixed") |>
    transmute(
      Term      = clean_term_bee(term),
      Estimate  = round(estimate, 3),
      SE        = round(std.error, 3),
      z         = round(statistic, 2),
      `p-value` = fmt_p(p.value)
    )
}

get_random_sd <- function(model) {
  broom.mixed::tidy(model, effects = "ran_pars") |>
    filter(group == "bee_id") |>
    pull(estimate) |>
    round(3)
}

make_bee_flextable <- function(model) {
  flextable(get_fixed_df_bee(model)) |>
    theme_booktabs() |>
    bold(part = "header") |>
    align(align = "center", part = "header") |>
    align(j = 2:5, align = "center", part = "body") |>
    add_footer_lines(paste0("Random intercept bee_id: SD = ", get_random_sd(model),
                            "; n bees = ", length(unique(model$frame$bee_id)),
                            "; n observations = ", nobs(model))) |>
    autofit()
}

add_table_to_doc_bee <- function(doc, model, caption) {
  doc |>
    body_add_par(caption, style = "heading 2") |>
    body_add_flextable(make_bee_flextable(model)) |>
    body_add_par("", style = "Normal") |>
    body_add_break()
}

# ==============================================================================
# 2. TABLE SPECIFICATION
# ==============================================================================

table_specs <- list(
  list(model = model_freq_camp_arrival,
       caption = "Table S1a. Visit frequency ~ flowering order + round (Campanula rotundifolia; Tweedie GLMM)"),
  list(model = model_freq_hypo_arrival,
       caption = "Table S1b. Visit frequency ~ flowering order + round (Hypochaeris radicata; Tweedie GLMM)"),
  list(model = model_camp_stage_tw,
       caption = "Table S2a. Visit frequency ~ treatment x stage + round (Campanula rotundifolia; Tweedie GLMM)"),
  list(model = model_hypo_stage_tw,
       caption = "Table S2b. Visit frequency ~ treatment x stage + round (Hypochaeris radicata; Tweedie GLMM)"),
  list(model = model_switch_nb,
       caption = "Table S3. Interspecific switches ~ treatment + stage + round (stages B-D; negative binomial GLMM)"),
  list(model = model_camp_ht,
       caption = "Table S4a. Handling time ~ treatment x stage + round (Campanula rotundifolia; Gamma GLMM)"),
  list(model = model_hypo_ht,
       caption = "Table S4b. Handling time ~ treatment x stage + round (Hypochaeris radicata; Gamma GLMM)")
)

# ==============================================================================
# 3. BUILD DOCUMENT
# ==============================================================================

doc <- read_docx()
for (spec in table_specs) {
  doc <- add_table_to_doc_bee(doc, spec$model, spec$caption)
}
print(doc, target = here("bees", "outputs", "Supplement_Tables_Bees.docx"))

message("OK Supplement_Tables_Bees.docx saved with ", length(table_specs), " tables")
