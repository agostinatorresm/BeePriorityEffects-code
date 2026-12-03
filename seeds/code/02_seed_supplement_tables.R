# ==============================================================================
# 02_seed_supplement_tables.R  -  Supporting information Tables S5-S6
#
# Paper:   Torres A, Chen W-L, Hille Ris Lambers J, Waters S (2026).
#          Experimental flowering order shapes priority effects in
#          plant-pollinator interactions. Oikos, e12587.
#          https://doi.org/10.1002/oik.12587
#
# Sources seeds/code/01_seed_data_analyses.R, then writes one Word table per
# seed model (term, estimate, SE, z, p-value).
# Output:  seeds/outputs/Supplement_Tables_Seeds.docx
# ==============================================================================

library(tidyverse)
library(broom.mixed)
library(flextable)
library(officer)
library(here)


# ==============================================================================
# 0. SOURCE MODEL SCRIPT
# ==============================================================================

source(here("seeds", "code", "01_seed_data_analyses.R"))

# ==============================================================================
# 1. HELPERS
# ==============================================================================

## --- Clean term names for display -------------------------------------------------

clean_term_seed <- function(x) {
  replacements <- c(
    "(Intercept)"                            = "Intercept",
    "flowering_orderSimultaneous flowering"  = "Flowering order (Simultaneous flowering)",
    "flowering_orderLate flowering"          = "Flowering order (Late flowering)",
    "round2"                                 = "Round"
  )
  for (pattern in names(replacements)) {
    x <- str_replace_all(x, fixed(pattern), replacements[[pattern]])
  }
  str_replace_all(x, ":", " x ")
}

## --- Fixed-effects table ---------------------------------------------------------

get_fixed_df_seed <- function(model) {
  broom.mixed::tidy(model, effects = "fixed") |>
    transmute(
      Term      = clean_term_seed(term),
      Estimate  = round(estimate, 3),
      SE        = round(std.error, 3),
      Statistic = round(statistic, 2),
      `p-value` = case_when(
        p.value < 0.001 ~ "< 0.001",
        TRUE             ~ formatC(p.value, digits = 3, format = "f")
      )
    )
}

## --- Build one flextable for a model (no random-effect block: none exist) -------

make_seed_flextable <- function(model) {
  flextable(get_fixed_df_seed(model)) |>
    theme_booktabs() |>
    bold(part = "header") |>
    align(align = "center", part = "header") |>
    align(j = 2:5, align = "center", part = "body") |>
    border_inner_v(part = "all", border = fp_border(width = 0)) |>
    autofit()
}

## --- Add a captioned table (with a page break after) to a Word doc --------------

add_table_to_doc_seed <- function(doc, model, caption) {
  doc |>
    body_add_par(caption, style = "heading 2") |>
    body_add_flextable(make_seed_flextable(model)) |>
    body_add_par("", style = "Normal") |>
    body_add_break()
}

# ==============================================================================
# 2. TABLE SPECIFICATION
# ==============================================================================
# Numbering follows the Supporting information of the published article.

table_specs <- list(
  list(model = model_camp_num, caption = "Table S5a. Seed number ~ flowering order + round (Campanula rotundifolia)"),
  list(model = model_hypo_num, caption = "Table S5b. Seed number ~ flowering order + round (Hypochaeris radicata)"),
  list(model = model_camp_w,   caption = "Table S6a. Seed weight ~ flowering order + round (Campanula rotundifolia)"),
  list(model = model_hypo_w,   caption = "Table S6b. Seed weight ~ flowering order + round (Hypochaeris radicata)")
)

# ==============================================================================
# 3. BUILD DOCUMENT
# ==============================================================================

doc <- read_docx()

for (spec in table_specs) {
  doc <- add_table_to_doc_seed(doc, spec$model, spec$caption)
}

print(doc, target = here("seeds", "outputs", "Supplement_Tables_Seeds.docx"))

message("OK Supplement_Tables_Seeds.docx saved with ", length(table_specs), " tables")