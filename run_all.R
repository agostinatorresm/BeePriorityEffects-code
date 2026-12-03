# ==============================================================================
# run_all.R  -  Reproduce every result, figure and table of the paper
#
# Torres A, Chen W-L, Hille Ris Lambers J, Waters S (2026). Experimental
# flowering order shapes priority effects in plant-pollinator interactions.
# Oikos, e12587. https://doi.org/10.1002/oik.12587
#
# Run from the project root (open BeePriorityEffects-code.Rproj first).
#
# Step 1 (optional): cleaning scripts (00_), raw data in bees|seeds/data/
#   -> cleaned data in bees|seeds/data_clean/. The cleaned files are already
#   included, so this step can be skipped (rebuild_from_raw <- FALSE).
# Step 2: models, figures (figures/), effect sizes and supplementary tables
#   (outputs/) for bees and seeds. The 02_ scripts source the 01_ scripts.
# Step 3: scientific_decisions.Rmd -> scientific_decisions.html (all numbers
#   in that report are computed from the data).
# ==============================================================================

library(here)

rebuild_from_raw <- TRUE

if (rebuild_from_raw) {
  source(here("bees", "code", "00_bee_data_clean.R"))
  source(here("seeds", "code", "00_seed_data_clean.R"))
}

source(here("bees", "code", "02_bee_supplement_tables.R"))   # runs 01_bee_data_analyses.R
source(here("seeds", "code", "02_seed_supplement_tables.R"))  # runs 01_seed_data_analyses.R

# Step 3: render the scientific-decisions report (needs the rmarkdown package)
rmarkdown::render(here("scientific_decisions.Rmd"), quiet = TRUE)

writeLines(capture.output(sessionInfo()), here("sessionInfo.txt"))
message("\nDone. See bees/ and seeds/ (figures/ and outputs/) and scientific_decisions.html.")
