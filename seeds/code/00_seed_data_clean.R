# ==============================================================================
# 00_seed_data_clean.R  -  Clean raw seed production data
#
# Paper:   Torres A, Chen W-L, Hille Ris Lambers J, Waters S (2026).
#          Experimental flowering order shapes priority effects in
#          plant-pollinator interactions. Oikos, e12587.
#          https://doi.org/10.1002/oik.12587
#
# Input:   seeds/data/SeedData_combined.csv
# Output:  seeds/data_clean/seed_data.csv (+ .rds)
#
# Data note: in the raw file every bag-tracked row (Comments = "BAG1".."BAG14")
# is labelled Round = 2. Bags 1-9 belong to round 1 and bags 10-14 to round 2;
# round is corrected accordingly. Rows without a bag number keep the raw
# round label. Final counts: round 1 = 118 rows, round 2 = 76 rows.
# The Date column is the seed collection date, not the experimental round.
# ==============================================================================

library(tidyverse)
library(here)

# ==============================================================================
# 1. LOAD RAW
# ==============================================================================

seed_raw <- read.csv(here("seeds", "data", "SeedData_combined.csv"))

# ==============================================================================
# 2. FIX: round mislabeling for bagged rows
# ==============================================================================

table(seed_raw$Round)


seed_raw <- seed_raw |>
  mutate(
    bag_num = as.numeric(str_extract(Comments, "(?<=BAG)\\d+")),
    round_fixed = case_when(
      !is.na(bag_num) & bag_num <= 9  ~ 1,   # BAG1-BAG9  -> round 1
      !is.na(bag_num) & bag_num >= 10 ~ 2,   # BAG10-BAG14 -> round 2
      TRUE                             ~ Round # no bag: keep raw label as-is (unverified)
    )
  )

## --- Verification (run once, check before continuing) -------------------------
# Expected: round 1 = 118 rows, round 2 = 76 rows
table(seed_raw$round_fixed)
seed_raw |> filter(round_fixed != Round) |> nrow()   # expect: 63 (BAG1-BAG9 rows moved from round 2 to round 1)

# ==============================================================================
# 3. CLEAN
# ==============================================================================

seed_data_clean <- seed_raw |>
  select(
    species     = Species,
    date        = Date,
    treatment   = Treatment,
    round       = round_fixed,
    stage       = Stage,
    seed_number = X..of.Seeds,
    seed_weight = Weight.g.
  ) |>
  mutate(
    # raw dates are dd/mm/yyyy text (e.g. 25/11/2012); store as ISO yyyy-mm-dd
    date = as.Date(date, format = "%d/%m/%Y"),
    species = case_when(
      trimws(species) == "HypRad" ~ "Hypochaeris radicata",
      trimws(species) == "CamRot" ~ "Campanula rotundifolia"   # raw file also has "CamRot " (trailing space)
    ),
    treatment = case_when(
      as.character(treatment) == "1" ~ "cam_first",
      as.character(treatment) == "2" ~ "simult",
      as.character(treatment) == "3" ~ "hyp_first"
    ),
    flowering_order = case_when(
      species == "Campanula rotundifolia" & treatment == "cam_first" ~ "Early flowering",
      species == "Hypochaeris radicata"   & treatment == "hyp_first" ~ "Early flowering",
      treatment == "simult"                                           ~ "Simultaneous flowering",
      TRUE                                                            ~ "Late flowering"
    ),
    flowering_order = factor(
      flowering_order,
      levels = c("Early flowering", "Simultaneous flowering", "Late flowering")
    ),
    treatment = factor(treatment, levels = c("cam_first", "simult", "hyp_first")),
    round     = as.factor(round)
  )

## --- Verification: final round x treatment pattern -----------------------------
table(seed_data_clean$round, seed_data_clean$treatment)

# ==============================================================================
# 4. SAVE
# ==============================================================================

saveRDS(seed_data_clean, here("seeds", "data_clean", "seed_data.rds"))
write.csv(seed_data_clean, here("seeds", "data_clean", "seed_data.csv"), row.names = FALSE)
message("OK seed_data_clean saved: ", nrow(seed_data_clean), " rows")
message("  species: ", paste(unique(seed_data_clean$species), collapse = ", "))
