# ==============================================================================
# 00_bee_data_clean.R  -  Clean raw bee foraging observations
#
# Paper:   Torres A, Chen W-L, Hille Ris Lambers J, Waters S (2026).
#          Experimental flowering order shapes priority effects in
#          plant-pollinator interactions. Oikos, e12587.
#          https://doi.org/10.1002/oik.12587
#
# Input:   bees/data/BeeForagingData_Round1.xlsx
#          bees/data/BeeForagingData_Round2.xlsx
# Output:  bees/data_clean/bee_data_long.csv (+ .rds)
#          one row per bee x stage x plant species
#
# Data notes (see README, "Known data issues"):
#  - Round1.xlsx also contains the 18 round-2 bees (duplicated in
#    Round2.xlsx). Rows are de-duplicated and round is assigned from the
#    observation month (August = round 1, September = round 2).
#  - The simultaneous treatment was run in round 2 only.
#  - Bees B5, B6, G5, G6 have 6/4/4/6 bouts instead of 5; kept as recorded.
#  - Bout duration for G2, stage A, was stored as a clock time (02:55) and
#    is set to 2.55 min.
#  - Treatment codes: 1 = cam_first, 2 = simult, 3 = hyp_first.
# ==============================================================================

library(tidyverse)
library(readxl)
library(here)

# here() anchors all paths to the project root (where the .Rproj file is,
# or the top-level folder containing a .git/ or here() sentinel file),
# regardless of which subfolder the script is run from or what your working
# directory happens to be set to. This avoids the classic "works on my
# machine" issue caused by setwd() or relative paths.

# ==============================================================================
# 1. LOAD RAW DATA
# ==============================================================================

bee_data1 <- read_excel(here("bees", "data", "BeeForagingData_Round1.xlsx")) |>
  filter(!if_all(everything(), is.na)) |>
  mutate(ForageDuration = as.numeric(ForageDuration))

bee_data2 <- read_excel(here("bees", "data", "BeeForagingData_Round2.xlsx")) |>
  filter(!if_all(everything(), is.na)) |>
  mutate(ForageDuration = as.numeric(ForageDuration))

## --- Date format check (run once, confirm before continuing) ------------------
# Real data type of the Date column in each file
class(bee_data1$Date)
class(bee_data2$Date)

# Sample of values, for visual inspection
head(bee_data1$Date, 10)
head(bee_data2$Date, 10)

# Any value that is NOT a real date (Date/POSIXct)? -- 0 rows expected;
# a proper Excel date type means there is no dd/mm vs mm/dd ambiguity
bee_data1 |> filter(!inherits(Date, "POSIXct") & !inherits(Date, "Date"))
bee_data2 |> filter(!inherits(Date, "POSIXct") & !inherits(Date, "Date"))

# Date range per file -- sanity check
# (August for round 1, September for round 2, no impossible dates like
# day 13 in mm/dd format, which would flag a misinterpretation)
range(bee_data1$Date)
range(bee_data2$Date)

# Any "impossible" date that would only make sense if day/month were
# swapped? (helps detect if read_excel misinterpreted something)
bee_data1 |> filter(lubridate::day(Date) > 12) |> select(Date, BeeNum, Stage)
bee_data2 |> filter(lubridate::day(Date) > 12) |> select(Date, BeeNum, Stage)

# Domain check: the experiment is known to have run only in August-September
# 2012. Any date outside that window would indicate a parsing error
# (e.g. a day/month swap silently producing a valid-but-wrong date) -
# 0 rows expected here.
bee_data1 |>
  filter(!(lubridate::year(Date) == 2012 &
             lubridate::month(Date) %in% c(8, 9))) |>
  select(Date, BeeNum, Stage)

bee_data2 |>
  filter(!(lubridate::year(Date) == 2012 &
             lubridate::month(Date) %in% c(8, 9))) |>
  select(Date, BeeNum, Stage)

## --- Rename columns to the naming convention used downstream -------------------
# All columns renamed to snake_case. Treatment keeps its original numeric
# codes (1/2/3) here; it gets recoded to cam_first/hyp_first/simult later in
# Section 2 - mapping verified empirically against known bees (see README,
# "Error in the original data dictionary" - Treatment 1 = cam_first,
# Treatment 3 = hyp_first; do NOT trust the species descriptions in that
# external doc for Treatment 1/3, they are swapped).
#
# A few columns have unclear or only partially documented meaning per the
# original data dictionary (see README for full detail):
#   - ob_hour ("I am not sure what this is" - per original author) - DROPPED below
#   - t ("time researcher determined foraging bout had ended" - method of
#     determination undocumented) - DROPPED below
#   - lf_spec (possibly "last foraged species" - flagged with "?" even by
#     the original author) - kept for now, do not use in analysis without
#     further confirmation

rename_cols <- c(
  date                = "Date",
  start_time          = "StartTime",
  ob_hour             = "ObHour",
  bee_id              = "BeeNum",
  treatment           = "Treatment",
  stage               = "Stage",
  p_camrot            = "PCamrot",
  p_hyprad            = "PHyprad",
  flower_cam          = "NCamrotFlowers",
  flower_hyp          = "NHypradFlowers",
  patch_size          = "PatchSize",
  n_camrot_individuals = "NCamrotIndividuals",
  n_hyprad_individuals = "NHypradIndivduals",   # sic: typo in source column name
  warmup              = "TimeUntilForagStarted",
  t                   = "T",                     # unclear meaning - confirm before use
  bout_duration       = "ForageDuration",
  visit_cam           = "NCamrotVisits",
  visit_hyp           = "NHypradVisits",
  lf_spec             = "LFSpec",                # unclear meaning - confirm before use
  switches            = "Switches"
)

bee_data1 <- bee_data1 |> rename(all_of(rename_cols))
bee_data2 <- bee_data2 |> rename(all_of(rename_cols))

## --- Fix column type mismatches --------------------------------------------------
# The raw files use the literal text "NA" (not a blank cell) as a missing
# value marker in several columns - readxl infers such a column as
# character wherever "NA" text appears, and numeric where it doesn't.
# Round1.xlsx and Round2.xlsx don't have "NA" text in exactly the same set
# of columns, so several columns end up as character in one file and
# numeric in the other, which breaks bind_rows() below.
#
# Fix: coerce every column that should be numeric to numeric in both files.
# as.numeric() converts the text "NA" into a real NA automatically. This
# covers every numeric column currently kept in the pipeline (start_time,
# p_camrot, p_hyprad, flower_cam, flower_hyp, patch_size,
# n_camrot_individuals, n_hyprad_individuals, bout_duration, visit_cam,
# visit_hyp, switches) - not just the one that happened to surface first
# as an error.

numeric_cols <- c("start_time", "p_camrot", "p_hyprad", "flower_cam", "flower_hyp",
                  "patch_size", "n_camrot_individuals", "n_hyprad_individuals",
                  "warmup", "bout_duration", "visit_cam", "visit_hyp", "switches")

bee_data1 <- bee_data1 |> mutate(across(all_of(numeric_cols), as.numeric))
bee_data2 <- bee_data2 |> mutate(across(all_of(numeric_cols), as.numeric))

## --- Manual fix: G2, stage A bout_duration ---------------------------------------
# In Round1.xlsx, this cell was stored as a clock time (02:55:00) instead of
# a decimal number - almost certainly a typo where "2:55" was typed instead
# of "2.55" and Excel auto-formatted it as a time. as.numeric() above would
# have converted this to a meaningless fraction-of-a-day value (or NA), not
# the intended duration.
#
# Cross-checked against the documented formula ForageDuration = T - warmup:
# this does NOT hold exactly in the raw data - it's off by a consistent
# +0.5 in 127/130 checked rows (T - warmup - 0.5 = ForageDuration
# everywhere else), which is not on its own precise enough to reconstruct
# this single missing value with confidence. Manually set to 2.55 per
# direct confirmation.

bee_data1 <- bee_data1 |>
  mutate(bout_duration = ifelse(bee_id == "G2" & stage == "A", 2.55, bout_duration))

## --- Drop unknown / unnecessary variables ---------------------------------------
# ob_hour and t: meaning not confirmed even in the original data dictionary
# (see README, "Columns with unclear meaning") - dropped rather than carried
# through unused.

bee_data1 <- bee_data1 |> select(-ob_hour, -t)
bee_data2 <- bee_data2 |> select(-ob_hour, -t)

# CONFIRMED (checked interactively): both files have Date as POSIXct,
# 0 rows with wrong type, and no impossible dates - since Excel stores
# real date values (not text), there is no dd/mm vs mm/dd ambiguity here.
# bee_data1 spans 2012-08-17 to 2012-09-20 (mixes genuine round 1 August
# bees with the round-2 September bees - see FIX below).
# bee_data2 spans 2012-09-05 to 2012-09-20 (round-2 bees only).

## --- FIX: row-level deduplication (not by bee_id) -------------------------------
## Round1.xlsx has the round-2 bees mixed in as near-duplicate rows of
## Round2.xlsx. Deduplicates on the columns used in analysis (keeping the
## Round1.xlsx copy on ties) rather than assuming which bee_id belongs to
## which round; round is then assigned from the date's month. See README
## for the NCamrotIndividuals discrepancy that led to excluding it from
## the dedup key.

dedup_key <- c("date", "bee_id", "treatment", "stage", "p_camrot", "p_hyprad",
               "flower_cam", "flower_hyp", "warmup", "bout_duration",
               "visit_cam", "visit_hyp", "switches")

bee_data <- bind_rows(bee_data1, bee_data2) |>
  distinct(across(all_of(dedup_key)), .keep_all = TRUE) |>
  mutate(
    round = case_when(
      lubridate::month(date) == 8 ~ 1,
      lubridate::month(date) == 9 ~ 2,
      TRUE ~ NA_integer_
    )
  )

## --- Verification (run once, check before continuing) -------------------------
nrow(bee_data)                                            # expect: 150 rows total
bee_data |> filter(is.na(round))                          # expect: 0 rows
bee_data |> count(round)                                  # expect: round 1 = 60, round 2 = 90
n_distinct(bee_data$bee_id[bee_data$round == 1])           # expect: 12
n_distinct(bee_data$bee_id[bee_data$round == 2])           # expect: 18

## --- Bout count check (informational only) -------------------------------------
bee_data |>
  count(bee_id) |>
  filter(n != 5)
# Expect exactly B5 (6), B6 (4), G5 (4), G6 (6) - see NOTE at top of file
# (working hypothesis: same bee used under two bee_id labels by mistake).
# Not confirmed; not fixed here.

# ==============================================================================
# 2. WIDE FORMAT – one row per bee × stage
# ==============================================================================
# Most columns are already renamed (date, bee_id, stage, warmup,
# bout_duration, switches, visit_hyp/cam, flower_hyp/cam) from the rename
# step above. This section only recodes Treatment into readable labels and
# derives colony from bee_id.
#
# p_camrot/p_hyprad are kept through the FIX/dedup step above (they're part
# of dedup_key) but dropped here in the final select() along with
# start_time, patch_size, n_camrot_individuals, n_hyprad_individuals, and
# lf_spec - not used downstream, and n_camrot_individuals in particular is
# known to disagree between the two source files (see README).

bee_data_wide <- bee_data |>
  mutate(
    treatment = case_when(
      as.character(treatment) == "1" ~ "cam_first",
      as.character(treatment) == "2" ~ "simult",
      as.character(treatment) == "3" ~ "hyp_first",
      TRUE ~ NA_character_
    ),
    colony    = str_extract(bee_id, "^[A-Za-z]+"),
    stage     = factor(stage,     levels = c("A","B","C","D","E")),
    treatment = factor(treatment, levels = c("cam_first","hyp_first","simult"))
  ) |>
  select(round, date, treatment, bee_id, colony, stage, warmup, bout_duration,
         switches, visit_hyp, visit_cam, flower_hyp, flower_cam)

## --- Verification: treatment x round pattern -----------------------------------
## Expect: simult only in round 2 (bees 5-6 per colony; a feature of the
## design).
table(bee_data_wide$round, bee_data_wide$treatment)

# ==============================================================================
# 3. LONG FORMAT – one row per bee × stage × plant species
# ==============================================================================

bee_data_long <- bee_data_wide |>
  pivot_longer(
    cols      = c(visit_hyp, visit_cam, flower_hyp, flower_cam),
    names_to  = c(".value", "plant_spp"),
    names_sep = "_"
  ) |>
  rename(visit_num = visit, flower_num = flower) |>
  mutate(
    flower_num = as.numeric(flower_num),
    visit_num  = as.numeric(visit_num),
    visit_num  = ifelse(flower_num == 0, NA, visit_num),    # no flowers -> NA
    
    # Foraging metrics
    freq          = visit_num / pmax(flower_num, 1),        # visits per flower
    freq_time     = freq / pmax(bout_duration, 1e-9),       # (visits/flower)/time
    freq_time_adj = ifelse(freq_time <= 0 | !is.finite(freq_time),
                           0.001, freq_time),               # adjusted for Gamma model
    handling_time = ifelse(!is.na(visit_num) & visit_num > 0,
                           bout_duration / visit_num, NA_real_), # time per visit
    
    # Relative phenology
    arrival = case_when(
      treatment == "hyp_first" & plant_spp == "hyp" ~ "Early flowering",
      treatment == "cam_first" & plant_spp == "cam" ~ "Early flowering",
      treatment == "hyp_first" & plant_spp == "cam" ~ "Late flowering",
      treatment == "cam_first" & plant_spp == "hyp" ~ "Late flowering",
      treatment == "simult"                          ~ "Simultaneous flowering",
      TRUE ~ NA_character_
    ),
    arrival = factor(arrival,
                     levels = c("Early flowering","Simultaneous flowering","Late flowering")),
    
    plant_spp = case_when(
      plant_spp == "cam" ~ "Campanula rotundifolia",
      plant_spp == "hyp" ~ "Hypochaeris radicata"
    )
  )

# ==============================================================================
# 4. SAVE
# ==============================================================================

saveRDS(bee_data_long, here("bees", "data_clean", "bee_data_long.rds"))
write.csv(bee_data_long, here("bees", "data_clean", "bee_data_long.csv"), row.names = FALSE)

message("OK bee_data_long saved: ", nrow(bee_data_long), " rows / ",
        n_distinct(bee_data_long$bee_id), " bees")