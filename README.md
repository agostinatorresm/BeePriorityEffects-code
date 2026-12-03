# Experimental flowering order shapes priority effects in plant–pollinator interactions

Data and R code for:

> Torres A, Chen W-L, Hille Ris Lambers J, Waters S (2026). Experimental flowering order shapes priority effects in plant–pollinator interactions. *Oikos* e12587. https://doi.org/10.1002/oik.12587

Data are also archived on Dryad: https://doi.org/10.5061/dryad.31zcrjf2n

## The experiment

Greenhouse experiment (University of Washington, Seattle, August–September 2012). Two co-flowering prairie forbs, *Hypochaeris radicata* and *Campanula rotundifolia*, were offered to individually marked *Bombus impatiens* workers in 40-flower arrays over five consecutive days (stages A–E). Three flowering-order treatments:

| Code | Treatment | Array composition across stages A → E |
|---|---|---|
| `cam_first` | *Campanula* flowers first | *Campanula* 40 → 30 → 20 → 10 → 0, *Hypochaeris* 0 → 10 → 20 → 30 → 40 |
| `hyp_first` | *Hypochaeris* flowers first | the reverse of `cam_first` |
| `simult` | simultaneous flowering | 20 + 20 at every stage |

30 bees (10 from each of three colonies, B, G and R) were used across two experimental rounds. `cam_first` and `hyp_first` were run in both rounds, and `simult` in round 2 only. Each bee foraged once per day. Visited flowers were bagged and their seeds counted and weighed.

## Repository structure

Each species folder is self-contained: raw data (`data/`), cleaned data (`data_clean/`), R scripts (`code/`), figures and outputs.

```
BeePriorityEffects-code.Rproj
run_all.R                          runs everything in order
scientific_decisions.Rmd / .html   data-handling and modelling decisions
bees/
  data/                            raw data: BeeForagingData_Round1.xlsx, _Round2.xlsx
  data_clean/                      bee_data_long.csv (output of 00_bee_data_clean.R)
  code/
    00_bee_data_clean.R            data/ -> data_clean/
    01_bee_data_analyses.R         models, Figure 2, Figure S1, effect sizes
    02_bee_supplement_tables.R     Tables S1-S4
  figures/
  outputs/
seeds/
  data/                            raw data: SeedData_combined.csv
  data_clean/                      seed_data.csv (output of 00_seed_data_clean.R)
  code/
    00_seed_data_clean.R           data/ -> data_clean/
    01_seed_data_analyses.R        models, Figure 3, effect sizes
    02_seed_supplement_tables.R    Tables S5-S6
  figures/
  outputs/
GraphicalAbstract/
```

## How to reproduce

1. Open `BeePriorityEffects-code.Rproj` in RStudio (paths use `here()`).
2. Install the packages (see below).
3. Run `source("run_all.R")`.

The cleaned data (`data_clean/`) are included, so the analysis scripts can be run directly. `run_all.R` first rebuilds them from the raw data with the `00_` scripts (set `rebuild_from_raw <- FALSE` to skip this step) and then runs all analyses.

| Output | Paper |
|---|---|
| `bees/figures/Figure2.jpg` | Fig. 2 (visit frequency) |
| `bees/figures/FigureS1.jpg` | Fig. S1 (switches and handling time) |
| `seeds/figures/Figure3.jpg` | Fig. 3 (seed number and seed weight) |
| `bees/outputs/effect_sizes_visit_frequency.csv` | % differences in visit frequency (Results) |
| `seeds/outputs/effect_sizes_seed.csv` | % differences in seed number and weight (Results) |
| `bees/outputs/Supplement_Tables_Bees.docx` | Tables S1-S4 |
| `seeds/outputs/Supplement_Tables_Seeds.docx` | Tables S5-S6 |

## Software

Analyses were run in R 4.5.0 with: tidyverse, readxl, here, glmmTMB, emmeans, DHARMa, performance, car, ggpubr, ggsignif, hrbrthemes, broom.mixed, openxlsx, flextable and officer.

```r
install.packages(c("tidyverse", "readxl", "here", "rmarkdown", "glmmTMB", "emmeans", "DHARMa",
                   "performance", "car", "ggpubr", "ggsignif", "hrbrthemes",
                   "broom.mixed", "openxlsx", "flextable", "officer"))
```

`run_all.R` writes the exact package versions used to `sessionInfo.txt`.

## Variables

### `bees/data_clean/bee_data_long.csv` (one row per bee × stage × plant species)

| Variable | Description |
|---|---|
| `round` | experimental round (1 = August 2012, 2 = September 2012) |
| `date` | observation date (yyyy-mm-dd) |
| `treatment` | `cam_first`, `hyp_first` or `simult` (see above) |
| `bee_id` | individual bee; the letter is the colony |
| `colony` | colony (B, G, R) |
| `stage` | day of the sequence (A–E) |
| `warmup` | time from release until the bee started foraging (min) |
| `bout_duration` | duration of the foraging bout (min) |
| `switches` | interspecific switches during the bout |
| `plant_spp` | focal plant species |
| `visit_num` | visits to the focal species (NA when it had no flowers in the array) |
| `flower_num` | flowers of the focal species in the array (*Hypochaeris*: flower heads) |
| `freq` | `visit_num / flower_num` (visits per flower) |
| `freq_time` | `freq / bout_duration` (visits per flower per min); response for visit-frequency models |
| `freq_time_adj` | `freq_time` with zeros set to 0.001; kept from an earlier Gamma model and not used in the final analyses |
| `handling_time` | `bout_duration / visit_num` (min per visit) |
| `arrival` | flowering order of the focal species: Early, Simultaneous or Late flowering |

### `seeds/data_clean/seed_data.csv` (one row per bagged, bee-visited flower or flower head)

| Variable | Description |
|---|---|
| `species` | plant species |
| `date` | seed collection date (yyyy-mm-dd), not the experimental date |
| `treatment` | `cam_first`, `hyp_first` or `simult` |
| `round` | experimental round (1, 2) |
| `stage` | stage at which the flower was visited (A–E; one row is `?` in the raw data) |
| `seed_number` | number of seeds |
| `seed_weight` | seed weight (g) |
| `flowering_order` | Early, Simultaneous or Late flowering for that species |

## Scientific decisions

All data-handling and modelling decisions (raw-data issues and their fixes, derived variables, model choices) are documented in [`scientific_decisions.html`](scientific_decisions.html), generated by `scientific_decisions.Rmd` (rendered at the end of `run_all.R`; every number in it is computed from the data). Download the HTML and open it in a browser to read it formatted.

## Known data issues (summary; handled in the `00_` scripts)

- **Round duplication.** `BeeForagingData_Round1.xlsx` also contains the 18 round-2 bees, which appear again in `BeeForagingData_Round2.xlsx`. Rows are de-duplicated and round is assigned from the observation month.
- **Extra or missing bouts.** Bees B5, B6, G5 and G6 (`simult`) have 6, 4, 4 and 6 bouts instead of 5. The rows are kept as recorded.
- **G2, stage A.** The bout duration was stored as a clock time (02:55) and is set to 2.55 min.
- **Seed round labels.** In the raw seed file every bag-tracked row is labelled round 2. Bags 1–9 are re-assigned to round 1 and bags 10–14 to round 2.
- **Treatment codes.** Raw codes are 1 = `cam_first`, 2 = `simult`, 3 = `hyp_first`. This mapping was checked against the raw data. An older data dictionary describes treatments 1 and 3 the other way round, and that description is wrong.
- **Bouts with no foraging.** Some stage-E bouts have `bout_duration` = 0 and `warmup` = 60 (the bee did not forage). A few `warmup` values are slightly negative as recorded. `warmup` is not used in any model.

## Licence

Code: MIT licence (see `LICENSE`). Data: CC0 1.0, as on Dryad.

## Contact

Agostina Torres, ETH Zürich, atorres@ethz.ch
