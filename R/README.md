# Analysis code

Every script runs from the repository root, for example `Rscript R/analysis/results_v2.R`. They need R ≥ 4.4 and gstudio 1.17.0, plus these packages:

- **Analysis:** `dplyr`, `tidyr`, `igraph`, `mgcv`.
- **Figures:** `ggplot2`, `patchwork`, `ggrepel`, `scales`.
- **Case-study map:** `tidyverse`, `sf`, `rnaturalearth` and `rnaturalearthhires`.
- **Simulation scripts:** `diveRsity` and `pkgload`.

The simulation scripts load gstudio from a source checkout with `pkgload::load_all()`. Set `GG_GSTUDIO_DEV` to the checkout's path; `MC_CORES` sets the number of cores. The table, figure and case-study scripts use the installed gstudio.

Everything comes from the 100-lineage run described in Section S3.1: 25 demes of N = 100 diploids at 20 biallelic loci, a 2,000-generation *burn-in*, and seven branches to generation 4,000, run with `simulate_pop(engine = "matrix", mating = "wright_fisher", migration_model = "parental")`. The preprint's code and its 50-lineage simulations are archived on Zenodo; they are not in this repository.

## What can be rebuilt, and from what

| Starting point | What runs | Time |
|---|---|---|
| The tracked results in `data/derived/lineages_1170/` | Every table and figure of the manuscript and supplement (`analysis/`, `figures/`) | Seconds to a minute each |
| `data/case_study_arapat*.rda` and `data/derived/araptus_*.rda` | The case-study figure and tables | Seconds |
| `gstudio::arapat` | The case-study analyses themselves (`case_study/`) | Minutes |
| Seeds only | The simulations and the supplement reruns (`simulation/`) | Hours, on many cores |

The simulations are deterministic given their seeds. `data/derived/lineages_1170/gen_burnin_end/` holds the generation-2000 population of every lineage, so any branch can be rerun without repeating the *burn-in*.

Caches are written to `data/derived/lineages_1170/`, and git ignores them: the per-lineage results (`lineage_###.rds`), the genotype snapshots (`snapshots/`, about 200 MB) and every `*_cache/` folder. The run logs are in `data/derived/lineages_1170/logs/`.

## Layout

| Folder | Contents |
|---|---|
| `simulation/` | The 100-lineage run and the supplement reruns on its genotypes. Each script writes one result file into `data/derived/lineages_1170/`. |
| `analysis/` | Tables and values computed from those results: `results_v2.R` (main text), `supplement_v2_results.R` and `s8_kernels_results.R` (supplement), `supplement_v2_values.R` (values quoted in the supplement text), and `popgraph_null_validation_1170.R`. |
| `figures/` | One script per group of figures: `fig1_v2_gravity_field.R`, `results_v2_figures.R` (Figures 2–5), `supplement_v2_figures.R` (Figures S1–S4) and `fig_case_study_arapat.R` (Figure 6). |
| `case_study/` | *Araptus attenuatus*: the analysis, design-matched calibration and robustness checks. |

## Run order (from the seeds)

1. **The 100-lineage run**, in `simulation/`:
   - `lineages_1170.R` runs the *burn-in* and six branches. It analyses every census as it goes and writes `results.rda`. This takes about 2 hours on 13 cores.
   - `lineages_1170_sym050.R` adds the branch at 5 migrants per deme per generation (`results_sym050.rda`).
   - `lineages_1170_replay_S_nm.R` replays the runs for the per-deme source–sink scores and the `divMigrate` ratios (`replay_S_nm.rda`, about 30 minutes).
   - `lineages_1170_gamma_star.R` computes the per-graph bandwidth γ* (`gamma_star_sym025.rds`).
2. **Genotype snapshots.** `simulation/lineages_1170_snapshots.R` regenerates the genotypes every 50 generations from the seeds. It also checks that every rebuilt census reproduces the run's edge count.
3. **Supplement reruns** on the snapshots. These can run in any order:
   - `simulation/information_null_1170.R` (S3.3, Figure S1)
   - `simulation/permutation_nulls_1170.R` (S5.3; `SAMPLE=full` for the full sample, about 3.5 hours)
   - `simulation/bandwidth_sweep_1170.R`, then `simulation/bandwidth_kernels_1170.R` (S8)
   - `simulation/sampling_intensity_1170.R` (S10)
   - `case_study/araptus_design_calibration_1170.R`, then `analysis/popgraph_null_validation_1170.R` (S10.6)
4. **Tables and values.** `analysis/results_v2.R` writes `local/results_v2.md`. `analysis/supplement_v2_results.R` writes `local/supplement_v2_results.md`, and `analysis/s8_kernels_results.R` writes `local/s8_kernels_results.md`. `analysis/supplement_v2_values.R` prints the remaining values quoted in the supplement and saves `supplement_values.rds`.
5. **Figures.** Run the four scripts in `figures/`. Each figure goes to `media/v2/` with a CSV of the values it plots.
6. **Case study**, which needs no simulations. Run, in order:
   - `case_study/case_study_arapat.R`
   - `case_study/case_study_arapat_calibration.R`
   - `case_study/araptus_calibration_gamma1.R`, `case_study/araptus_gamma_sweep.R` and `case_study/araptus_northern_calibration.R`
   - `case_study/araptus_locus_jackknife.R`, then `case_study/araptus_degree_structure.R`
   - `case_study/araptus_heteroNe_null.R`

   Every null here comes from `gstudio::popgraph_null()`. Where Table S14 calls for per-site effective sizes, they come from `gstudio::tune_Ne()`.

## Figures

| Figure | File | Script |
|---|---|---|
| 1 | `media/v2/fig-1.png` | `figures/fig1_v2_gravity_field.R` |
| 2–5 | `media/v2/fig-2.png` … `fig-5.png` | `figures/results_v2_figures.R` |
| 6 | `media/fig-case-study-arapat.png` | `figures/fig_case_study_arapat.R` |
| S1, S2 | `media/v2/fig-S1.png`, `fig-S2.png` | `figures/supplement_v2_figures.R` |
| S3, S4 | `media/v2/fig-S5.png`, `fig-S6.png` | `figures/supplement_v2_figures.R` (the file names keep the preprint's numbering) |

## Tables

| Table | Script |
|---|---|
| 1 | Simulation settings (no computation) |
| 2 (false positives), 3 (detection by phase core) | `analysis/results_v2.R` |
| 4 (inference grid) | Text; the joint-detection counts come from `analysis/results_v2.R` |
| S1 | Notation (no computation) |
| S2 (identities) | Not reproduced by a current script. It was computed on 20 preprint-run graphs by a script now in the archive. |
| S3 (false positives by half of each branch), S4 (agreement of the two tests) | `analysis/results_v2.R` |
| S5 (bandwidth and kernels) | `analysis/supplement_v2_results.R` (γ sweep) and `analysis/s8_kernels_results.R` (fixed-global and perplexity kernels) |
| S6 (number of populations) | `analysis/supplement_v2_results.R` |
| S7 (*Araptus* calibration) | `case_study/case_study_arapat_calibration.R`; simulated design `case_study/araptus_design_calibration_1170.R`; generator check `analysis/popgraph_null_validation_1170.R` |
| S8 (*Araptus* bandwidth sweep) | `case_study/araptus_gamma_sweep.R` |
| S9 (*Araptus* calibration at γ = ½ and 1) | `case_study/case_study_arapat_calibration.R`, `case_study/araptus_calibration_gamma1.R` |
| S10–S13 (information content, locus jackknife) | `case_study/araptus_locus_jackknife.R`; northern component `case_study/araptus_northern_calibration.R` |
| S14 (nulls with diversity differences) | `case_study/araptus_heteroNe_null.R`, `case_study/araptus_degree_structure.R` |
| S15 | Summary of the case-study checks (no computation) |

The paper describing gstudio 1.17 has its own repository, [dyerlab/gstudio_1.17_note](https://github.com/dyerlab/gstudio_1.17_note).
