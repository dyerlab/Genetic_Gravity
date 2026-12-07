# Genetic Gravity: Extracting The Direction of Gene Flow From Population Graphs

**Rodney J. Dyer** · School of Life Sciences and Sustainability, Virginia Commonwealth University

📄 **[Read the manuscript](https://dyerlab.github.io/Genetic_Gravity/Dyer_GeneticGravity.html)** · [bioRxiv preprint](https://doi.org/10.64898/2026.11.28.769910) · [Supplementary Materials](https://dyerlab.github.io/Genetic_Gravity/Dyer_GeneticGravity_supplemental.html) · [gstudio Computer Note](https://dyerlab.github.io/Genetic_Gravity/computer_note/gstudio_1.17.html)

The site is rebuilt on every push to `main`.

---

## Summary

Winds, currents, river networks, source–sink gradients and range expansions all bias the direction of gene flow, yet most summaries of genetic connectivity are symmetric. *Genetic gravity* is an extension of Population Graphs that reads direction from conditional genetic covariance, without a demographic model or an assumption of equilibrium. Each edge is read from the neighborhoods of both populations it joins; the difference, $\Delta_{i\rightarrow j}$, is summarized as a source–sink score $S$ that orders populations from genetic sources to sinks. Two single-graph tests ask whether that ordering has a direction: a source–sink gradient test along a population-level covariate, and a comparison of directional (dcGD) and symmetric (cGD) isolation by graph distance. The method was evaluated with individual-based simulations of a 25-deme stepping stone (100 replicate lineages, 4,000 generations, gstudio 1.17.0) under five symmetric migration rates and two asymmetric scenarios, *Redistributed* and *Obstructed*, subsampled to test sampling intensity, and applied to the Sonoran Desert bark beetle *Araptus attenuatus*.

<p align="center">
  <a href="https://dyerlab.github.io/Genetic_Gravity/">
    <img src="media/v2/fig-1.png" width="85%" alt="One Population Graph at three bandwidths">
  </a>
</p>

## Key Findings

1. **A calibrated source–sink gradient test.** With a Moran spectral null built on each census's own Population Graph, the test held its nominal rate under symmetric migration: 1.5% at α = 0.05 in the *burn-in* and 2.1–3.5% across a 20-fold range of migration (0.25–5 migrants per deme per generation). Nulls that permute labels or rewire a single graph were anti-conservative.

   <p align="center"><img src="media/v2/fig-2.png" width="80%" alt="False-positive rates under symmetric migration"></p>

2. **Directional signal follows an *ascent* → *plateau* → *decay* sequence.** After migration becomes asymmetric, each lineage reorganizes (*ascent*), holds a stable directional structure (*plateau*), and in this closed, mutation-free system eventually loses the among-population variance needed to read it (*decay*). *Obstructed* lineages reached each phase boundary 1.8–2.1 times later than *Redistributed* ones, close to the two-fold difference in net bias. On the *plateau* the gradient test rejected in 55–57% of single censuses, and sources sat upstream in 99% of them.

   <p align="center"><img src="media/v2/fig-3.png" width="80%" alt="Source–sink score through time by deme and scenario"></p>

3. **Directional isolation by graph distance recovers structure that cGD loses.** Under asymmetric migration, standard isolation by graph distance weakened (R² 0.81 under symmetric migration, 0.64 on the *plateau*). Directional conditional genetic distance (dcGD) fit better (0.73), the directional model was preferred in 83–86% of *plateau* censuses, and 98–100% of detections recovered the imposed direction. Under strong drift the uncalibrated rule ΔR² > 0 fired in 6–16% of symmetric censuses, so the comparison needs a cutoff calibrated for the study's design.

   <p align="center"><img src="media/v2/fig-4.png" width="80%" alt="Standard and direction-aware IBGD by scenario"></p>

4. **The degree-neutral bandwidth (γ = ½) removes the topological floor.** At the local mean (γ = 1), degree explained 52–58% of the variance in $\Delta$ under symmetric migration, so hubs read as sources. At γ = ½ it explained 2–3%, and both tests were more powerful (*plateau* source–sink power 55–56% against 44%). γ = ½ was fixed on lineages 1–50 and held on lineages 51–100. One bandwidth for the whole graph, or SNE's perplexity calibration, stayed calibrated but lost most of the power.

5. **Population-level inference is robust; individual edges are not.** Between γ = 1 and ½, 22–28% of edges changed sign, but 99–100% of lineages placed the sources upstream on the *plateau* at every bandwidth from 0.25 to 1.41. Individual arrows have no calibrated test and are leads, not findings.

6. **Comparison with `divMigrate`.** The neighborhood weight $w_{j\mid i}$ matched the true migration matrix more closely than `divMigrate`'s *Nm* (Spearman ρ 0.52–0.56 vs. 0.41–0.46 under symmetric migration; 0.54 vs. 0.41–0.42 on the *plateau*), mainly by separating true corridors from pairs with no direct exchange. *Nm* oriented individual adjacent links slightly more often (65–69% vs. 62–63%), neither recovered the strength of the bias, and *Nm* became undefined as loci fixed, well before the Population Graph lost information.

   <p align="center"><img src="media/v2/fig-5.png" width="80%" alt="Agreement of gravity and divMigrate estimates with the true migration matrix"></p>

7. **Sampling intensity.** The number of populations sets the power of the source–sink test (with 30 individuals per population, 71% *plateau* power at 25 populations, 35% at 15 and 11% at 10). With only 10 individuals per population its false-positive rate rose to 8–11%, and graphs often fragmented (8–70%, against at most 10% with 30). The uncalibrated rule ΔR² > 0 becomes anti-conservative in small graphs, and a design-specific cutoff only holds when the null's migration is tuned to the observed differentiation.

   <p align="center"><img src="media/v2/fig-S6.png" width="80%" alt="Power and false-positive rates of both tests by sampling design"></p>

8. **Case study.** In *Araptus attenuatus*, the directional model recovered isolation by graph distance in the central component that the symmetric model missed (ΔR² = 0.20; significant against a cutoff calibrated for the study's design, one-sided p = 0.005). Its direction matched a southward expansion from the refugium, with the strongest sources beside it. The northern component showed strong isolation by distance but no directional signal.

   <p align="center"><img src="media/fig-case-study-arapat.png" width="80%" alt="Source–sink surfaces for the Araptus attenuatus Population Graph"></p>

## Software

Every method here is implemented in the R package [**gstudio**](https://github.com/dyerlab/gstudio) (version 1.17.0, archived at [Zenodo DOI added at tagging]): Population Graph construction, neighborhood weights at a chosen bandwidth, gravity and the source–sink score, dcGD, both directional tests, gravity-field plots and source–sink surfaces (exportable as rasters in graph or geographic space), and a generator of design-matched symmetric-migration data sets with diagnostics of sampling intensity for calibrating the tests.

```r
library(gstudio)
data(gravity)
plot(gravity_field(gravity))
```

## Building the PDFs

`make` builds all three PDFs in `pdf/` with pandoc and XeLaTeX: [`pdf/Dyer_GeneticGravity.pdf`](pdf/Dyer_GeneticGravity.pdf) (`make manuscript`), [`pdf/Dyer_GeneticGravity_supplemental.pdf`](pdf/Dyer_GeneticGravity_supplemental.pdf) (`make supplement`) and the Computer Note [`pdf/gstudio_1.17.pdf`](pdf/gstudio_1.17.pdf) (`make note`). `make clean` removes them.

## Reproducing the analyses

Every number in the manuscript and supplement comes from [gstudio](https://github.com/dyerlab/gstudio) 1.17.0 ([Zenodo DOI added at tagging]). The simulations are not stored: each of the 100 lineages is regenerated exactly from its seed (lineage seed 20261204 + 1000 × lineage), because the census analyses run with the random-number state preserved and never alter a run. Scripts are run from the repository root.

1. **Simulations.** `R/simulation/lineages_1170.R` runs the 100 lineages (2,000-generation *burn-in*, then six branches over generations 2001–4000; `simulate_pop(engine = "matrix", mating = "wright_fisher", migration_model = "parental")`), analyses every census as it goes and writes `data/derived/lineages_1170/results.rda`. `R/simulation/lineages_1170_sym050.R` adds the branch at 5 migrants per deme per generation, and `R/simulation/lineages_1170_replay_S_nm.R` replays the runs for the per-deme scores and `divMigrate` ratios. The runs are resumable and take several hours on multiple cores.
2. **Census genotypes for the supplement.** `R/simulation/lineages_1170_snapshots.R` regenerates the genotypes every 50 generations from the seeds. The supplement analyses read them: `information_null_1170.R` (S3), `permutation_nulls_1170.R` (S5), `bandwidth_sweep_1170.R` and `bandwidth_kernels_1170.R` (S8) and `sampling_intensity_1170.R` (S10) in `R/simulation/`, and `R/case_study/araptus_design_calibration_1170.R` (S10.6).
3. **Tables and figures.** `R/analysis/results_v2.R` and `R/figures/results_v2_figures.R` produce the main-text tables and Figures 2–5; `R/analysis/supplement_v2_results.R`, `R/analysis/s8_kernels_results.R` and `R/figures/supplement_v2_figures.R` produce the supplement tables and figures (`media/v2/`).
4. **Case study.** The *Araptus attenuatus* analyses in `R/case_study/` run from the package data set `arapat` alone, with design-matched nulls from `gstudio::popgraph_null()`.

The gstudio Computer Note is reproduced by `computer_note/R/note_arapat.R` (worked example) and `computer_note/R/note_simulator.R` (simulator checks, Figure 3), run from `computer_note/`.

## Repository layout

| Path | Contents |
| :--- | :--- |
| `GeneticGravity.md` | Main manuscript |
| `GeneticGravity_supplemental.md` | Supplementary Materials |
| `*.meta.yml` | Title and author metadata for the site build |
| `media/`, `media/v2/` | The figures used in the manuscript and supplement (`media/v2/` from the 100-lineage run) |
| `R/` | Analysis code: `simulation/`, `analysis/`, `case_study/` and `figures/` (see [`R/README.md`](R/README.md) for the run order and which script makes each table and figure) |
| `data/` | Case-study results (`case_study_arapat*.rda`) |
| `data/derived/` | Case-study checks (`araptus_*.rda`) and the 100-lineage results read by the table and figure scripts (`lineages_1170/`, with the generation-2000 populations and run logs) |
| `computer_note/` | The gstudio Computer Note: manuscript, script, data and figures |
| `Makefile`, `pdf/` | PDF build (pandoc filters and preambles) and built PDFs |
| `.github/workflows/publish.yml` | Builds and deploys the manuscript site |

## License

- **Code** is licensed under the GNU General Public License, version 3 or later ([`LICENSE`](LICENSE)). This covers `R/`, `computer_note/R/`, the `Makefile`, the pandoc filters and LaTeX preambles in `pdf/`, and `.github/`.
- **Everything else** is licensed under Creative Commons Attribution 4.0 International ([`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt)). That includes the manuscript, supplement and Computer Note text, the figures in `media/` and `computer_note/media/`, the built PDFs, and the data in `data/` and `computer_note/data/`.

The *Araptus attenuatus* genotypes come from Garrick et al. (2013) and are distributed with gstudio as `arapat`.
