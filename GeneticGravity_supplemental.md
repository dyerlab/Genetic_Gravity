# Supplementary Materials

**Genetic Gravity: Extracting the Direction of Gene Flow from Population Graphs**

Rodney J. Dyer

These Supplementary Materials hold the derivations, simulation details and full results behind the main text. Items cited without "(main text)" are in this document. Terms follow the main text: a *lineage* is one of 50 independent *burn-in* histories, each continued under every forward scenario; a *census* is the Population Graph from one saved generation of a lineage; a *phase core* is the middle half of a lineage's *ascent*, *plateau* or *decay*; and the *informative horizon* marks the onset of *decay*. Unless stated otherwise, analyses use the degree-neutral bandwidth ($\gamma=\tfrac{1}{2}$).

- S1. Notation
- S2. The model: Markov properties, the asymmetry, the topological floor, the source–sink score, identities, source–sink surfaces
- S3. Simulations and phases: design, trend fitting, phase boundaries, information loss, the *Symmetric* baseline
- S4. Directional signal under asymmetric migration
- S5. Source–sink gradient test: details, calibration, detection, rejected nulls
- S6. Directional isolation by graph distance: procedure, fits, error rates
- S7. Specificity and agreement of the two tests
- S8. Bandwidth: sensitivity and per-graph tuning
- S9. Comparison with `divMigrate`
- S10. Sampling intensity: power, false positives and design-specific calibration; checks on the *Araptus attenuatus* case study
- S11. Recommendations for practice
- S12. Scope and limitations

## S1. Notation

Populations are centroids in multivariate genetic space. The $K\times K$ Euclidean distance matrix $D$ is double-centered with $H=I-\frac{1}{K}\mathbf{1}\mathbf{1}^{T}$ to give the covariance matrix $C=-\frac{1}{2}HD^{2}H$ (Dyer et al., 2004; Gower, 1966). An edge $e_{ij}$ is retained when its partial correlation (from $C^{-1}$) is significant, marking a dependency between $i$ and $j$ that intermediate populations cannot explain (Dyer & Nason, 2004). $N(i)$ is the neighbor set of node $i$ and $k_{i}=|N(i)|$ its degree. Symbols are listed in Table S1.

**Table S1.** Mathematical notation used throughout.

| Symbol                   | Description                                                  |
|:------------------------:|--------------------------------------------------------------|
|  $K$                     | Number of populations (strata)                               |
|  $N$                     | ==Census number of diploid individuals in a deme (simulations) or population== |
|  ==$N_e$==               | ==Size parameter of the Wright–Fisher generator used for the design-matched nulls: the number of diploids whose $2N_e$ gene copies are drawn each generation. Used only for those nulls and for the island-model expression $F_{ST}\approx1/(4N_em+1)$== |
|  ==$m$==                 | ==Per-generation migration rate; on the stepping stone, the fraction of a deme's individuals moving to a given neighbor. Migrants per deme per generation are $N\times m$, with census $N$== |
|  $L$                     | Number of loci                                               |
|  $D$                     | $K\times K$ matrix of inter-centroid Euclidean distances in genetic space  |
|  $C$                     | Double-centered covariance matrix derived from $D$           |
|  $H$                     | Idempotent centering operator  $I-\frac{1}{K}\mathbf{1}\mathbf{1}^{T}$ |
|  $G=\{V,E\}$             | Population Graph with vertex set $V$ and edge set $E$        |
| $N(i)$                   | Neighbor set of node $i$ in $G$                              |
| $k_{i}$                  | Topological degree of node $i$                               |
| $e_{ij}$                 | Symmetric edge weight between populations $i$ and $j$        |
| $b_{i}$                  | Local genetic-gravity bandwidth of the node $i$              |
| $w_{j\mid i}$            | Neighborhood weight: $j$'s weight in $i$'s neighborhood (a Gaussian stochastic-neighbor-embedding conditional probability) |
| $\Delta_{i\rightarrow j}$ | Gravity asymmetry along an edge, $w_{i\mid j}-w_{j\mid i}$; positive when $i$ is the source and $j$ the sink |
| $\Delta^{0}_{i\rightarrow j}$ | Topological (no-direction-limit) component of $\Delta_{i\rightarrow j}$, $1/k_{j}-1/k_{i}$ |
| $g_{i}$                  | Gravity of population $i$, $\sum_{j\in N(i)} w_{i\mid j}$ (total weight $i$ holds in its neighbors' neighborhoods) |
| $g_{i}-1$                | Source–sink balance of population $i$ ($>0$ source, $<0$ sink); sums to zero over the graph because $\sum_i g_i=K$ |
| $S_{i}$                  | Source-sink score: population scores whose pairwise differences best reproduce the gravity asymmetries, $S_{i}-S_{j}\approx\Delta_{i\rightarrow j}$; high $S$ = source |
| $n_{i}$                  | Orientation imbalance of population $i$: the number of its edges on which it is the upstream endpoint minus the number on which it is the downstream endpoint; the part of $\|E\|\bar{\Delta}$ reproduced by $S$ equals $\sum_i S_i n_i$ |
| $\bar{\Delta}$           | Mean gravity asymmetry over all retained edges, each written with $i$ upstream of $j$ along the hypothesized axis of flow, $\|E\|^{-1}\sum\limits_{(i,j)\in E}^{}\Delta_{i\rightarrow j}$; requires an axis, so it is used descriptively in the simulations only  |
| $p_{ij}$                 | Directional conditional genetic distance (dcGD), $e_{ij}\,w_{j\mid i}/(w_{j\mid i}+w_{i\mid j})$; shorter in the direction of gene flow |
| $\bar{C}_D$             | Mean degree centrality of the Population Graph, averaged over nodes |
| $s_{i}$                  | Strength (weighted degree) of node $i$, $\sum_{j\in N(i)}e_{ij}$ |
| $\gamma$                 | Bandwidth multiplier, $b_i=\gamma s_i/k_i$; $\tfrac{1}{2}$ degree-neutral, $1$ local mean |
| Degree share             | $R^2$ of $\Delta_{i\rightarrow j}$ on $\Delta^{0}_{i\rightarrow j}$: the share of the index set by node degree |
| $Nm$                     | `divMigrate`'s relative migration statistic (Alcalá et al., 2014; Sundqvist et al., 2016)==; an estimate from differentiation, not the product $N\times m$== |
| $D_G$                    | Graph diameter: longest shortest-path distance between any two nodes in the Population Graph |

## S2. The model

### S2.1 Markov properties of Population Graphs

A Population Graph is a Markov independence graph, and three of its properties (*global*, *pairwise*, and *local*) are salient to deriving direction from the topology. The *global* property states that populations joined by an edge ($A\leftrightarrow B$) are not genetically independent, whether through ongoing gene flow or recent common ancestry; once gene flow stops, drift and other processes move them toward independence. Populations joined only through others (e.g., $A\leftrightarrow B\leftrightarrow C$) are conditionally independent, $P(A,C\mid B)=P(A\mid B)P(C\mid B)$. Under the *pairwise* property, two non-adjacent populations are independent given *all* other populations, and each edge depends on all the data simultaneously, and adding or removing a population requires re-estimating the whole topology. That is what separates a Population Graph from pairwise estimators of structure: subsets of locales cannot be treated as independent units. Under the *local* Markov property (an extension of the *pairwise* property), each population is independent of the rest given its neighbors. An edge therefore records a direct relationship between two populations, given all sampled data.

### S2.2 Reading asymmetry, $w_{j\mid i}$

Each edge is read from both ends: $w_{j\mid i}$ from $i$'s neighborhood with bandwidth $b_i$, and $w_{i\mid j}$ from $j$'s with $b_j$. The neighborhoods differ, so the weights differ, and their difference is the gravity asymmetry,
$$
\Delta_{i\rightarrow j} = w_{i\mid j}-w_{j\mid i},
$$
$i$'s pull on $j$ minus $j$'s pull on $i$. When it is positive, $i$ holds more weight in $j$'s neighborhood than $j$ holds in $i$'s, and $i$ reads as the source. The asymmetry comes from the neighborhoods, not the edge. The bandwidth $b_i$ is $i$'s native distance scale and $w_{j\mid i}$ measures how near the edge is on that scale, so one edge weight $e_{ij}$ can be near from $i$'s side (large $b_i$) and far from $j$'s (small $b_j$). Bandwidth contrast alone does not identify the source; direction is read from $\Delta_{i\rightarrow j}$.

### S2.3 Bandwidth is not degree

$\Delta_{i\rightarrow j}$ is a deterministic function of the graph topology. The question is whether it carries biological direction or only topological position. Topology contributes even under symmetric migration; its contribution is largest at low-degree nodes and independent of gene flow. Directional gene flow also contributes through neighborhood scale, though not in the expected direction. Under asymmetric migration the source, not the sink, more often carries the smaller bandwidth (57–59% of edges at peak asymmetry): as a source exports its structure, its neighbors come to resemble it, shortening its edges and narrowing its kernel. Separately, and even under symmetric migration, the endpoint with the larger bandwidth tends to read as the source ($\Delta_{i\rightarrow j}>0$ when $b_i>b_j$), because a flatter kernel spreads weight away from the nearest neighbor. That is a property of the kernel, not of gene flow. The two effects oppose each other, so neither bandwidth alone sets direction; their combination with the edge distances does.

The split can be written down. When node $i$'s neighbor distances are equal, $w_{j\mid i}=1/k_{i}$ and the asymmetry reduces to a term set by degree alone,
$$
\Delta_{i\rightarrow j}^{0} = \frac{1}{k_{j}}-\frac{1}{k_{i}} = \frac{k_{i}-k_{j}}{k_{i} k_{j}},
$$
which is zero when the endpoints share the same degree, grows with the imbalance and is largest at low-degree nodes; a leaf ($k_{i}=1$, so $w_{j\mid i}=1$) is the extreme case. Writing $\Delta_{i\rightarrow j}=\Delta_{i\rightarrow j}^{0}+\delta_{i\rightarrow j}$, direction lives entirely in $\delta_{i\rightarrow j}$. It arises when a node's neighbor distances are unequal and, secondarily, from $b_{i}\ne b_{j}$ (it is non-zero even with one shared bandwidth); importantly, $\Delta_{i\rightarrow j}^{0}$ does not change with migration. The floor is itself a difference of population values, $\Delta^{0}_{i\rightarrow j}=S^{0}_{i}-S^{0}_{j}$ with $S^{0}_{i}=-1/k_{i}$, under which hubs read as sources and leaves as sinks, the pattern $S$ shows under symmetric migration at the local mean (main text). Every scenario branches from the same *burn-in* topology, so the floor cancels in any contrast with the *Symmetric* null in the simulation results (an inference noted to be unattainable in real data sets); a degree artifact cannot separate scenarios that share exactly the same topology, and the simulations compare against that null rather than against zero.

### S2.4 Least-squares source–sink score

The source–sink score (main text) minimizes
$$
\sum_{(i,j)\in E}\left(\Delta_{i\rightarrow j}-(S_{i}-S_{j})\right)^{2}.
$$
Let $B$ be the $|E|\times K$ edge–population incidence matrix, with $+1$ for each edge's first population and $-1$ for its second. The order does not matter, because reversing an edge negates both its row of $B$ and its $\Delta$. The objective is $\lVert \boldsymbol{\Delta}-BS\rVert^{2}$, with normal equations $B^{T}B\,S=B^{T}\boldsymbol{\Delta}$. $B^{T}B$ is the unweighted graph Laplacian $L$ (degrees on the diagonal, $-1$ for each edge), and the $i$th entry of $B^{T}\boldsymbol{\Delta}$ is $\sum_{j\in N(i)}\Delta_{i\rightarrow j}=g_i-1$, so
$$
S = L^{+}(\mathbf{g}-\mathbf{1}),
$$
where $L^{+}$ is the Moore–Penrose pseudoinverse. $L$ is singular, since adding a constant within a component changes no difference; the pseudoinverse centers each component at zero, so scores compare only within a component. Only 7 of 7,000 analyzed census graphs had more than one component. A fragmented empirical graph should be analyzed component by component, as in the *Araptus* case study.  The balance $g_i-1$ is the local signal and $S$ is its integral over the topology, the potential whose local imbalance is the gravity balance. This is the construction of HodgeRank, which recovers a global ranking from pairwise comparisons on a graph by projecting them onto gradient flows (Jiang et al., 2011).

What the fit leaves, $\Delta_{i\rightarrow j}-(S_i-S_j)$, is the *non-directional residual*: the circulating part of the asymmetries that no ordering of populations can reproduce, present where the graph has cycles. It is orthogonal to the fit, so the two shares of $\sum\Delta_{i\rightarrow j}^{2}$ add to one. At the degree-neutral bandwidth the residual holds a median 38% of $\sum\Delta_{i\rightarrow j}^{2}$ under *Symmetric* migration, 36–38% during *ascent*, 30–31% on the asymmetric *plateau* and 13% in *Redistributed* *decay* (censuses every 50 generations). The ordering therefore reproduces 60–70% of the edge-level variation, and more as direction builds. At the local mean the residual is a median 15–19% (*burn-in* 18.8%, *Symmetric* 19.1%, *Obstructed* 17.8%, *Redistributed* 14.7%; interquartile ranges within 8–23%), because the degree floor it carries is itself a difference of population values. On a tree, which has no cycles, the residual would be zero.

### S2.5 Identities

The identities in Table S2 were checked numerically, in the sign convention used throughout (higher = more of a source), on 20 census graphs: 10 *burn-in* graphs at generation 1999 and 10 *Redistributed* graphs at generation 2454.

**Table S2.** Identities of the neighborhood weights, gravity and source–sink score, with the largest absolute numerical error over the 20 graphs.

| Identity | Max. abs. error |
| :---- | :---: |
| Each population's neighborhood weights sum to one, $\sum_{j\in N(i)}w_{j\mid i}=1$ | $4\times10^{-16}$ |
| The source–sink balance is the sum of a population's edge asymmetries, $g_i-1=\sum_{j\in N(i)}\Delta_{i\rightarrow j}$ | $4\times10^{-16}$ |
| The balance sums to zero over the graph, $\sum_i(g_i-1)=0$ | $1\times10^{-15}$ |
| With one bandwidth $b$ shared by all populations, $\Delta_{i\rightarrow j}=K_{ij}\left(1/d_{j}-1/d_{i}\right)$, where $K_{ij}=\exp(-e_{ij}^{2}/2b^{2})$ and $d_{i}=\sum_{k\in N(i)}K_{ik}$ | $1\times10^{-16}$ |
| On a spanning tree the source–sink score reproduces every asymmetry (non-directional residual = 0) | $3\times10^{-15}$ |
| The part of $\|E\|\bar{\Delta}$ reproduced by $S$ equals $\sum_i S_i n_i$ | $7\times10^{-16}$ |

With one shared bandwidth, $w_{i\mid j}=K_{ij}/d_j$ and $w_{j\mid i}=K_{ij}/d_i$, so $i$ is the source for $j$ exactly when $d_i>d_j$, that is, when $i$'s neighbors are closer, more numerous, or both. Each asymmetry is then $K_{ij}$ times a difference of population values ($-1/d_i$ and $-1/d_j$), so an ordering weighted by $K_{ij}$ reproduces every asymmetry, and the unweighted fit that defines $S$ reproduces most of them. The telescoping identity follows from writing each edge upstream-first: summing $S_i-S_j$ over edges adds $S_i$ once for each edge on which $i$ is upstream and subtracts it once for each edge on which it is downstream.

### S2.6 Source–sink surfaces

In graph or geographic space, the surface is a Gaussian kernel-weighted (Nadaraya–Watson) average of the scores on a 140 × 140 grid spanning the populations, with a smoothing bandwidth of 1.2 times the median nearest-neighbor distance in that space. Because $S$ is centered within components, each cell draws only on the nearest component, and cells more than one bandwidth outside a component's convex hull are left empty. The smoother averages neighbors, so the surface at a population approximates its $S_i$ rather than reproducing it. Either the graph-space or the geographic version can be exported as a raster with gstudio.

## S3. Simulations and phases

### S3.1 Simulation design

The simulations are individual-based and follow Dyer (2007). Each replicate tracks $K=25$ demes of $N=100$ diploid individuals ==(census size)== scored at $L=20$ independently segregating, codominant, biallelic loci, intended to mimic SNP data sets increasingly found in population and landscape genetic studies. Replicates start from random allele frequencies; generations are discrete, mating is random within demes, migrants are drawn each generation from the migration matrix, and there is no mutation, so only migration and drift act. Every replicate first runs a 2,000-generation *burn-in* of symmetric stepping-stone migration ($m_{i\rightarrow i+1}=m_{i\leftarrow i+1}=0.025$; pairs are ordered $(i,i{+}1)$ and the arrow gives forward or reverse flow). Graph summaries such as mean degree centrality ($\bar{C}_D$) and diameter ($D_G$) stabilize sooner than $\Phi_{ST}$ or isolation by distance ($\hat{M}$; Dyer, 2007). Both were checked for stability at the end of the *burn-in*, and $\bar{C}_D$ and $D_G$ are reported with $\Delta_{i\rightarrow j}$ and $S$ for comparison. Fifty replicates give 50 independent *burn-in* histories (lineages). Genotypes were saved every five generations, and each census was converted into a Population Graph (Dyer & Nason, 2004), from which the neighborhood weights, asymmetries, source–sink scores, edge density, diameter and mean cGD were recorded.

### S3.2 Trend fitting for forward-phase metrics

A three-parameter exponential approach to equilibrium fits the *burn-in* well (Section S3.5). It fails for the forward phase: for *Redistributed* diameter and signed $\bar\Delta$, and for *Obstructed* diameter, the optimizer drove at least one parameter (usually the asymptote) far outside the observed range. The forward trajectories rise, hold and decline at different times in different lineages, and no single relaxation describes that. Forward trends are therefore generalized additive models, $y \sim s(\text{generation}, k=20) +$ $s(\text{replicate}, \text{bs}=\text{"re"})$, fit by REML (`mgcv`; Wood, 2017) to every forward-phase census. The smooth over generation follows the trend without a fixed functional form. The replicate random intercept keeps a few extreme replicates from driving the trend and is left out of the plotted prediction. The same model is used for all three forward scenarios.

### S3.3 Phase delineation

The goal was to separate simulation phases based on common population genetic parameters rather than on measures of Population Graph topology.

**End of *ascent*.** The $H_e$ gradient at each census is the slope of within-deme expected heterozygosity on deme index (interior demes 3–23), smoothed within each lineage by a penalized spline ($k=10$). *Ascent* ends when that gradient has completed 90% of its rise from the *burn-in* level. A rise counted as directional when it exceeded the 95th percentile of *Symmetric* rises, as it did in 46 of 50 *Redistributed* and 44 of 50 *Obstructed* lineages (4 of 50 *Symmetric* lineages against the other 49). The rest were held in *ascent* until *decay*; dating them from their 90% points instead changes no main-text rate by more than 4.3 percentage points.

**Onset of *decay*.** *Decay* begins when demes carry, on average, fewer than 4.5 polymorphic loci, the informative horizon of Figure S1 (i.e., the point beyond which fixation and homogenization leave little for classic population genetic inference). No *Symmetric* lineage crossed it, every *Redistributed* lineage did, and 6 of 50 *Obstructed* lineages did, all after generation 2900.

**Phase cores and sensitivity.** Main-text summaries use each lineage's phase core, the middle half of the interval between its boundaries; a phase still running at generation 2999 (39 of 44 *Obstructed* *plateaus*, every *decay*) uses the middle half of what was observed. Cores sharpen the contrast between phases (*plateau* source–sink rejection 65% and 45%, against 57% and 43% over full phases; directional detection 89% and 78%, against 85% and 76%). Ending *ascent* at 80% or 95% of the rise moved *Redistributed* *plateau* values by at most 3 percentage points and *Obstructed* rejection from 45% to 42%. A horizon at 6 loci lowered *plateau* rates by up to 7 points; at 8 the *plateau* largely disappears (median *Redistributed* length 325 to 112 generations; 48 of 50 *Obstructed* lineages reach *decay*). Under every variant, 97–100% of *plateau* lineages placed the sources upstream (median $r(S,x)$ −0.69 to −0.81), every *plateau* detection had a slope ratio below one, and every census flagged by both tests agreed on direction.

### S3.4 Information loss and the asymmetry signal

As lineages approach fixation, fewer loci stay polymorphic, and a graph built from fewer informative loci could show larger asymmetries for that reason alone. To separate the two, I rebuilt *Symmetric* graphs from random subsets of polymorphic loci, giving the asymmetry expected from information content at each level of remaining polymorphism, and evaluated every *Redistributed* census against that reference (Figure S1). At the degree-neutral bandwidth the null $\overline{|\Delta_{i\rightarrow j}|}$ is 1.07 times the *Symmetric* reference between 4.5 and 6 polymorphic loci per deme and 1.25 times between 3.5 and 4.5, so information loss inflates the index by more than about 10% only below about 4.5 loci (as at the local mean). The horizon depends on the reference: against the observed forward *Symmetric* level or the late *burn-in* level, rather than the fitted *burn-in* asymptote, it would sit at 6–8 loci. It is a heuristic marker, not a threshold of the system, and the main-text conclusions on *ascent* and the *plateau* hold with the horizon at 6 (Section S3.3). The same check applies to empirical data: rebuild the graph from random subsets of loci.

![](media/fig-information-null-v3.png)

**Figure S1.** Directional signal against information loss. Mean absolute (top) and signed (bottom) asymmetry (degree-neutral bandwidth) for every *Redistributed* census (points) against the mean number of loci polymorphic within demes. Black line and band: median and 90% range for *Symmetric* graphs rebuilt from random subsets of polymorphic loci, the values expected from information content alone. Dashed line: the informative horizon (4.5 polymorphic loci per deme).

### S3.5 *Symmetric* baseline

Under *Symmetric* migration, $\bar{C}_D$ falls and diameter rises to a plateau within the 2,000-generation *burn-in* and stays flat through the forward phase (Figure S2), so every replicate enters the asymmetric scenarios from an equilibrated, comparable topology. Mean $|\Delta_{i\rightarrow j}|$ relaxes more slowly (median 1,346 generations) and is still rising gently at the end of the *burn-in*, reflecting structure built by drift and migration with no direction. The signed mean stays near zero (forward $\bar{\Delta}=-0.0015$, 95% CI $-0.0029$ to $0.0000$), an order of magnitude below the asymmetric values. A small chance excess of downstream sources in the original lineages is examined in Section S7.1.

![](media/fig-isotropic-baseline-v2.png)

**Figure S2.** Stability of *Symmetric* Population Graphs: mean degree centrality $\bar{C}_D$, diameter (Dyer, 2007) and mean $|\Delta_{i\rightarrow j}|$ (degree-neutral bandwidth). Shading, ±1 SD across replicates. Red line, exponential approach to equilibrium, $y = y_\infty + (y_0 - y_\infty)e^{-t/\tau}$, fit to the *burn-in* and projected (dashed) across the forward phase; the vertical dashed line marks the end of the *burn-in*. The asymmetry fit has not reached its asymptote, so its projection runs slightly above the observed forward level.

The bandwidth sets how much of the topological floor the index carries. At the local mean, $S$ tracks the degree-only score under symmetric migration (median correlation with $S^0$ 0.78–0.83; 0.49 and 0.61 under *Redistributed* and *Obstructed* migration), so hubs read as sources and leaves as sinks without any directional gene flow. At the degree-neutral bandwidth the correlation is 0.01–0.06 under symmetric migration and −0.11 under both asymmetric scenarios. A pendant population (one connected to the topology with only one edge) has a neighborhood weight of 1, so it is a sink by construction; pendants were rare (under 1% of symmetric and 5–8% of asymmetric censuses), never the strongest source, and $r(S,x)$ on interior populations alone tracked the full value (correlation 0.84–0.92).

## S4. Directional signal under asymmetric migration

### S4.1 *Redistributed* phases

Every *Redistributed* lineage passes through all three phases within the window. In the 46 lineages with a directional rise, *ascent* ended at a median of generation 2332 (IQR 2267–2408) and the *plateau* lasted 325 generations; *decay* began at a median of 2674 (IQR 2634–2765). Across the three phase cores, $\bar{C}_D$ fell from 0.309 to 0.274 and 0.236 (*Symmetric* 0.315), and diameter, after a slight rise to 17.7 near generation 2230, fell from 15.8 on the *plateau* to 10.2 after the horizon (*Symmetric* 16.3) and 7.9 by the end. Mean $|\Delta_{i\rightarrow j}|$ rose from 0.049 (*Symmetric* 0.043) to 0.080 and 0.147. Sustained directional bias in connectivity in a closed system both makes gene flow asymmetric and homogenizes the metapopulation. Part of the late rise is information loss (Section S3.4); the *plateau* values are not inflated.

### S4.2 Directional balance vs. backflow suppression

*Obstructed* migration keeps the forward rate but halves the net bias (0.015 against 0.03) and lowers total migration flux (0.035 against 0.05), so it should pass through the same phases more slowly. It did (main text, Figure 2). *Ascent* ended a median 642 generations after onset (generation 2642, IQR 2544–2787) against 332, and the $\bar{\Delta}$ trend peaked near generation 2884 against 2493: by these and other measures, 1.8–2.8 times later, close to the two-fold difference in net bias, though total flux also differs. Diameter rose further (median 5.5 against 2.7 units per lineage) and held to about generation 2800. On the *plateau*, though, the two scenarios matched ($\bar{C}_D$ 0.270 against 0.274; mean $|\Delta_{i\rightarrow j}|$ 0.074 against 0.080; $\bar{\Delta}$ 0.030 against 0.034, positive in 98% of lineages). Net bias in migration rate sets the pace, not the strength of the signal. Only 6 *Obstructed* lineages reached *decay* by the end of the simulations (though all would be expected to do so with more generations), so *Obstructed* results cover *ascent* and the *plateau* only.

$\bar{\Delta}$ carries the imposed direction through *ascent* and the *plateau* in both scenarios (Figure S3): positive in 96–98% of lineages, with phase-core medians of 0.013–0.015 in *ascent* and 0.030–0.034 on the *plateau*. *Redistributed* $\bar{\Delta}$ then turns negative in 70% of lineages after the horizon (median $-0.020$; the trend crosses zero near generation 2776, individual lineages at a median of 2729 against a median horizon of 2674). Gene flow does not reverse: $r(S,x)$ stays negative in 98% of *plateau* and 86% of *decay* censuses, and the crossing comes from the graph's interior (Section S4.3).

![](media/fig-signed-asymmetry-v6.png)

**Figure S3.** Signed graph-mean asymmetry $\bar{\Delta}$ (degree-neutral bandwidth; positive when upstream populations are sources) under *Redistributed* and *Obstructed* migration, fit as in main-text Figure 2. Band, ±1 SD across replicates; dashed line, the *Symmetric* trend ($-0.0019$ to $-0.0008$). The strip gives the number of lineages in *ascent*, on the *plateau* or in *decay* at each census. The late *Redistributed* sign change coincides with lineages entering *decay* (Section S4.3).

### S4.3 Decomposition of the late sign change in $\bar{\Delta}$

The axis-oriented sum $|E|\bar{\Delta}=\sum\Delta_{i\rightarrow j}$ (edges written upstream-first) splits exactly into the part reproduced by $S$, $\sum_i S_i n_i$ (Sections S1, S2.5), and the non-directional residual; the reproduced part splits further into the terminal demes (1 and 25) and the interior. Computed for every census from generation 2254 to 2954 (Tables S3–S4), the *Redistributed* sign change coincides (within 50 generations) with that of the interior-edge sum in 97% of the 37 lineages that cross, and never with the residual or the terminal demes, which stay positive (0.4–1.0 and 0.7–1.6). Under *Obstructed* migration $|E|\bar{\Delta}$ stays positive (median 0.86 to 2.82). The change is an interior effect: the sum weights each $S_i$ by its orientation imbalance $n_i$, and as the interior rewires the $n$-weighted sum can change sign while the ordering of $S$ holds ($r(S,x)$ stays negative).

**Table S3.** Median components of $|E|\bar{\Delta}$ under *Redistributed* migration (degree-neutral bandwidth), by generation. Components are medians taken separately, so they need not sum exactly.

| Generation | $\|E\|\bar{\Delta}$ | Part reproduced by $S$ | Non-directional residual | Terminal demes | Interior | Interior edges only |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2254 | 2.04 | 1.33 | 0.71 | 0.69 | 0.50 | 1.43 |
| 2454 | 3.22 | 1.97 | 1.04 | 1.31 | 0.73 | 2.29 |
| 2604 | 2.61 | 1.84 | 0.87 | 1.39 | 0.46 | 2.37 |
| 2654 | 2.25 | 1.37 | 0.98 | 1.37 | 0.06 | 2.07 |
| 2704 | 1.42 | 0.76 | 0.90 | 1.44 | −1.57 | 1.21 |
| 2754 | 0.08 | −0.13 | 0.75 | 1.37 | −1.23 | 1.07 |
| 2804 | −1.10 | −1.53 | 0.80 | 1.56 | −3.23 | −0.65 |
| 2904 | −2.13 | −2.53 | 0.40 | 1.46 | −4.47 | −1.46 |
| 2954 | −3.58 | −4.69 | 0.48 | 1.30 | −5.79 | −3.12 |

**Table S4.** First zero crossing after generation 2400, from each lineage's smoothed series: the number of lineages (of 50) in which each component crosses, and the median (IQR) generation.

| Component | *Redistributed* | *Obstructed* |
| :---- | :---- | :---- |
| $\|E\|\bar{\Delta}$ | 37 — 2729 (2674–2824) | 6 — 2679 (2514–2870) |
| Part reproduced by $S$ | 40 — 2702 (2658–2809) | 6 |
| Interior | 43 — 2634 (2552–2769) | 17 |
| Interior edges only | 37 — 2759 (2664–2834) | 3 |
| Terminal demes | 1 — 2954 | 8 |
| Non-directional residual | 12 — 2912 (2872–2932) | 5 |

### S4.4 Source–sink scores through time

Under symmetric migration the terminal demes read as mild sinks, because they have fewer neighbors (median degree 6 against 8), and the interior is near neutral (median $r(S,x)$ 0.05). Once asymmetry is imposed the downstream end deepens into a sink within 200–400 generations and a band of sources forms near deme 3 (main text, Figure 3). It stays there under *Obstructed* migration. Under *Redistributed* migration it moves downstream after about generation 2600, to deme 11 by 2900–3000, as the lineage collapses from its upstream end, and the fraction of censuses with sources upstream falls from about 95% to 66% over the final 300 generations.

Figure S4 shows single censuses as an empirical graph would be drawn. Without direction, weak sources and sinks alternate and arrows point both ways. On the *plateau* there is one run from red upstream to blue downstream, with arrows on short edges pointing downstream; the *Redistributed* example is the gstudio data set `gravity`. After the horizon the *Redistributed* surface falls apart from its upstream end: demes 1–9 share one value of $S$ and arrows on long edges point back upstream.

![](media/fig-source-sink-examples-v3.png)

**Figure S4.** Four censuses as gravity-field plots (degree-neutral bandwidth): *Symmetric* (lineage 1, generation 2204), *Redistributed* *plateau* (lineage 4, generation 2504; the gstudio data set `gravity`, main-text Figure 1, here in deme order), *Obstructed* *plateau* (lineage 14, generation 2754) and *Redistributed* *decay* (lineage 6, generation 2904). The *Symmetric*, *Obstructed* and *decay* examples have the $r(S,x)$ closest to their sample median; the *Redistributed* *plateau* example has the strongest gradient of the 160 *plateau* phase-core censuses ($r(S,x)=-0.96$; median $-0.81$), so it is the clearest case, not a typical one. Demes run around a horseshoe from upstream (1, lower left) to downstream (25, lower right). Surface, arrows and a common color scale as in main-text Figure 1. Headings give $r(S,x)$, the sample median, the test $p$-value and the degree share.

## S5. Source–sink gradient test

### S5.1 Test details

The test asks whether source–sink scores change monotonically along a hypothesized covariate $x$, such as position along a suspected axis of flow, as they should if gene flow is differentially biased in one direction. A rejection says that a gradient exists, and the sign of $r(S,x)$ says which way it runs. The statistic is Spearman's $r(S,x)$, with $S$ at the degree-neutral bandwidth (main text); scores within $10^{-10}\max|S|$ of one another are tied before ranking, so floating-point near-ties do not decide the ranks. High $S$ marks a source, so $r(S,x)<0$ places the sources at low $x$ (upstream, when $x$ increases downstream). The null keeps the spectral power of $S$ on the census's own Population Graph: Moran spectral randomization (Wagner & Dray, 2015) on the kernel-weighted adjacency $\exp(-e_{ij}^{2}/2\bar b^{2})$, where $\bar b$ is the mean retained edge weight, with $B=999$ randomizations, two-sided at $\alpha=0.05$. Because the null reproduces the smoothness that $S$ inherits from drift on the graph, a rejection means a gradient along the covariate *beyond* what drift produces. Power is the rejection rate on the same census grid under the *Redistributed* and *Obstructed* scenarios, by each lineage's phase (main text; Section S3.3).

### S5.2 Calibration

False-positive rates come from 1,000 late *burn-in* censuses and 1,000 censuses of each symmetric forward scenario. At $\alpha=0.05$ the test rejected in 3.0% of *burn-in* censuses (lineage-clustered 95% CI 2.0–4.1%), 2.9% of the *Symmetric* forward phase and 2.9–4.2% across the drift gradient, with every upper limit at or below 5.8% (main text, Table 2; Table S5; Section S7.2). It was conservative at $\alpha=0.01$ (0.3–1.0%), false positives were spread across lineages (design effects 0.9–1.7), and $p$-values were close to uniform.

The choice of null matters. Permuting $S$ across populations rejected in 10.4–18.2% of censuses, and spectral randomization on the true stepping-stone adjacency in 5.4–7.3% (24–33% and 11–17% at the local mean). $S$ inherits its smoothness from the graph's topology, not the landscape, so the Population Graph is the safer basis for a spatial null. The 7 of 7,000 graphs with more than one component were randomized whole; excluding them changes no rate by more than 0.2 percentage points.

**Table S5.** False-positive rate of the source–sink gradient test under symmetric migration (degree-neutral bandwidth) at $\alpha$ = 0.01 / 0.05 / 0.10 for the spectral null on the census's own graph, and at $\alpha=0.05$ for plain permutation of $S$, spectral randomization on the true stepping-stone adjacency, and the graph spectral null at the local mean. 1,000 censuses per sample (*burn-in*: generations 1904–1999, every 5; forward: 2004–2954, every 50).

| Sample | Graph spectral null   $\alpha$ = 0.01 / 0.05 / 0.10 | Permutation, 0.05 | Stepping-stone spectral null, 0.05 | Local mean, graph spectral null, 0.05 |
| :---- | :---: | :---: | :---: | :---: |
| *Burn-in* | 0.004 / 0.030 / 0.056 | 0.104 | 0.054 | 0.046 |
| *Symmetric* | 0.005 / 0.029 / 0.059 | 0.138 | 0.058 | 0.062 |
| sym-mid | 0.010 / 0.042 / 0.076 | 0.177 | 0.065 | 0.051 |
| sym-low | 0.003 / 0.029 / 0.066 | 0.179 | 0.061 | 0.064 |
| sym-verylow | 0.008 / 0.032 / 0.061 | 0.182 | 0.073 | 0.038 |

### S5.3 Detection rates for the source–sink gradient test

Table S6 gives the rejection rate, median $r(S,x)$ and direction by scenario and phase, over full phases and phase cores.

**Table S6.** Source–sink gradient test by scenario and phase (degree-neutral bandwidth, $\alpha=0.05$): rejection rate, median $r(S,x)$, fraction of censuses with sources upstream, and fraction of lineages whose mean $r(S,x)$ is negative, over full phases and phase cores. Censuses every 50 generations, 2004–2954. The 6 *Obstructed* *decay* censuses (4 lineages) are not tabulated.

| Scenario | Phase | Window | Censuses (lineages) | Rejected | Median $r(S,x)$ | Censuses with sources upstream | Lineages with sources upstream |
| :---- | :---- | :---- | :---: | :---: | :---: | :---: | :---: |
| *Symmetric* | whole forward phase | — | 1,000 (50) | 2.9% | 0.05 | 42% | 38% |
| *Redistributed* | *ascent* | full | 375 (50) | 14.9% | −0.34 | 83% | 98% |
| *Redistributed* | *ascent* | core | 179 (50) | 14.5% | −0.38 | 91% | 98% |
| *Redistributed* | *plateau* | full | 328 (46) | 56.7% | −0.78 | 98% | 100% |
| *Redistributed* | *plateau* | core | 160 (46) | 65.0% | −0.81 | 98% | 100% |
| *Redistributed* | *decay* | full | 297 (50) | 29.3% | −0.43 | 85% | 100% |
| *Redistributed* | *decay* | core | 160 (50) | 26.2% | −0.38 | 86% | 98% |
| *Obstructed* | *ascent* | full | 707 (50) | 12.7% | −0.36 | 85% | 98% |
| *Obstructed* | *ascent* | core | 346 (50) | 10.4% | −0.39 | 92% | 96% |
| *Obstructed* | *plateau* | full | 287 (43) | 43.2% | −0.73 | 98% | 100% |
| *Obstructed* | *plateau* | core | 152 (42) | 45.4% | −0.73 | 99% | 100% |

In main-text Figure 3, $S$ was computed from every saved graph (every 5 generations in the last 100 generations of *burn-in*, every 10 in the forward phase), and the test was run every 50 generations in the forward phase. Each forward-phase point takes one census per lineage, so its 95% interval is binomial; each *burn-in* point pools five censuses per lineage into a 25-generation bin, so its interval is a bootstrap over lineages.

### S5.4 Permutation nulls for $\Delta_{i\rightarrow j}$

Before settling on the two tests (main text), I evaluated significance tests built directly on the asymmetry index against the same symmetric reference (the final 100 generations of *burn-in*; 1,000 censuses, 95,903 edges), with the index at the local mean ($\gamma=1$). None was usable.

- **Graph-level rewiring null** (mean $|\Delta_{i\rightarrow j}|$ against degree-preserving rewiring with shuffled edge weights). It rejected in no symmetric census and almost never under asymmetric migration (3.4% of *Redistributed* and 0.3% of *Obstructed* *plateau* censuses; 22% of *Redistributed* censuses after the horizon). Stepping-stone graphs are degree-assortative and locally smooth, so the observed graph sat a median 2.6–3.3 SD *below* the rewired null.
- **Edge-level label-permutation null** (individuals permuted among populations, graph refit on the fixed topology). Under symmetric migration 8.4% of edges were significant at $\alpha=0.05$, with excess $p$-values near both 0 and 1. Centering on the null mean removed the excess near 1 but raised the false-positive rate to 24.6%. Permuted, panmictic data flatten each node's kernel, so the null centers on the degree term $\Delta^{0}_{i\rightarrow j}=1/k_j-1/k_i$, whereas the observed $\Delta_{i\rightarrow j}$ averages about 0.65 of it. The null is also too narrow (16.0% false positives even on edges whose endpoints share a degree).
- **Sign-exchangeability null** (edge signs flipped independently, magnitudes fixed). Under symmetric migration one population-level ordering ($\Delta_{i\rightarrow j}\approx S_i-S_j$) reproduces a median 81% of $\sum\Delta_{i\rightarrow j}^2$, against 25% expected if signs were independent. Edges sharing a node are not exchangeable, and every sign- or node-permutation statistic tried, including permuting $S$ across nodes, was anti-conservative (14–100% false positives at $\alpha=0.05$; 24% for permuting $S$ alone).

The common cause is that $\Delta_{i\rightarrow j}$ and $S$ carry node-level structure (degree and bandwidth) and a drift-generated, spatially smooth trend that no null built by exchanging parts of one graph reproduces correctly. Two approaches get around it. Comparing directional and symmetric descriptions of isolation (main text) sidesteps the problem, because both descriptions carry the same node-level structure and only directional gene flow favors the directional one. A null that keeps the graph's spectral structure, Moran spectral randomization on the census's own Population Graph, also reproduces the smoothness directly: at the local mean it brings false positives on $S$ from 24–33% under plain permutation to 3.8–6.4%, better than randomizing on the true landscape adjacency (11–17%; Section S5.2, Table S5).

## S6. Directional isolation by graph distance (dIBGD)

### S6.1 Procedure

1. **Fit standard IBGD.** Estimate the Population Graph and regress all-pairs cGD (shortest paths over $e_{ij}$) on pairwise spatial separation $|dx_{ij}|$, giving $R^2_{cGD}$. If asymmetry is not suspected, stop here.
2. **Compute directional distances.** Form the directed graph with arc costs $p_{ij}$ (dcGD at the degree-neutral bandwidth; main text) and compute all-pairs directed shortest paths, so the distance from $i$ to $j$ can differ from that from $j$ to $i$.
3. **Fit the directional model.** Direction is needed on both sides of the regression: in the response (dcGD over ordered pairs $i\neq j$) and in the separation. A hypothesized axis of flow (downstream, a prevailing wind or current, an expansion front; here the stepping stone) makes each ordered pair *forward* ($j$ downstream of $i$) or *reverse*. The model $\text{dcGD}_{ij} \sim |dx_{ij}| + |dx_{ij}| \cdot r_{ij}$, with $r_{ij}=1$ for reverse pairs, gives separate forward and reverse slopes and a fit $R^2_{dcGD}$ adjusted for the extra slope.
4. **Compare the fits.** Judge $\Delta R^2 = R^2_{dcGD} - R^2_{cGD}$ against a cutoff simulated for the study's design (Section S10.3; main text; the simulation is in gstudio). At the full simulated design the uncalibrated rule $\Delta R^2>0$ held a near-nominal false-positive rate (Section S6.3) and was used directly. A result below the cutoff is an absence of evidence for asymmetry, not evidence of symmetry.
5. **Describe the asymmetry.** Where the directional fit is supported, $b_{fwd}/b_{rev}$ gives the direction and relative strength of isolation: a ratio below one means genetic distance accumulates more slowly downstream.

### S6.2 Isolation by graph distance by phase

The phases also show in the graph's main downstream use, isolation by graph distance (IBGD). Standard IBGD, the $R^2$ of cGD on $|dx|$, stays flat under *Symmetric* migration (median 0.80 over the forward phase) but weakens under asymmetry: under *Redistributed* migration from 0.78 in *ascent* to 0.63 on the *plateau* and 0.38 after the horizon, and under *Obstructed* migration from 0.78 to 0.68 on the *plateau* (main text, Figure 4, top). Part of the loss is directional structure that a model with separate forward and reverse dcGD slopes recovers. The $R^2$ gained by modeling direction (direction-aware minus direction-blind dcGD, against the same $|dx|$) sits at a floor of about 0.10 under *Symmetric* migration. Under *Redistributed* migration it rises from 0.31 in *ascent* to 0.52 on the *plateau* and falls to 0.34 after the horizon; under *Obstructed* migration it reaches 0.51 on the *plateau*, where most lineages stay through the end of the window.

The gain in Figure 4 (main text) is measured against direction-blind dcGD, not standard IBGD. Splitting each edge into two directional observations against one undirected distance adds scatter that one slope cannot absorb, so direction-blind dcGD fits much worse than cGD even under *Symmetric* migration (0.35 against 0.80; main text, Table 3), and the extra slope absorbs some noise, which is why the gain sits near 0.10 there. Under asymmetry, modeling direction recovers more than the loss (0.74 against 0.63 on the *Redistributed* *plateau*, 0.75 against 0.68 under *Obstructed* migration). The supported claim is narrower than "dcGD fits better than cGD": standard IBGD weakens under asymmetric gene flow, part of the loss is directional structure, and a direction-aware model exceeds the symmetric fit when, and largely only when, gene flow is asymmetric. That reversal is what makes the comparison a test. For ordinary isolation by distance, with no hypothesis about direction, cGD remains the right distance.

### S6.3 False positives and detection

Under symmetric migration the directional model rarely beat standard IBGD: in 2.6% of 1,000 late *burn-in* censuses (lineage-clustered 95% CI 1.0–4.6%) and 4.4% of 10,000 *Symmetric* forward censuses (2.8–6.1%), with median $\Delta R^2$ near $-0.28$. At these migration rates the rule $\Delta R^2>0$ is close to nominal without calibration. Under strong drift it is not: the rate rose to 12.2–14.6% (Table S7; Section S7.1) while the source–sink test stayed at 2.9–4.2%, so a directional fit there needs the source–sink test behind it. Requiring $b_{fwd}/b_{rev}<1$ post hoc would cut the *Symmetric* rate to 1.9% but the strong-drift rate only to 6.7–6.8%; because the rule was found in these data, it is reported, not adopted.

Under asymmetric migration the comparison tracked the phases: the directional model was preferred in 23–26% of *ascent*, 78–89% of *plateau* and 82% of *Redistributed* *decay* phase-core censuses, and every detection had a slope ratio below one (*plateau* medians 0.06 and 0.08, against 1.26 over all *Symmetric* censuses). A preferred symmetric fit is not evidence against asymmetry: 11–22% of *plateau* censuses still favored cGD. I rejected two other decision statistics. The gain from adding direction within dcGD is positive in 95% of *Symmetric* censuses, and the slope ratio (AUC 0.87–0.99) needs a simulation-specific threshold; I use the ratio to describe a detected asymmetry, not to test for one.

### S6.4 Detection rates for the directional isolation test

**Table S7.** Fraction of censuses in which the directional model (adjusted $R^2$, degree-neutral bandwidth) beats standard IBGD, by scenario and phase (full phase and phase core), with median $\Delta R^2$ and, among detections, the fraction with $b_{fwd}/b_{rev}<1$. Under symmetric migration the fraction is the false-positive rate; otherwise it is detection. Censuses every 5 generations (1,000 *burn-in*; 10,000 per symmetric forward scenario). The *Obstructed* *decay* row rests on 6 lineages.

| Scenario | Window or phase | Censuses | Directional model preferred | Median $\Delta R^2$ | Slope ratio < 1 among detections |
| :---- | :---- | :---: | :---: | :---: | :---: |
| *Burn-in* (symmetric) | 1904–1999 | 1,000 | 2.6% | −0.287 | 27% |
| *Symmetric* | 2004–2999 | 10,000 | 4.4% | −0.272 | 43% |
| sym-mid (symmetric) | 2004–2999 | 10,000 | 6.9% | −0.259 | 47% |
| sym-low (symmetric) | 2004–2999 | 10,000 | 12.2% | −0.213 | 55% |
| sym-verylow (symmetric) | 2004–2999 | 10,000 | 14.6% | −0.192 | 46% |
| *Redistributed* | *ascent*, full / core | 3,534 / 1,793 | 28.6% / 26.1% | −0.126 / −0.127 | 98.7% / 100% |
| *Redistributed* | *plateau*, full / core | 3,262 / 1,640 | 84.5% / 89.1% | 0.108 / 0.120 | 100% / 100% |
| *Redistributed* | *decay*, full / core | 3,204 / 1,584 | 80.3% / 81.6% | 0.106 / 0.109 | 99.9% / 100% |
| *Obstructed* | *ascent*, full / core | 6,876 / 3,459 | 25.8% / 22.8% | −0.130 / −0.130 | 99.0% / 100% |
| *Obstructed* | *plateau*, full / core | 3,044 / 1,513 | 75.6% / 77.9% | 0.079 / 0.081 | 100% / 100% |
| *Obstructed* | *decay*, full | 80 | 82.5% | 0.117 | 100% |

## S7. Specificity and agreement of the tests

### S7.1 Differentiation without direction

The index should respond to the direction of gene flow, not the amount of structure. Symmetric scenarios at lower migration (0.010, 0.005 and 0.0025 per direction, or 1.0, 0.5 and 0.25 migrants per deme per generation, against 0.025 and 2.5; main text, Table 1) raise mean cGD from 3.73 to 5.53, 7.14 and 9.55 without imposing a direction.

- **Source–sink test** (1,000 censuses per arm): 4.2%, 2.9% and 3.2% false positives, against 2.9% for the *Symmetric* forward phase.
- **Directional isolation comparison** (10,000 censuses per arm): 6.9% (sym-mid; 95% CI 4.2–10.1%), 12.2% (sym-low; 7.9–17.1%) and 14.6% (sym-verylow; 9.6–20.3%), although median $\Delta R^2$ stayed negative. Standard IBGD weakens as drift rises (median $R^2_{cGD}$ 0.74, 0.64, 0.57), so the directional description wins more often. These false detections cluster in a few lineages (up to 54–81%) and point in either direction (slope ratio above one in 45–54%): drift-generated structure, not the imposed direction.

The original lineages carried a small chance excess of downstream sources, opposite to the imposed direction: $r(S,x)>0$ in 33 of 50 *burn-in* lineages ($p=0.033$; 36 at the local mean, $p=0.003$) and 31 of 50 in the *Symmetric* forward phase ($p=0.12$). Mirroring deme labels reverses it exactly, and it did not recur in a second, independent set of 50 lineages (23 and 27 of 50, both $p=0.67$). The simulation's migration and mating steps do not produce it: one generation of the migrate–mate–resample cycle from each saved *burn-in* state (20 runs per state) drew 50.4% of neighboring-deme parents from upstream (95% CI 50.0–50.8%), with balanced immigrants (50.3%) and equal gamete contributions (1.99 against 1.98; $p=0.39$).

### S7.2 Lineage-clustered intervals for false-positive rates

Censuses from one lineage share its history and are not independent replicates. Every false-positive rate therefore also has a lineage-clustered 95% interval: the 50 lineages were resampled with replacement 10,000 times and the rate recomputed (percentile interval). The design effect is the ratio of the bootstrap variance to the binomial variance that treats censuses as independent (Table S8).

**Table S8.** False-positive rates (%) with lineage-clustered 95% intervals (degree-neutral bandwidth): source–sink test at $\alpha=0.05$, directional isolation comparison ($\Delta R^2>0$), and the post hoc rule ($\Delta R^2>0$ with $b_{fwd}/b_{rev}<1$), in the original and fresh lineages. Design effects 0.9–1.7 (source–sink) and 3–60 (directional isolation).

| Lineages | Sample | Source–sink | $\Delta R^2>0$ | Post hoc rule |
| :---- | :---- | :---: | :---: | :---: |
| Original | *Burn-in* | 3.0 (2.0–4.1) | 2.6 (1.0–4.6) | 0.7 (0.0–1.9) |
| Original | *Symmetric* | 2.9 (2.0–3.9) | 4.4 (2.8–6.1) | 1.9 (0.8–3.2) |
| Original | sym-mid | 4.2 (2.8–5.8) | 6.9 (4.2–10.1) | 3.2 (1.3–5.8) |
| Original | sym-low | 2.9 (1.7–4.3) | 12.2 (7.9–17.1) | 6.7 (3.3–10.8) |
| Original | sym-verylow | 3.2 (2.1–4.4) | 14.6 (9.6–20.3) | 6.8 (3.0–11.4) |
| Fresh | *Symmetric* | 4.2 (3.0–5.5) | 4.4 (1.8–7.5) | — |
| Fresh | sym-low | 6.5 (4.5–8.7) | 6.2 (4.3–8.1) | — |

At the local mean the source–sink rates were 3.8–6.4% (clustered intervals 2.2–8.2%) and the directional isolation rates 1.9–14.3%, with the *Symmetric* forward phase at 4.1% (2.7–5.7%).

### S7.3 Agreement between the two tests

Main-text Table 4 shows how to interpret the four combinations of outcomes from the two tests. The tests flagged partly different censuses: on the *plateau*, 61% (*Redistributed*) and 44% (*Obstructed*) of censuses flagged by either were flagged by both, against 18–31% in *ascent* and 26% in *Redistributed* *decay* (Table S9). Every census flagged by both, in every phase of both asymmetric scenarios, agreed on direction (226 of 226); under symmetric migration joint detections were rare (2 in the *Symmetric* forward phase).

**Table S9.** Census-level agreement of the two tests (degree-neutral bandwidth) by scenario and phase core. \"Both / either\": fraction of censuses flagged by either test that both flagged. \"Same direction\": joint detections with $r(S,x)<0$ and $b_{fwd}/b_{rev}<1$. Censuses every 50 generations (*burn-in* every 5). The *Obstructed* *decay* row rests on 3 censuses.

| Scenario | Phase | Censuses | Both | Source–sink only | $\Delta R^2$ only | Neither | Both / either | Same direction |
| :---- | :---- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Redistributed* | *ascent* | 179 | 18 | 8 | 33 | 120 | 0.31 | 18/18 |
| *Redistributed* | *plateau* | 160 | 94 | 10 | 50 | 6 | 0.61 | 94/94 |
| *Redistributed* | *decay* | 160 | 36 | 6 | 95 | 23 | 0.26 | 36/36 |
| *Obstructed* | *ascent* | 346 | 19 | 17 | 68 | 242 | 0.18 | 19/19 |
| *Obstructed* | *plateau* | 152 | 59 | 10 | 64 | 19 | 0.44 | 59/59 |
| *Obstructed* | *decay* | 3 | 1 | 1 | 1 | 0 | (0.33) | 1/1 |
| *Symmetric* | whole forward phase | 1,000 | 2 | 27 | 37 | 934 | 0.03 | 1/2 |
| *Burn-in* | generations 1904–1999 | 1,000 | 1 | 29 | 25 | 945 | 0.02 | 0/1 |

## S8. Bandwidth

### S8.1 Bandwidth sensitivity

I recomputed $\Delta$ on the forward-phase censuses under four alternatives to the degree-neutral reference: the local mean ($\gamma=1$), a sharper kernel ($\gamma=\tfrac{1}{4}$), a fixed global bandwidth (the mean retained edge weight for every node), and a perplexity search (t-SNE-style; van der Maaten & Hinton, 2008). I also swept the local mean by a multiplier, $b_i(\gamma)=\gamma\,s_i/k_i$, from 0.25 to 2 and to both limits, rerunning both tests with the same null draws at each value. The sweep describes the method; it was not used to choose a bandwidth.

Edge-level direction of asymmetry is fragile; the aggregate inference across the topology is not (Table S10). On the *plateau* the alternatives agree with the reference on the sign of 70–89% of edges (signed rank $\rho=0.36$–0.71; 0.52 for the local mean, which reverses about one edge in four), while $\bar{\Delta}$ keeps its sign in 82–97% of censuses. Every alternative kept the source–sink test calibrated (1.1–5.7%; Table S11). The degree-neutral reference was the most powerful (64% and 47% *plateau* rejection), ahead of the local mean (46% and 36%) and $\gamma=\tfrac{1}{4}$ (36% and 28%), and all three placed the sources upstream in every lineage. The non-local kernels cut power to 3–18% and, after entering the *decay* phase, reversed the direction in most *Redistributed* lineages (upstream in 16–20%, against 78–98% for the local kernels). The signal is carried by which of a population's neighbors are close; a kernel that ignores each population's neighborhood lets degree dominate $S$.

**Table S10.** Edge-level agreement of $\Delta_{i\rightarrow j}$ under each alternative bandwidth with the degree-neutral reference, pooled over the two asymmetric scenarios (phase cores; censuses every 50 generations; *ascent* 525, *plateau* 312, *decay* 163): fraction of edges with the same sign, Spearman $\rho$ of signed and absolute $\Delta_{i\rightarrow j}$, and fraction of censuses whose $\bar{\Delta}$ keeps its sign. Cells give the *plateau*, with *ascent* and *decay* in parentheses.

| Bandwidth | Same sign | Rank ρ (signed) | Rank ρ (\|Δ\|) | Δ̄ sign kept |
| :---- | :---: | :---: | :---: | :---: |
| Local mean ($\gamma=1$) | 77% (73%, 80%) | 0.52 (0.49, 0.72) | 0.32 (0.30, 0.55) | 97% (86%, 89%) |
| Sharper ($\gamma=\tfrac{1}{4}$) | 89% (86%, 92%) | 0.71 (0.66, 0.84) | 0.58 (0.59, 0.73) | 96% (86%, 88%) |
| Fixed global | 70% (66%, 75%) | 0.36 (0.40, 0.57) | 0.45 (0.40, 0.58) | 82% (76%, 85%) |
| Perplexity | 76% (74%, 75%) | 0.45 (0.49, 0.54) | 0.47 (0.54, 0.41) | 94% (85%, 90%) |

**Table S11.** The source–sink test with $S$ recomputed under each bandwidth, null unchanged. *Symmetric*: false-positive rate ($\alpha=0.05$, 1,000 censuses). *Plateau* phase cores (160 *Redistributed* and 152 *Obstructed* censuses): rejection rate / median $r(S,x)$ / fraction of lineages with sources upstream. Every row uses the same fresh null draws, so the reference differs slightly from Table S6 (63.7% and 47.4% here, against 65.0% and 45.4%).

| Bandwidth | *Symmetric* FPR | *Redistributed* *plateau* | *Obstructed* *plateau* |
| :---- | :---: | :---: | :---: |
| Degree-neutral ($\gamma=\tfrac{1}{2}$, reference) | 2.7% | 64% / −0.81 / 100% | 47% / −0.73 / 100% |
| Local mean ($\gamma=1$) | 5.7% | 46% / −0.80 / 100% | 36% / −0.73 / 100% |
| Sharper ($\gamma=\tfrac{1}{4}$) | 1.1% | 36% / −0.54 / 100% | 28% / −0.47 / 100% |
| Perplexity | 3.7% | 18% / −0.48 / 91% | 12% / −0.35 / 83% |
| Fixed global | 4.0% | 3% / −0.13 / 63% | 6% / −0.16 / 67% |

Over the sweep (full phases, so values run below phase-core values), source–sink *plateau* power peaked at $\gamma=0.5$–0.71 (55–56% *Redistributed*, 44–46% *Obstructed*), against 40% and 32% at the local mean and 7–9% at $\gamma=2$ (Figure S5). False positives stayed at or below 6.7% at every finite $\gamma$ and became conservative at $\gamma\le 0.5$. Degree explained 2–4% of the variance in $\Delta_{i\rightarrow j}$ at $\gamma\le 0.5$, 50% at 1 and 94% at 2, and the chance excess of Section S7.1 appeared only at $\gamma\ge 1$, so it is dominated by the degree term. The fit of $S_i-S_j$ to $\Delta_{i\rightarrow j}$ rises with $\gamma$ to 1.00 in the flat limit, where the index is pure topology, so it cannot guide the choice. The directional comparison also peaked near $\gamma=0.5$ (83% and 77% detection) but was least calibrated under strong genetic drift (11.7–16.0% at 0.5–0.71); $\gamma=0.25$ was both powerful (74% and 63%) and better calibrated (7.1–8.6%). The nearest-neighbor limit was unusable for dcGD (15–18% false positives). Lineage-level direction was the most stable quantity: 95–100% of lineages placed the sources upstream at every $\gamma$ from 0.25 to 1.41, while 22–28% of edges changed sign between $\gamma=1$ and 0.5.

![](media/fig-bandwidth-gamma-sweep-v4.png)

**Figure S5.** The method as the local-mean bandwidth is rescaled, $b_i(\gamma)=\gamma\,s_i/k_i$ (log scale), with the nearest-neighbor (NN) and flat ($S$ = degree alone) limits at the edges; solid line, $\gamma=1$; dashed, $\gamma=0.5$. (a) Source–sink false-positive rate on each symmetric sample (dotted, 5%). (b) Source–sink *plateau* power. (c) Median $|\text{cor}(S,k)|$. (d) Directional isolation: $\Delta R^2>0$ on symmetric samples and on the *plateau*. (e) Lineages placing sources upstream on the *plateau* (solid) and after the *Redistributed* horizon (dashed). Censuses every 50 generations, identical null draws at every $\gamma$.

In the phase cores, the degree-neutral bandwidth raised *plateau* power over the local mean from 48% and 37% to 65% and 45% (source–sink) and from 75% and 56% to 89% and 78% (directional isolation), and the share of stepping-stone links $w_{j\mid i}$ oriented correctly from 56% and 54% to 62% and 59%. Because $\gamma=\tfrac{1}{2}$ was found on these lineages, I re-evaluated both bandwidths on 50 independent lineages as a supplementary test (Table S12): the degree-neutral bandwidth again held its false-positive rate and beat the local mean on both tests (source–sink 46% and 47% against 33% and 33%; directional 80% and 73% against 60% and 57%).

**Table S12.** The two bandwidths on a second, independent set of 50 lineages (censuses every 50 generations; same phase rules): false-positive rate at $\alpha=0.05$ and *plateau* detection (*Redistributed* / *Obstructed*; 194 and 250 censuses).

| Bandwidth | Source–sink FPR, *Symmetric* / sym-low | Source–sink *plateau* power | $\Delta R^2$ FPR, *Symmetric* / sym-low | $\Delta R^2$ *plateau* detection |
| :---- | :---: | :---: | :---: | :---: |
| Local mean ($\gamma=1$) | 6.5% / 7.4% | 33% / 33% | 4.6% / 7.6% | 60% / 57% |
| Degree-neutral ($\gamma=\tfrac{1}{2}$) | 4.2% / 6.5% | 46% / 47% | 4.4% / 6.2% | 80% / 73% |

### S8.2 Per-graph bandwidth tuning

The alternative to a fixed multiplier is to choose one per graph: $\gamma^{*}$, the value in the range $[0.25, 2]$ at which that graph's scores are uncorrelated with the degree-only score, $\text{cor}(S,S^{0})=0$. It uses the graph alone and keeps scale invariance. It held the source–sink test's false-positive rate (2.9–3.9% at $\alpha=0.05$ on every symmetric sample) but defeats its own purpose. Under directional migration degree becomes part of the directional structure, so $\gamma^{*}$ rises with the signal it is meant to be neutral to: median 0.49 under *Symmetric* migration but 0.73–0.75 on the asymmetric *plateau*, about 1.5 times what edge count and mean cGD predict. Over full phases, *plateau* power at $\gamma^{*}$ was 35% (*Redistributed*) and 26% (*Obstructed*), below both the local mean (40% and 32%) and the degree-neutral bandwidth (55% and 44%), and the same ordering held in 50 independent lineages (26% and 25%, against 33% and 33%, and 46% and 47%). The degree share did not identify a range in which $\gamma^{*}$ and the local mean gave the same inference (80–94% agreement in every decile, falling as variation in degree rose). Fixing the multiplier from the symmetric null (main text) keeps the signal under test from setting the bandwidth.

## S9. Comparison with `divMigrate`

### S9.1 Procedure

`divMigrate` (Sundqvist et al., 2016) reads relative migration from pairwise differentiation; gravity reads conditional structure. The comparison asks only which better reproduces the simulated migration matrix. Its $Nm$ is the formula of Alcalá et al. (2014), combining harmonic-mean $G_{ST}$ and Jost's $D$ (Jost, 2008), which Sundqvist et al. (2016) recommend, not a classical migration-rate estimator.

The true migration matrix is the one set in the simulations with specified forward and reverse rates (main text, Table 1). Gene flow from $j$ to $i$ raises $j$'s weight in $i$'s neighborhood, so $w_{j\mid i}$ is compared with $m_{j\rightarrow i}$, and `divMigrate`'s entry $[i,j]$ (migration from $i$ to $j$) with $m_{i\rightarrow j}$; positive $\Delta_{i\rightarrow j}$ and positive $Nm[i,j]-Nm[j,i]$ then both mark $i$ as the source. Comparisons run over all ordered pairs (pairs without an edge carry zero weight), with each matrix rescaled by its maximum. Agreement is Spearman's $\rho$ over all pairs, which mostly measures separation of corridors from non-corridors; direction is scored as the fraction of stepping-stone links larger in the imposed direction. Censuses where $Nm$ was undefined or negative on any pair were dropped from the paired comparison, and $w_{j\mid i}$ was also summarized over all censuses. Summaries use phase cores.

### S9.2 Results

$w_{j\mid i}$ agreed more closely with the truth than $Nm$ (main text, Figure 5): median $\rho$ 0.55 against 0.45 under *Symmetric* migration and, on the *plateau*, 0.52 against 0.39 (*Redistributed*) and 0.53 against 0.41 (*Obstructed*), higher in more than 99% of paired *plateau* censuses. That agreement is about which pairs exchange migrants: transposing the truth changes either median $\rho$ by at most 0.002. A likely reason is network conditioning and the manner in which conditional covariance creates the Population Graph topology itself: a pairwise estimator reads gene flow from $A$ to $C$ through $B$ as direct $A$–$C$ exchange, whereas a Population Graph would recover no $A$–$C$ edge. This was not tested; restricting a pairwise estimator to the graph's edges would test it, though conditioning a pairwise estimator on a Population Graph largely defeats the purpose of using pairwise structure.

On direction alone, at the level of an individual edge, $Nm$ did better: on the *plateau* it oriented 67% and 62% of links correctly, against 62% and 59% for $w_{j\mid i}$ (50% for both under *Symmetric* migration). Gravity's directional signal is read most reliably at the population level (main text) and interpreted from the whole graph, not an individual edge.

$Nm$ failed earlier. Under *Redistributed* migration it was defined in 98% of *ascent*, 59% of *plateau* and 5% of post-horizon phase-core censuses, first becoming undefined a median of 175 generations before the horizon; overall, 46.9% of *Redistributed* and 15.4% of *Obstructed* censuses were dropped from the paired series. After entering the *decay* phase, both estimators degrade (all-censuses median $\rho$ for $w_{j\mid i}$ 0.31; $Nm$ 0.33 where defined), and neither should be relied on. 

### S9.3 False positives and detection

These results concern `divMigrate`'s significance test, which the comparison above does not use. Sundqvist et al. (2016) validated the method on two populations of 1,000 individuals with mutating microsatellites near equilibrium. The simulations here (25 small demes, biallelic loci, no mutation, strong drift, non-equilibrium) fall among the conditions the authors list as untested.

*False positives.* The package's test calls a pair asymmetric when the 95% bootstrap intervals of its two directions do not overlap (uncorrected). Bootstrapping resamples individuals, so the test detects departures from sampling error. Run unmodified on the symmetric census at generation 1999, it flagged a median of 61 of 300 pairs (range 5–121) in every one of the 50 lineages. Drift makes realized structure lopsided, and the test correctly reports that this is not sampling noise, but it is not evidence of asymmetric migration either. When applying this method to a real data set with sample allocations as in the case study, results should be interpreted with caution given the elevated false postive rates shown here.  The directional isolation comparison has the analogous weakness under strong drift (Section S7.1).

*Detection.* On the criterion the authors validated, whether the point estimate picks the right direction, `divMigrate` did well here: on the *plateau* it oriented 67% (*Redistributed*) and 62% (*Obstructed*) of stepping-stone links correctly (Section S9.2), with forward-to-reverse $Nm$ ratios of about 1.2–1.3 against true ratios of 4:1 and 2.5:1.

*Implementation.* The output matrix is unlabelled and follows the input file's population order. If any pair's $Nm$ is infinite, rescaling by the maximum sets every other pair to zero (84 of 30,000 censuses here, all excluded).

## S10. Sampling intensity

### S10.1 Design

Graphs were re-estimated from subsets of each census's genotypes, not pruned from the full graph. For false positives I used six *Symmetric* and four sym-low censuses per lineage; for power, four *plateau* phase-core censuses per lineage under each asymmetric scenario. Each census was rebuilt at K = 25, 21, 18, 15, 12, 10, 8 or 5 demes (one from each of K blocks, so every draw spans the stepping stone) and n = 100, 50, 30, 20 or 10 individuals per deme, three draws per combination, plus slices with contiguous blocks (K = 15, 10, 8) and 10 or 8 loci: 128,871 graphs from 858 censuses. Both tests ran as in the main text, with lineage-bootstrap intervals. Each (K, n) combination got a directional cutoff, the 95th percentile of *Symmetric* $\Delta R^2$ floored at zero, cross-fitted between lineages 1–25 and 26–50.

### S10.2 Source–sink gradient test

The number of populations set the power of the source–sink test (Figure S6, Table S13). With 30 individuals per population, *plateau* power fell below half its full-graph value between 18 and 15 populations and was near zero at 8 or fewer populations. Once K was fixed, the number of individuals mattered much less: power peaked at 20–50 individuals and was slightly lower at 100, where graphs are denser. In a logistic model of rejection on degree share, $\log K$ and $\log n$, the number of populations dominated ($z=74$, against $-12$ for degree share and $-7$ for $\log n$). The test stayed calibrated under *Symmetric* migration (at most 6% with 30 or more individuals per population; 7–10% with 10–20 individuals and 18 or more populations) and under strong drift (sym-low, 1–10%).

![](media/fig-sampling-intensity-v3.png)

**Figure S6.** Power and false-positive rates against the number of populations (log axis). (A, B) *Redistributed* *plateau* power of the source–sink test and of the directional isolation comparison at the held-out calibrated cutoff. (C, D) False-positive rates of the source–sink test and of the uncalibrated rule $\Delta R^2>0$ under *Symmetric* migration (solid) and sym-low (dashed); dotted line, 5%. Lines are individuals per population; bands, 95% lineage-bootstrap intervals (*Symmetric* only in C and D).

### S10.3 Directional isolation and design-specific cutoffs

The uncalibrated rule $\Delta R^2>0$ became anti-conservative as populations were removed: with 30 individuals it fired in 5% of *Symmetric* graphs at 25 populations, 9% at 15, 14% at 10 and 41% at 5 (Table S13). The cutoff that restores 5% rose from about zero to 0.07 at 10 and 0.27 at 5 populations, and at small K it depended on n as well. On held-out lineages, cutoffs set per (K, n) held 5% (0.03–0.06) in every cell; cutoffs set by K alone did not. At its calibrated cutoff the directional comparison kept 55–65% of full-graph power at 10–12 populations, where the source–sink test kept 22–34%. Calibration did not protect against strong drift (7–13% under sym-low) or against a change of panel (9–12% when 20-locus cutoffs were applied to 8 loci). These cutoffs belong to this simulation alone; Section S10.6 calibrates an empirical design.

**Table S13.** The two tests by number of populations (K), with 30 individuals per population and 20 loci (degree-neutral bandwidth): source–sink false-positive rate and *plateau* power; directional isolation false-positive rate of $\Delta R^2>0$, calibrated cutoff (mean of two folds), *plateau* power at the held-out cutoff, and sym-low false-positive rate at that cutoff. Power is *Redistributed* / *Obstructed*.

| K | Source–sink FPR | Source–sink power | $\Delta R^2>0$ FPR | Cutoff | Calibrated power | Calibrated FPR, sym-low |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| 25 | 0.06 | 0.70 / 0.58 | 0.05 | 0.00 | 0.89 / 0.65 | 0.08 |
| 21 | 0.05 | 0.61 / 0.46 | 0.06 | 0.00 | 0.84 / 0.59 | 0.10 |
| 18 | 0.05 | 0.53 / 0.37 | 0.07 | 0.01 | 0.84 / 0.59 | 0.12 |
| 15 | 0.04 | 0.37 / 0.31 | 0.09 | 0.03 | 0.68 / 0.47 | 0.11 |
| 12 | 0.05 | 0.24 / 0.18 | 0.12 | 0.05 | 0.57 / 0.39 | 0.12 |
| 10 | 0.03 | 0.19 / 0.13 | 0.14 | 0.07 | 0.53 / 0.38 | 0.13 |
| 8 | 0.02 | 0.04 / 0.04 | 0.23 | 0.13 | 0.35 / 0.22 | 0.11 |
| 5 | 0.01 | 0.02 / 0.02 | 0.41 | 0.27 | 0.18 / 0.16 | 0.07 |

### S10.4 Individuals, fragmentation and degree share

The number of individuals per population decided whether the graph held together. About half of the graphs were disconnected with 10 individuals per population (0.47–0.57), 12–23% with 20, 4–11% with 30 and at most 4% with 50 or more. Fragmentation tracked the expected number of heterozygotes per locus per population, $n H_S$: about 1.5 at 10 individuals, 3 at 20, 4.5 at 30 and 7.5 or more at 50, so roughly five is a useful guide. The degree share rose mainly as individuals were removed: its median stayed at or below 0.15 with 30 or more individuals at every K, but reached 0.46 at 10 populations and 0.77 at 5 with 10 individuals. The degree-neutral bandwidth stayed neutral (median $|\text{cor}(S,S^0)|\le 0.13$ under *Symmetric* migration) only with about 30 or more individuals, rising to 0.17–0.23 with 20 and 0.26–0.62 with 10. In the simulations, a degree share above about 0.15 or a fragmented graph signalled too few individuals. In empirical data, compare the observed degree share with a design-matched null, which separates thin sampling from degree structure that symmetric exchange does not produce (Section S10.8). Where graphs fragmented, testing within the largest component was more conservative than testing the whole graph (*Symmetric* false positives 0.024 against 0.045) and slightly more powerful, which supports the within-component analysis of the *Araptus* case study.

### S10.5 Loci, spatial extent and descriptions

With 30 individuals per population, cutting the panel from 20 to 10 and 8 polymorphic loci reduced *Redistributed* source–sink power from 0.70 to 0.56 and 0.49 at 25 populations, and from 0.53 to 0.35 and 0.29 at 18, while barely changing fragmentation or degree share. With both in one model, loci, not individuals, governed power once K was fixed ($z=15$ for $\log L$, $-0.3$ for $\log n$). Individuals contribute to the integrity of the graph; loci contribute to statistical power. Spatial extent mattered as well as number (a finding of interest to the landscape connectivity community): at 10 populations and 30 individuals, a contiguous block spanning 7–14 demes had less power than a spread draw spanning 21–23 (source–sink 0.07 against 0.19; directional isolation 0.40 against 0.53, with a false-positive rate of 0.09 at the spread draw's cutoff). As a rule, sampling should span the whole hypothesized axis.

Where neither test could certify direction, the signs still carried information. Under asymmetric migration, $r(S,x)<0$ placed the sources upstream in 89–99% of graphs with 30 or more individuals per population at every K, and the slope ratio was below one in 93–100%; under *Symmetric* migration the same signs occurred in 36–43% and 32–55% of graphs. A sign from one data set is weak evidence (a likelihood ratio of about 2.4), but consistency across lineages, locus subsets or related systems is strong: every asymmetric lineage's mean $r(S,x)$ was negative at every K, against 24–42% of *Symmetric* lineages.

Differentiation in the simulations was high (median multilocus $F_{ST}$ 0.36 under *Symmetric* migration, 0.37 and 0.44 on the *Redistributed* and *Obstructed* *plateau*, 0.57 under sym-low), and within-population diversity low ($H_S$ per polymorphic locus 0.15–0.24), closer to drifted, low-frequency SNP panels than to microsatellites. At $\Phi\approx0.41$, the allocation that minimizes the sampling variance of $\Phi$ for a fixed number of individuals (Falconer, 1981) is four or five per population, well below the roughly 30 at which simulated graphs held together, the degree-neutral bandwidth stayed neutral and source–sink power peaked.

### S10.6 Design-specific calibration for *Araptus attenuatus*

The central *Araptus* component (14 sites, 5–10 beetles each, 8 loci with 2–9 alleles, $G_{ST}=0.14$) gave $\Delta R^2=0.196$ ($R^2_{cGD}=0.007$, $R^2_{dcGD}=0.203$). I simulated 999 data sets with its sites, sample sizes and loci, starting from the pooled allele frequencies, under Wright–Fisher drift and symmetric migration through a kernel $\exp(-d/s)$ on axis distance ($s$ the largest nearest-neighbor gap), with migration tuned to the observed $G_{ST}$. Five sensitivity runs varied effective size (50–200), duration (200–1,000 generations) and the kernel (two-dimensional great-circle distance); a subsampled stepping stone (1,500 *Symmetric* graphs) served as an illustration (Table S14).

Without calibration, $\Delta R^2>0$ arose in 34% of the null data sets. The observed value exceeded every calibrated cutoff ($p=0.002$–0.007), supporting the southward expansion. The source–sink test was not significant against either the design-matched or the spectral null ($p=0.15$ and 0.44), in line with its expected power here (0.21 on the subsampled stepping stone, against 0.43 for the calibrated comparison). The high degree share (0.85) is examined in Section S10.8.

The generator matched the individual-based simulations: run on the *Symmetric* model and subsampled to three designs, including this one, its null distributions of $\Delta R^2$ did not differ (Kolmogorov–Smirnov $p=0.51$–0.96), and its 95th percentiles fell within the bootstrap intervals of the individual-based values.

**Table S14.** Calibrated cutoffs for the directional isolation comparison in the central *Araptus attenuatus* component (observed $\Delta R^2=0.196$). Cutoff: 95th percentile of $\Delta R^2$ under symmetric migration. Fires: fraction of null data sets with $\Delta R^2>0$. $p$: one-sided.

| Calibration | Null data sets | Fires | Cutoff | $p$ |
| :-- | :-: | :-: | :-: | :-: |
| Simulated stepping stone, subsampled to the design (illustrative) | 1,500 | 0.18 | 0.069 (0.056–0.084) | 0.005 |
| Same, strong drift (sym-low) | 1,000 | 0.27 | 0.117 | 0.007 |
| Design-matched null ($N_e=100$, 400 generations) | 999 | 0.34 | 0.083 | 0.005 |
| $N_e=50$, 200 generations | 999 | 0.33 | 0.086 | 0.006 |
| $N_e=200$, 800 generations | 999 | 0.37 | 0.083 | 0.006 |
| 200 generations | 999 | 0.36 | 0.094 | 0.002 |
| 1,000 generations | 999 | 0.34 | 0.093 | 0.005 |
| Two-dimensional great-circle kernel | 999 | 0.45 | 0.100 | 0.002 |

### S10.7 Bandwidth sensitivity for *Araptus attenuatus*

Recomputing both components from $\gamma=0.25$ to $\infty$ (Table S15) changed no conclusion: the central sources lay near the refuge at every multiplier, though the gradient test never rejected, and the northern component showed no direction at any bandwidth. The central component could not be made degree-neutral (degree share at least 0.70 even at $\gamma=0.25$), and the per-graph rule of Section S8.2 had no solution on either component. A $\Delta R^2$ must be judged against a cutoff calibrated at the same multiplier (Table S16): at the local mean the observed 0.086 barely exceeds the $\gamma=\tfrac{1}{2}$ cutoff of 0.083, but against its own cutoff of 0.0074 it is clearly significant ($p=0.001$ against $0.005$).

**Table S15.** Bandwidth sensitivity of the *Araptus* case study. Degree share, $R^2$ of $\Delta_{i\rightarrow j}$ on $\Delta^0_{i\rightarrow j}$; $S^0=-1/k_i$; $p$ for $r(S,d)$ from the spectral null (999 randomizations); $\Delta R^2$ uncalibrated; forward means away from the refuge.

| Component | $\gamma$ | Degree share | $\text{cor}(S,k)$ | $\text{cor}(S,S^0)$ | $r(S,d)$ | $p$ | $\Delta R^2$ | $b_{fwd}/b_{rev}$ |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Central (14 sites) | 0.25 | 0.70 | 0.80 | 0.89 | −0.47 | 0.50 | 0.216 | −0.73 |
| | 0.35 | 0.76 | 0.80 | 0.91 | −0.52 | 0.43 | 0.222 | −0.69 |
| | 0.5 | 0.85 | 0.83 | 0.94 | −0.55 | 0.43 | 0.196 | −0.63 |
| | 0.71 | 0.94 | 0.86 | 0.97 | −0.49 | 0.48 | 0.141 | −0.58 |
| | 1 | 0.98 | 0.87 | 0.99 | −0.51 | 0.35 | 0.086 | −0.45 |
| | 1.41 | 0.99 | 0.88 | 1.00 | −0.46 | 0.39 | 0.056 | −0.34 |
| | 2 | 1.00 | 0.88 | 1.00 | −0.46 | 0.33 | 0.042 | −0.26 |
| | $\infty$ | 1.00 | 0.88 | 1.00 | −0.41 | 0.43 | 0.029 | −0.19 |
| Northern (9 sites) | 0.25 | 0.20 | 0.56 | 0.67 | 0.08 | 0.84 | −0.175 | 1.47 |
| | 0.35 | 0.24 | 0.59 | 0.69 | 0.10 | 0.83 | −0.172 | 1.06 |
| | 0.5 | 0.36 | 0.64 | 0.75 | 0.10 | 0.78 | −0.110 | 0.89 |
| | 0.71 | 0.58 | 0.74 | 0.83 | 0.10 | 0.75 | −0.060 | 0.94 |
| | 1 | 0.81 | 0.84 | 0.92 | 0.28 | 0.37 | −0.040 | 0.99 |
| | 1.41 | 0.94 | 0.91 | 0.97 | 0.40 | 0.22 | −0.032 | 1.02 |
| | 2 | 0.98 | 0.94 | 0.99 | 0.40 | 0.21 | −0.028 | 1.03 |
| | $\infty$ | 1.00 | 0.97 | 1.00 | 0.36 | 0.33 | −0.026 | 1.05 |

**Table S16.** Design-matched calibration of the directional isolation comparison in the central component at the degree-neutral bandwidth and the local mean (999 null data sets each, $N_e=100$, 400 generations).

| | $\gamma=\tfrac{1}{2}$ (main text) | $\gamma=1$ |
| :-- | :-: | :-: |
| Observed $\Delta R^2$ | 0.196 | 0.086 |
| Calibrated cutoff (95th percentile) | 0.083 | 0.0074 |
| One-sided $p$ | 0.005 | 0.001 |
| Null data sets with $\Delta R^2>0$ | 34% | 11.7% |
| Fragmented null graphs | 17% | 17% |
| $r(S,d)$, design-matched null $p$ | 0.154 | 0.110 |

### S10.8 Information content, consistency across loci and degree structure for *Araptus attenuatus*

Every site in both components fell below about five expected heterozygotes per locus (mean $nH_S$ 1.3–4.4 central, 1.8–3.3 northern; Table S17).

*Loci.* I rebuilt the whole-clade graph with each locus, and each pair, omitted, scoring the original components' sites (Tables S18–S19). In the central component the sources lay near the refuge in all 36 subsets ($r(S,d)$ −0.74 to −0.11), the forward slope was always the lower, and the directional comparison exceeded its recalibrated cutoff in all eight single-locus panels ($p=0.001$–$0.049$; Table S20). No locus carried the result, and omitting one never inflated the asymmetries (mean $|\Delta|$ 0.71–1.03 of its 8-locus value). In the northern component $\Delta R^2$ was negative in all 36 subsets; one significant positive gradient ($p=0.020$) did not recur among the pairs.

*Northern calibration.* Calibrated to the northern sites' own differentiation ($G_{ST}=0.196$), the northern null gave a cutoff of 0.121; the observed $\Delta R^2$ ($-0.110$) had $p=0.96$, the gradient $p=0.83$, and the degree share (0.36) sat at the 50th percentile. Under the null, $r(S,d)<0$ in 49% and $b_{fwd}/b_{rev}<1$ in 65% of data sets, so signs from nine sites say little.

*Central degree structure.* The central degree share (0.85) and $\text{cor}(S,S^0)$ (0.94; null median 0.48) exceeded 99.4% and 99.6% of the design-matched null, and its variance in degree exceeded all 999 null graphs. The graph is nearly a star centered on the refuge sites (SFr, 161; secondary hubs 93 and the long-linked 164) with the strongest sinks as leaves, the reverse of the simulated pattern, where directional flow left sources sparsely connected (Section S8.2). Nulls with effective size declining from the refuge, or fitted to each site's $H_S$ ($r=0.96$), did not reproduce it (99.7th and 99.9th percentiles), and degree was unrelated to diversity (Spearman $\rho=0.12$). Directional isolation stayed significant under every null (cutoffs 0.083–0.090; $p=0.002$–0.005; Table S21). Here, then, $S$ largely restates which sites are hubs, and the calibrated directional comparison is the informative test. Whether several sites derive directly from refuge stock is not tested. The northern component showed no such excess (47th–50th percentiles).

Cutoffs from 999 data sets carry Monte Carlo error (bootstrap interval 0.068–0.104 for the default central cutoff), which is why regenerated nulls give slightly different cutoffs (0.083–0.090 in Table S21); no conclusion depends on it.

**Table S17.** Information content per site in the two tested *Araptus* components, ordered by distance from the refuge $d$: genotyped beetles $n$, loci polymorphic within the site (of 8), mean alleles per locus, mean unbiased $H_S$, and mean expected heterozygotes per locus $nH_S$.

| Component | Site | Latitude | $d$ (km) | $n$ | Polymorphic loci | Alleles per locus | $H_S$ | $nH_S$ |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Central | SFr | 27.4 | 7 | 9 | 6 | 2.25 | 0.31 | 2.8 |
|  | 160 | 27.4 | 25 | 10 | 7 | 2.75 | 0.40 | 4.0 |
|  | 161 | 27.0 | 36 | 10 | 5 | 2.38 | 0.32 | 3.2 |
|  | 12 | 27.2 | 39 | 10 | 6 | 2.50 | 0.37 | 3.7 |
|  | 162 | 27.2 | 51 | 10 | 8 | 2.50 | 0.36 | 3.5 |
|  | 93 | 26.9 | 94 | 10 | 6 | 2.25 | 0.37 | 3.6 |
|  | 165 | 26.2 | 140 | 10 | 7 | 2.50 | 0.44 | 4.4 |
|  | 166 | 25.9 | 189 | 8 | 6 | 2.25 | 0.33 | 2.6 |
|  | 169 | 26.2 | 198 | 10 | 6 | 2.25 | 0.40 | 4.0 |
|  | 64 | 25.6 | 257 | 5 | 4 | 1.62 | 0.26 | 1.3 |
|  | 51 | 25.3 | 267 | 7 | 5 | 2.00 | 0.26 | 1.8 |
|  | 168 | 25.6 | 268 | 10 | 6 | 2.12 | 0.35 | 3.5 |
|  | 164 | 24.7 | 327 | 8 | 6 | 1.88 | 0.32 | 2.6 |
|  | 77 | 24.9 | 359 | 9 | 5 | 1.88 | 0.24 | 2.2 |
| Northern | 159 | 27.5 | 27 | 9 | 7 | 2.50 | 0.34 | 3.1 |
|  | 89 | 28.0 | 80 | 10 | 6 | 2.38 | 0.31 | 3.1 |
|  | 171 | 28.2 | 86 | 10 | 7 | 2.25 | 0.32 | 3.2 |
|  | 173 | 28.4 | 87 | 10 | 7 | 2.38 | 0.33 | 3.3 |
|  | 175 | 28.7 | 149 | 7 | 5 | 1.88 | 0.29 | 2.0 |
|  | 177 | 28.7 | 169 | 10 | 5 | 2.12 | 0.31 | 3.1 |
|  | 84 | 29.0 | 181 | 9 | 7 | 2.38 | 0.28 | 2.4 |
|  | 9 | 29.0 | 200 | 9 | 5 | 2.00 | 0.20 | 1.8 |
|  | 88 | 29.3 | 247 | 10 | 6 | 2.12 | 0.28 | 2.6 |

**Table S18.** Leave-one-locus-out rebuilds (degree-neutral bandwidth), computed on the original components' sites. Asterisk: the central component gained sites from a two-site component. Spectral $p$ two-sided (999 randomizations); $\Delta R^2$ uncalibrated (calibrated in Table S20).

| Component | Locus omitted | $\Delta R^2$ | $b_{fwd}/b_{rev}$ | $r(S,d)$ | Spectral $p$ | Degree share | Mean $\lvert\Delta\rvert$ |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Central | none | 0.196 | −0.63 | −0.55 | 0.44 | 0.85 | 0.369 |
|  | LTRS* | 0.169 | −0.43 | −0.31 | 0.27 | 0.74 | 0.323 |
|  | WNT* | 0.150 | −0.70 | −0.23 | 0.59 | 0.76 | 0.274 |
|  | EN | 0.188 | −0.58 | −0.49 | 0.29 | 0.87 | 0.326 |
|  | EF* | 0.149 | −0.10 | −0.38 | 0.22 | 0.84 | 0.379 |
|  | ZMP* | 0.137 | −1.16 | −0.54 | 0.032 | 0.72 | 0.262 |
|  | AML* | 0.299 | −0.28 | −0.67 | 0.052 | 0.43 | 0.276 |
|  | ATPS* | 0.186 | −0.42 | −0.28 | 0.31 | 0.79 | 0.359 |
|  | MP20* | 0.120 | −0.52 | −0.38 | 0.19 | 0.74 | 0.264 |
| Northern | none | −0.110 | 0.89 | 0.10 | 0.79 | 0.36 | 0.227 |
|  | LTRS | −0.110 | 0.89 | 0.10 | 0.78 | 0.35 | 0.228 |
|  | WNT | −0.177 | 0.74 | 0.08 | 0.80 | 0.00 | 0.218 |
|  | EN | −0.054 | 1.27 | 0.62 | 0.020 | 0.61 | 0.244 |
|  | EF | −0.110 | 0.89 | 0.10 | 0.81 | 0.36 | 0.227 |
|  | ZMP | −0.185 | 1.35 | −0.17 | 0.69 | 0.07 | 0.302 |
|  | AML | −0.109 | 1.06 | 0.42 | 0.43 | 0.36 | 0.228 |
|  | ATPS* | −0.142 | 0.90 | −0.27 | 0.63 | 0.06 | 0.211 |
|  | MP20 | −0.086 | 0.85 | 0.08 | 0.79 | 0.34 | 0.206 |

**Table S19.** Leave-two-loci-out rebuilds (all 28 pairs; descriptive): percentage of subsets with each sign, and ranges.

| Component | Subsets | $r(S,d)<0$ | $b_{fwd}/b_{rev}<1$ | $\Delta R^2>0$ | $\Delta R^2$ range | $r(S,d)$ range |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: |
| Central | 28 | 100% | 100% | 100% | 0.021 to 0.288 | −0.74 to −0.11 |
| Northern | 28 | 32% | 50% | 0% | −0.314 to −0.040 | −0.47 to 0.68 |

**Table S20.** Design-matched calibration of the central component's directional isolation comparison for each leave-one-locus-out panel (999 null data sets each, $N_e=100$, 400 generations). †: null $G_{ST}$ more than 20% off target; cutoff approximate.

| Locus omitted | $\Delta R^2$ | Cutoff (all / connected) | One-sided $p$ | Null $\Delta R^2>0$ | Fragmented null graphs | Target / null $G_{ST}$ | Design-null $p$, $r(S,d)$ |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| none (8 loci) | 0.196 | 0.083 / 0.083 | 0.005 | 34% | 17% | 0.140 / 0.134 | 0.15 |
| LTRS | 0.169 | 0.089 / 0.088 | 0.007 | 36% | 13% | 0.137 / 0.139 | 0.42 |
| WNT | 0.150 | 0.097 / 0.092 | 0.018 | 36% | 16% | 0.144 / 0.160 | 0.59 |
| EN | 0.188 | 0.080 / 0.077 | 0.005 | 35% | 17% | 0.141 / 0.138 | 0.22 |
| EF | 0.149 | 0.088 / 0.090 | 0.012 | 33% | 16% | 0.137 / 0.135 | 0.33 |
| ZMP | 0.137 | 0.099 / 0.100 | 0.025 | 39% | 16% | 0.129 / 0.164 † | 0.17 |
| AML | 0.299 | 0.099 / 0.096 | 0.001 | 36% | 13% | 0.160 / 0.163 | 0.074 |
| ATPS | 0.186 | 0.085 / 0.085 | 0.002 | 34% | 16% | 0.140 / 0.149 | 0.47 |
| MP20 | 0.120 | 0.113 / 0.113 | 0.049 | 41% | 11% | 0.131 / 0.132 | 0.33 |

**Table S21.** Symmetric nulls with and without diversity differences among sites (999 data sets each; migration tuned to the observed $G_{ST}$; mean $N_e=100$): equal $N_e$ (as in Section S10.6, regenerated), $N_e$ declining exponentially with distance from the refuge (tuned to the observed slope of $H_S$ on $d$), and $N_e$ fitted to each site's $H_S$. (A) Central and (B) northern component.

(A)

| Central component (observed) | Equal $N_e$ | $N_e$ declining with distance | $N_e$ fitted per site |
| :-- | :-: | :-: | :-: |
| Fragmented null graphs | 16% | 20% | 20% |
| $\Delta R^2$ cutoff, 95% (all / connected) | 0.090 / 0.091 | 0.083 / 0.084 | 0.083 / 0.078 |
| Observed $\Delta R^2$ 0.196: one-sided $p$ | 0.002 | 0.005 | 0.002 |
| $r(S,d)$ = −0.55: design-null $p$ | 0.15 | 0.16 | 0.14 |
| Null data sets with $r(S,d)$ < 0 | 51% | 56% | 47% |
| Null data sets with $b_{fwd}/b_{rev}$ < 1 | 56% | 59% | 56% |
| Degree share: null median (5–95%) | 0.33 (0.01–0.70) | 0.31 (0.01–0.69) | 0.30 (0.01–0.67) |
| Percentile of the observed degree share (0.85) | 99.5th | 99.7th | 99.9th |
| $\text{cor}(S,S^0)$: null median (5–95%) | 0.48 (−0.15 to 0.84) | 0.46 (−0.21 to 0.82) | 0.43 (−0.24 to 0.81) |
| Percentile of the observed $\text{cor}(S,S^0)$ (0.94) | 99.8th | 100th | 100th |
| Variance of degree: percentile of observed 2.53 | 100th | 100th | 100th |

(B)

| Northern component (observed) | Equal $N_e$ | $N_e$ declining with distance | $N_e$ fitted per site |
| :-- | :-: | :-: | :-: |
| Pearson $r$, observed vs null $H_S$ | −0.33 | 0.73 | 0.995 |
| $m$ | 0.0092 | 0.0121 | 0.0113 |
| Fragmented null graphs | 35% | 35% | 30% |
| $\Delta R^2$ cutoff (all) | 0.126 | 0.147 | 0.135 |
| Observed $\Delta R^2$ −0.110: one-sided $p$ | 0.96 | 0.96 | 0.97 |
| $r(S,d)$ = 0.10: design-null $p$ | 0.83 | 0.86 | 0.83 |
| Percentile of the observed degree share (0.36) | 47th | 48th | 47th |
| Percentile of the observed $\text{cor}(S,S^0)$ (0.75) | 80th | 83rd | 81st |
| Percentile of the observed variance of degree | 27th | 26th | 26th |

### S10.9 Summary of checks on the case study

The *Araptus attenuatus* data are a deliberately demanding test: eight loci, about nine beetles per site, and components of 9 and 14 sites, analyzed against hypotheses set in advance by Garrick et al. (2013). Table S22 lists the concerns such a data set raises, the check made for each, and where it is reported. Every significance statement for the case study rests on nulls simulated with the study's own sites, sample sizes, loci and alleles, so, unlike the simulation results, it does not depend on the stepping-stone geometry or the biallelic loci. Cutoffs from 999 null data sets carry Monte Carlo error (Section S10.8); no conclusion depends on it.

**Table S22.** Concerns raised by the case study and how each was addressed.

| Concern | Check | Result | Where |
| :-- | :-- | :-- | :-- |
| ΔR² > 0 is not calibrated in a 14-site graph | Cutoff from 999 design-matched symmetric data sets | ΔR² = 0.196 against cutoff 0.083, p = 0.005; uncalibrated rule fired in 34% of nulls | S10.6, Table S14 |
| The calibration depends on the null's settings | Ne 50–200, 200–1,000 generations, two-dimensional great-circle kernel | Cutoffs 0.083–0.100, p = 0.002–0.006 | S10.6, Table S14 |
| The generator does not reproduce the simulations | Generator run on the *Symmetric* model and compared with the individual-based simulations | Null distributions of ΔR² did not differ (Kolmogorov–Smirnov p = 0.51–0.96) for three designs, including the *Araptus* design | S10.6 |
| The result depends on the bandwidth | γ from 0.25 to ∞; ΔR² recalibrated at the local mean | Sources near the refuge at every γ; p = 0.001 at γ = 1 against its own cutoff | S10.7, Tables S15–S16 |
| Eight loci are too few; one locus drives the result | All 8 single-locus and 28 two-locus omissions; each single-locus panel recalibrated | Central: same direction in all 36 subsets, significant in all 8 recalibrated panels (p = 0.001–0.049) | S10.8, Tables S18–S20 |
| Too few individuals per site | Expected heterozygotes per locus per site | All 23 sites below about five on average | S10.8, Table S17; S10.4 |
| A diversity gradient alone, without directional gene flow, produces the result | Symmetric nulls with Ne declining from the refuge, and with Ne fitted to each site's H_S | ΔR² significant under each (p = 0.002–0.005) | S10.8, Table S21 |
| The source–sink scores are an artifact of degree | Degree share and cor(S, S⁰) against design-matched nulls | Central graph is a star centred on the refuge (degree share above 99% of nulls), so S largely restates hubs; the directional comparison is the informative test | S10.8, Table S21 |
| The degree structure is a thin-sampling artifact | The same nulls | No: thin sampling produced a median degree share of about 0.3 | S10.8, Table S21 |
| Analysis within components rather than the whole graph | Simulated fragmented graphs, within the largest component against the whole graph | Within-component testing was more conservative (false positives 0.024 against 0.045) | S10.4 |
| The northern absence of direction is evidence of symmetry | Design-matched northern null; power at nine sites | ΔR² p = 0.96, gradient p = 0.83; power low at nine sites, so the absence is weak evidence | S10.2, S10.8, Table S21 |
| Signs alone are read as direction | Sign frequencies under the design-matched nulls | r(S,d) < 0 in 47–57% and b_fwd/b_rev < 1 in 55–66% of null data sets | S10.8 |
| The position of the refugium was assumed | Taken from Garrick et al. (2013), who identified it from diverging diversity trends; compared with the graph's own partition | The central and northern components meet at the hypothesized refugium (27.4–27.5°N), an independent indication of its general location; its exact position is not critical to the hypotheses tested | Main text; Figure 6 |

## S11. Recommendations for practice

The simulations show how the method behaves; they do not supply constants to carry into other systems. Each recommendation says what to examine in one's own data.

1. **Choose the bandwidth by the question.** Use $\gamma=\tfrac{1}{2}$ to infer direction (both tests, dcGD and the source–sink surface) and $\gamma=1$ to describe a population's overall weight in the network.
2. **Report how much of the index is degree.** Give the degree share at the chosen bandwidth. A large degree share or a fragmented graph means the scores largely reflect degree. Compare the observed value with a design-matched null, which separates thin sampling (typical of the null) from degree structure that symmetric exchange does not produce (above the null, as in Section S10.8). Test within components, and expect the degree-neutral bandwidth to keep some degree signature (Section S10.4). A sweep over $\gamma$ is a useful sensitivity analysis if $\Delta R^2$ is judged at each multiplier against a cutoff calibrated at that multiplier (Section S10.7).
3. **Check information content before reading direction.** Count the loci polymorphic within populations, and rebuild the graph from subsets of loci to see where $|\Delta_{i\rightarrow j}|$ begins to inflate, rather than importing a threshold such as 4.5 loci. This is rarely a concern for polymorphism-filtered SNP panels.
4. **Choose the test by the covariate, the drift regime, the sampling, and the question.** Use the source–sink test for a population-level covariate and to locate sources; use the directional isolation comparison for a pairwise separation or resistance matrix. With fewer than about 15 populations, rely on the directional isolation comparison judged against a cutoff calibrated for the study's own design (Sections S10.3, S10.6), never on $\Delta R^2>0$ alone. Under strong drift, corroborate a directional isolation result with the source–sink test, and where both reject, check that they agree on direction (main text, Table 4).
5. **Read direction at the population level,** from $S$ and the source–sink surface, and treat individual arrows as leads.
6. **Do not tune the bandwidth on the data being tested.**
7. **Treat a single snapshot as one point in a sequence.** A non-significant result is not evidence of symmetry. With fewer than about 10 populations neither test can reliably establish direction: report the sign of $r(S,x)$ and the slope ratio as descriptions, beside what symmetric migration gives for the same design, and seek replication (Section S10.5).
8. **Plot it.** Draw the gravity-field plot at the bandwidth used for testing, report the degree share with it, and show how the conclusions change across a sweep of $\gamma$ (Section S10.7).
9. **Sample for the graph, not for $\Phi$.** Allocations that are optimal for estimating differentiation (about $1/\Phi$ individuals per population) may be too thin for a Population Graph, particularly at lower levels of structure. Aim for roughly five or more expected heterozygotes per locus per population (about 30 individuals in the simulations), as many populations as possible spanning the whole hypothesized axis, and as many loci as possible (Section S10). gstudio provides approximations for sampling design.

## S12. Scope and limitations

The main text states its limitations briefly. 

*Geometry and axis.* The simulations use a one-dimensional stepping stone of 25 demes with the axis of flow known in advance. Subsampling demes (Section S10) shows how the tests behave when part of the system goes unsampled, but only for populations missing *along* the axis. Each edge is conditional on all sampled populations, so an unsampled population changes the whole topology; unsampled populations off the axis and fully two-dimensional landscapes remain to be tested. The *Araptus* calibration used a two-dimensional great-circle kernel as one sensitivity run (Section S10.6), a partial check for one data set, not a general result.

*Mutation and* decay. The simulations exclude mutation, so every lineage eventually loses the among-population variance through which migration is observed. *Decay* and the informative horizon are therefore largely properties of a closed system. Panels chosen for polymorphism, as SNP panels routinely are, would rarely use loci of this level of variation; the phase results show where inference from standing variation ends, not an expected state of empirical data.

*Markers.* The simulated loci are biallelic with low within-deme diversity ($H_S$ 0.15–0.24 per polymorphic locus; Section S10.5), closer to drifted SNP panels than to microsatellites. The simulation thresholds (about 30 individuals, five expected heterozygotes per locus per population, 10–15 populations) are guides for that regime, not constants. The case-study inferences do not depend on them, because every *Araptus* significance statement rests on nulls simulated with its own sites, sample sizes, loci and alleles (Sections S10.6–S10.9).

*Strong drift.* At 0.5 or fewer migrants per deme per generation in each direction, the directional isolation comparison fired in 12–15% of symmetric censuses uncalibrated and 7–13% with a design-calibrated cutoff (Sections S6.4, S10.3).

*Shared limits of standing variation.* Once among-population variance is exhausted, differentiation reflects $N_em$ rather than the direction of exchange, and neither the presence nor the direction of migration can be recovered. A Population Graph, estimated jointly, reaches this limit later in the simulations than pairwise statistics (Section S9.2), but it still reaches it.

*What the scores are.* Genetic gravity measures the relative influence of populations on standing conditional genetic structure. It *is not* a migration rate, a genetic sink is not a demographic sink, and a low score is not by itself evidence of immigration: an isolated, strongly drifted population can also read as a sink, so $S$ is best read alongside within-population diversity and node degree. Individual edges have no calibrated test at this time (Section S5.4). Where degree structure departs from what symmetric exchange produces, the scores largely restate which sites are hubs (Section S10.8).

*One empirical application.* The case study is a single, demanding data set (Section S10.9). Further applications, particularly to two-dimensional landscapes and to systems without an *a priori* axis, are needed to judge how the framework performs across study systems.

# References

Alcalá, N., Goudet, J., & Vuilleumier, S. (2014). On the transition of genetic differentiation from isolation to panmixia: What we can learn from $G_{ST}$ and $D$. *Theoretical Population Biology*, *93*, 75–84.

Dyer, R. J. (2007). The evolution of genetic topologies. *Theoretical Population Biology*, *71*, 71–79.

Dyer, R. J., & Nason, J. D. (2004). Population graphs: The graph theoretic shape of genetic structure. *Molecular Ecology*, *13*, 1713–1727. [http://www.ncbi.nlm.nih.gov/pubmed/15189198](http://www.ncbi.nlm.nih.gov/pubmed/15189198)

Dyer, R. J., Westfall, R. D., Sork, V. L., & Smouse, P. E. (2004). Two-generation analysis of pollen flow across a landscape V: A stepwise approach for extracting factors contributing to pollen structure. *Heredity*, *92*, 204–211.

Falconer, D. S. (1981). *Introduction to quantitative genetics* (2nd ed.). Longman.

Garrick, R. C., Nason, J. D., Fernández-Manjarrés, J. F., & Dyer, R. J. (2013). Ecological coassociations influence species' responses to past climatic change: An example from a Sonoran Desert bark beetle. *Molecular Ecology*, *22*, 3345–3361.

Gower, J. C. (1966). Some distance properties of latent root and vector methods used in multivariate analysis. *Biometrika*, *53*, 325–338.

Jiang, X., Lim, L.-H., Yao, Y., & Ye, Y. (2011). Statistical ranking and combinatorial Hodge theory. *Mathematical Programming*, *127*(1), 203–244. [https://doi.org/10.1007/s10107-010-0419-x](https://doi.org/10.1007/s10107-010-0419-x)

Jost, L. (2008). $G_{ST}$ and its relatives do not measure differentiation. *Molecular Ecology*, *17*, 4015–4026.

van der Maaten, L., & Hinton, G. (2008). Visualizing data using t-SNE. *Journal of Machine Learning Research*, *9*, 2579–2605.

Sundqvist, L., Keenan, K., Zackrisson, M., Prodöhl, P., & Kleinhans, D. (2016). Directional genetic differentiation and relative migration. *Ecology and Evolution*, *6*(11), 3461–3475.

Wagner, H. H., & Dray, S. (2015). Generating spatially constrained null models for irregularly spaced data using Moran spectral randomization methods. *Methods in Ecology and Evolution*, *6*(10), 1169–1178.

Wood, S. N. (2017). *Generalized additive models: An introduction with R* (2nd ed.). Chapman and Hall/CRC.
