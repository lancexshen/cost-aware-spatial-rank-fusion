# Cost-aware rank aggregation for spatial network disintegration

This repository contains the simulation functions, archived outcomes and analysis code for **Heterogeneous costs reshape information complementarity in rank aggregation for spatial network disintegration**.

The data cover 15 synthetic networks, six training infrastructure networks and three held-out road networks. The study combines twelve regional cost-effectiveness rankings using Borda scores. It evaluates all 4,095 nonempty subsets, including the twelve individual sources. A frozen choice of sources is learned on the six training networks and evaluated on the three held-out networks.

## Reproduce the numerical results

Run these commands from the repository root using Python 3.10 or later in a virtual environment.

```sh
python -m pip install -r requirements.txt
python analysis/reproduce.py
python analysis/check_transfer.py
```

These commands read the included outcomes. They require neither a MATLAB installation nor third-party network files. The analysis was checked with Python 3.10, NumPy 2.2.6, SciPy 1.15.3 and pandas 2.3.3. Use `python analysis/reproduce.py --output output_dir` to change the destination. Data integrity can be checked from the repository root with `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`.

| Question | Output under `derived/` | Reference result |
|---|---|---|
| How large is the retrospective gain on training infrastructure? | `network_means.csv` | 67.08% to 72.09%, a 7.47% relative gain |
| How well does a fixed choice transfer at p = 0.4? | `fixed_transfer.csv` | 63.16% to 68.97%, a 9.19% relative gain and 37 of 40 positive three-network means |
| How well does it transfer over the full grid? | `fixed_transfer.csv` | 0.95% relative gain and 217 of 440 positive means |
| Which single subset has the highest training mean? | `cardinality.csv` | KCore + CI2 + Bridge, 62.54% |
| What happens to two-source gains? | `pairs.csv`, `tau_comparison.csv` | 31 positive pairs in training, 26 in testing, 21 in both |
| How much of the remaining headroom is recovered? | `headroom.csv` | 19.43% in training at p = 1.4 and 32.56% in testing at p = 0.4 |
| How do the seven aggregation rules compare? | `aggregation_rules.csv` | Table 2, all-source Borda 60.93%, integrated AUC 1.133 |
| How does selecting sources change the training mean? | `borda_selection.csv` | One fixed subset 62.54% (+2.63%), a subset per radius and exponent 64.58% (+5.99%) |

The retrospective oracle takes the maximum effect at each observed condition. The fixed strategy selects the best aggregate and single source separately on the training networks for each radius and exponent, averaging over all positive budgets. It keeps both choices fixed for testing. Each network carries equal weight. Relative gains use the ratio of means. A difference in proportions multiplied by 100 is expressed in percentage points. The grid contains repeated measurements of the same networks.

## Data and units

- [Network index](data/networks.csv) gives group, node count and initial largest connected component size L0. The five HRG layouts have 482 nodes each in the stored simulation inputs. BA and NW have 500 each.
- [Strategy index](data/strategy_labels.csv) lists subset columns in one-based order, by cardinality and then source index.
- `data/effects/<network>.mat` contains only **phi**, an unsigned 16-bit array of shape **4 × 11 × 11 × 4095**. The axes are radius (0.005, 0.010, 0.015, 0.020), cost exponent (0 to 2 by 0.2), budget fraction (0 to 1 by 0.1), and strategy. Each entry is an integer reduction in largest connected component size. Divide by L0 to get the reported fraction. Zero budgets enter numerical integration and are excluded from positive-budget averages.
- `data/rules/<network>.mat` contains **rules**, with the same first three axes and seven columns in Table 2 order. These are outcomes from the separate aggregation-rule runs.
- [Matched effects](data/effects.csv) contains the first 78 columns and the two oracle maxima for all nine empirical networks at positive budgets. [Selections](data/selections.csv) contains the 440 training decisions conditioned on radius, cost exponent and budget.
- [Agreement](data/rank_agreement.csv) contains 264 recalculated training rows. W and J measure twelve-source concordance and mean pairwise overlap of top-decile sets. The remaining 66 columns contain pairwise Kendall tau-b. The pair analysis compares the average effect of the pair with the greater of the two average individual effects. Its regression uses the training quality gap, training disagreement and an intercept.
- `data/transfer/` provides the frozen selections, paired counts and summaries of held-out performance. [Paired observations](data/transfer/paired.csv) contains 6,600 rows from five policy families. The primary comparison uses `Radius_P`.
- `data/supplement/grid.csv` contains 10,164 network and grid rows, including the dynamic greedy benchmark, twelve individual outcomes, the oracle maxima and 26 combinations of the first five sources. The companion files give pointwise comparisons and areas integrated over exponent and budget.
- [Figure 4](data/figure4_display.csv) and [Figure S1](data/supplement/s1_display.csv) record the numbers printed in those panels at display precision. The original unrounded Figure 4 baseline surfaces are not included.

### Differences between archived runs

Table 2 and Figure 9(d) use the same all-source Borda results from the subset sweep (column 4095 of each training network's `phi` array). The six other Table 2 rows use the rule comparison runs. The AUC calculation includes the zero-budget endpoint. Differences from Borda are calculated before rounding.

The independent rule run and the full subset sweep differ in 4 of 2,640 positive-budget conditions for all-source Borda. Their means are 60.92459% and 60.93388%, respectively. The largest difference occurs for Manchester at radius 0.005, exponent 1 and budget 0.3. Both archives are unchanged. The analysis writes the separate rule comparison to `aggregation_rules_archive.csv` and the four differing counts to `borda_run_differences.csv`. The ranking of the seven rules is the same with either series.

The reported range of mean pairwise Kendall tau-b follows Figure S1(b), from 0.200 for EC and Br to 0.887 for CC and HC. Recomputing these values on occupied circles gives the same two extreme pairs, with means of 0.199163 and 0.887334. The analysis reports both versions and lists the differences. Both reproduce a training R² of 0.773 and a correlation of 0.712 with held-out gains at three decimal places.

## Simulation code

The MATLAB functions use MATLAB R2025a, Statistics and Machine Learning Toolbox, and the [Brain Connectivity Toolbox](https://sites.google.com/site/bctnet/). Add the toolbox to the MATLAB path. The optional batch evaluator uses a C++ compiler configured for MEX. The full sweep is computationally intensive. Use a compute cluster for that workload.

```matlab
addpath('matlab')
addpath(genpath('/path/to/BCT'))
check_example()
[phi,labels] = run_grid('data/synthetic/BA_circular.mat',1,[1 12 13 298 923 4095],false);
```

`run_grid` accepts an input MAT file, a one-based radius index, strategy indices and a flag for the greedy and seven-rule comparisons. An empty index vector evaluates all strategies. It returns one radius at a time with axes exponent, budget, strategy. The release driver combines the study's ranking and baseline routines and computes strategies directly without historical caches. The simulation discretizes each edge into segments and represents segments by midpoints. The budget denominator uses real-node costs. Each covered node or midpoint incurs cost once, and the largest component is assigned size zero when no edge survives.

The three held-out networks use observed coordinates. With the files described in [Data sources](SOURCES.md), the optional compiled path runs as follows.

```matlab
prepare_observed_roads('raw','inputs')
mex -outdir matlab matlab/aggregate_lcc.cpp
rehash
phi = run_road('inputs/infra_paris_streets.mat',1);
rank_agreement('inputs','agreement.csv')  % needs the six training inputs
```

The batch evaluator checks six strategy columns against the MATLAB reference at each exponent. Floating-point ties and numerical library versions can affect ordering. The archived counts provide the basis for comparison.

## Scope

The repository distributes the synthetic inputs, derived research data and source code. Third-party empirical network files and MATLAB dependencies remain with the original providers. See [Data sources](SOURCES.md) for access and preprocessing details. The analysis reproduces numerical tables and comparisons. Publication artwork, original manuscript files and large region-selection traces are outside this release.

## Replay checks

At radius 0.005 the MATLAB reference reproduced the stored counts for six selected strategy columns (1, 12, 13, 298, 923 and 4095) on BA circular and Sioux Falls. The Sioux Falls comparison also matched the greedy and seven-rule runs. The MEX evaluator matched all 4,095 Paris columns at that radius.

For the four differing counts, replays with one, two and eight MATLAB threads matched the subset sweep in both Manchester cases and the Chile Power case. For US Fiber at radius 0.015, exponent 0.8 and budget 0.2, the two-thread run gave 83 and the eight-thread run gave 84. Replacing only the subgraph centrality votes in the two-thread run with their eight-thread counterparts reproduced the change. At budget 0.4 the one-thread result differed from both archives. The historical discrepancies for Manchester and Chile Power remain unexplained. These checks do not establish bit-for-bit repeatability of every simulation.
