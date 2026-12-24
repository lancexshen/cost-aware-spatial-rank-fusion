# Data sources and preprocessing

## Synthetic networks

Each of the fifteen MAT files in [data/synthetic](data/synthetic) contains the adjacency matrix `A` and two-dimensional `positions` used by the simulator. BA, NW and HRG denote the Barabási–Albert, Newman–Watts and hyperbolic random graph models. The layout suffixes circular, kk, random, spiral and spring denote circular, Kamada–Kawai, random, spiral and Fruchterman–Reingold coordinates. The stored graphs and coordinates are the inputs to use for numerical replay.

## Empirical networks

The nine source networks are third-party materials. This release provides their [network statistics](data/network_stats.csv) and all strategy outcomes. It omits the raw edge lists and coordinates as redistribution rights have not been established for all providers. The published numerical analyses use the included outcomes. Rebuilding the empirical simulations from scratch requires separately acquired inputs.

The six training files expected by the code are `Manchester.mat`, `CHI.mat`, `Chile_Power.mat`, `US_air.mat`, `US_fiber.mat` and `SiouxFalls.mat`. Each requires an unweighted symmetric adjacency matrix `A` with zero diagonal and an N × 2 matrix `positions` in matching node order. See the observed coordinate ranges in the statistics table. Manchester and Chicago occupy only part of the unit square. Rescaling them independently to fill it changes the experiment.

The source list for the training collection includes [Transportation Networks for Research](https://github.com/bstabler/TransportationNetworks), [GB public transport](https://bitbucket.org/deregtr/gb_ptn/src/master/) and [CenturyLink network maps](https://www.centurylink-business.com/demos/network_maps). Transportation Networks for Research is provided by the Transportation Networks for Research Core Team for academic research. Consult the contributing providers for terms and attribution. The historical links do not establish the exact source version for every network, in particular Chile Power and US Air. A matching name alone does not guarantee matching node order or coordinates.

The [road source file checksums](data/roads.sha256) refer to the exact three input files used in preprocessing. The MATLAB function [prepare_observed_roads](matlab/prepare_observed_roads.m) documents the schema and checks node and edge counts.

- Paris and Seoul use the [Netzschleuder Urban Street Networks](https://networks.skewed.de/net/urban_streets) CSV archives. Save them under `raw/paris.csv.zip` and `raw/seoul.csv.zip`. Join by node index and read the observed `pos` field, ignoring the display layout field `_pos`.
- The Minnesota road graph is documented in [SuiteSparse, Gleich/minnesota](https://sparse.tamu.edu/Gleich/minnesota). The study input was a workbook named `raw/minnesota.xlsx` with a header row on each sheet. Sheet `node` contains node ID, longitude and latitude. Sheet `link` contains two endpoint IDs. The workbook is a separate representation of the network. A direct SuiteSparse download uses a different format. Retain the largest connected component, giving 2,640 nodes and 3,302 edges.

The three held-out maps are normalized per coordinate axis to the unit square. Equal normalized radii across networks need not represent the same physical distance.
