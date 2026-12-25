# Data sources and preprocessing

## Synthetic networks

Each of the fifteen MAT files in [data/synthetic](data/synthetic) contains the adjacency matrix `A` and two-dimensional `positions` used by the simulator. BA, NW and HRG denote the Barabási–Albert, Newman–Watts and hyperbolic random graph models. The layout suffixes circular, kk, random, spiral and spring denote circular, Kamada–Kawai, random, spiral and Fruchterman–Reingold coordinates. The stored graphs and coordinates are the inputs to use for numerical replay.

## Empirical networks

The nine source networks are third-party materials. This release provides their [network statistics](data/network_stats.csv) and all strategy outcomes. It omits the raw edge lists and coordinates as redistribution rights have not been established for all providers. The published numerical analyses use the included outcomes. Rebuilding the empirical simulations from scratch requires separately acquired inputs.

The six training files expected by the code are `Manchester.mat`, `CHI.mat`, `Chile_Power.mat`, `US_air.mat`, `US_fiber.mat` and `SiouxFalls.mat`. Each requires an unweighted symmetric adjacency matrix `A` with zero diagonal and an N × 2 matrix `positions` in matching node order. See the observed coordinate ranges in the statistics table. Manchester and Chicago occupy only part of the unit square. Rescaling them independently to fill it changes the experiment.

### Training networks

Counts below refer to the simple undirected networks used for simulation. For directed input, combine both directions of a connection into one undirected edge. Keep the node coordinates aligned with the rows of the adjacency matrix.

| Network | Nodes | Edges | Source and download |
| --- | ---: | ---: | --- |
| Manchester | 1,241 | 1,485 | [Great Britain public transport, 2011](https://networks.skewed.de/net/gb_public_transport) · [Manchester CSV archive](https://networks.skewed.de/net/gb_public_transport/files/manchester.csv.zip) |
| Chicago | 933 | 1,475 | [Chicago Sketch](https://github.com/bstabler/TransportationNetworks/tree/master/Chicago-Sketch) · [nodes](https://raw.githubusercontent.com/bstabler/TransportationNetworks/master/Chicago-Sketch/ChicagoSketch_node.tntp) · [links](https://raw.githubusercontent.com/bstabler/TransportationNetworks/master/Chicago-Sketch/ChicagoSketch_net.tntp) |
| Chile Power | 347 | 444 | [Central Chilean power grid](https://networks.skewed.de/net/chilean_power_grid) · [CSV archive with tap nodes](https://networks.skewed.de/net/chilean_power_grid/files/with_tap.csv.zip) |
| US Air | 235 | 1,297 | [US airlines, Edge-Path Bundling](https://github.com/mwallinger-tu/edge-path-bundling/blob/07062490b2e1cf0b42eb34db130a44c516dccdcb/data/airlines.json) · [JSON file](https://raw.githubusercontent.com/mwallinger-tu/edge-path-bundling/07062490b2e1cf0b42eb34db130a44c516dccdcb/data/airlines.json) |
| US Fiber | 154 | 206 | [CenturyLink Network Maps, January 2016](https://web.archive.org/web/20160125192511/http://www.centurylink-business.com/demos/network_maps/) · [February 2015 snapshot](https://web.archive.org/web/20150214072346/http://www.centurylink-business.com/demos/network_maps/) |
| Sioux Falls | 24 | 38 | [Sioux Falls](https://github.com/bstabler/TransportationNetworks/tree/master/SiouxFalls) · [nodes](https://raw.githubusercontent.com/bstabler/TransportationNetworks/master/SiouxFalls/SiouxFalls_node.tntp) · [links](https://raw.githubusercontent.com/bstabler/TransportationNetworks/master/SiouxFalls/SiouxFalls_net.tntp) |

**Manchester.** The public file contains 10,742 stops. The following selection reproduces the study subgraph. Read the original `pos` coordinates, excluding the display coordinates `_pos`. Select stops within 5,963 units of (380211, 401899) in the source coordinate system. Of the 1,246 selected stops, 1,241 belong to the largest connected component of the induced graph. Keep that component. To recover the stored positions, subtract 333209 from both coordinates and divide both by 124174. Node order may differ from the study files.

**Chicago and Sioux Falls.** The Transportation Networks for Research Core Team provides both networks for academic research. Use the node and network files linked above. The Chicago positions use a shared minimum and maximum over both axes. Sioux Falls uses separate bounds for each axis.

**Chile Power and US Air.** Use the Chilean `with_tap` variant and its longitude and latitude columns. For US Air, the JSON file has zero-based node IDs and 2,101 directed links. Read longitude and latitude from each node's `tooltip` or divide the supplied x and y values by ten. Scale longitude and latitude separately to the unit interval for both networks.

**US Fiber.** The archived map embeds the fiber routes in its HTML source. Search for `LatStart`, `LngStart`, `LatEnd` and `LngEnd` in the records labeled `Fiber`. These records remain readable even if the interactive map does not render. Deduplicate undirected routes, restrict endpoints to the contiguous United States and retain the largest connected component. The resulting 154 cities and 206 links match the source workbook. Map and workbook coordinates differ by less than 0.00001 degrees per axis.

In the study's MAT input, the two Albany nodes (Georgia and New York) have their incident links exchanged relative to the map and workbook. The coordinate rows retain the workbook order. This changes the geographic endpoints of five edges while preserving the node and edge counts.

### Held-out networks

The [road source file checksums](data/roads.sha256) refer to the three files used in the study. The MATLAB function [prepare_observed_roads](matlab/prepare_observed_roads.m) documents the schema and checks node and edge counts.

- Download [Paris](https://networks.skewed.de/net/urban_streets/files/paris.csv.zip) and [Seoul](https://networks.skewed.de/net/urban_streets/files/seoul.csv.zip) from [Netzschleuder Urban Street Networks](https://networks.skewed.de/net/urban_streets). Save the archives as `raw/paris.csv.zip` and `raw/seoul.csv.zip`. Join by node index and read the observed `pos` field. The display layout `_pos` can change between downloads and affect the archive checksum. The observed positions, endpoints and street lengths match the study inputs for Paris (335 nodes, 494 edges) and Seoul (869 nodes, 1,307 edges).
- Download the [Minnesota road graph](https://sparse.tamu.edu/Gleich/minnesota) as a [MAT file](https://sparse.tamu.edu/mat/Gleich/minnesota.mat). The matrix `Problem.A` gives the roads and `Problem.aux.coord` gives longitude and latitude. To recreate the workbook expected by the MATLAB function, write `raw/minnesota.xlsx` with a header row on each sheet. On sheet `node`, include the one-based row index and the two coordinate columns. On sheet `link`, list the endpoint indices from the strict upper triangle of the adjacency matrix, one row per edge. The largest connected component has 2,640 nodes and 3,302 edges. Its adjacency and coordinates match the study input.

The three held-out maps are normalized per coordinate axis to the unit square. Equal normalized radii across networks need not represent the same physical distance.
