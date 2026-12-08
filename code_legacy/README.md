# `code_legacy/`: the original scripts of the paper

These are the MATLAB scripts and functions that produced the numbers and figures of the ICASSP 2027 paper
"Field Graph Signal Processing: Discretizing a Field into a Graph with Data-Driven Mobility".
They are kept as they are so that the published results can be traced to the code that made them.

- **Comments and console messages are in Japanese.** The files are not translated on purpose: they are a record, and the same computation is available in English in the `fieldgsp` library ([`../code/`](../code/)).
- **Do not edit these files.** New experiments belong in `code/`. The tests in [`../tests/`](../tests/) compare the library with golden data saved from these scripts ([`../tools/make_golden.m`](../tools/make_golden.m)).
- **Changes since the submission.** After the paper was submitted, seven files received optional arguments and environment variables whose defaults keep the original behavior, convergence warnings and a few additional saved quantities, and three files were added (`fcn_lsqcheck.m`, `main_sipsymp_illustrations.m`, `main_terms_illustration.m`). The changed files are `fcn_chebcoef2d.m`, `fcn_fitmobility.m`, `main_field_gft_figure.m`, `main_mobility_estimation.m`, `main_mobility_figure.m`, `main_mobility_figure2.m` and `main_mobility_prediction.m`. With the defaults, the computation is that of the submission.

## Files used by the paper

| File | Role |
|---|---|
| `fcn_terrainpotential.m` | Terrain potential U(x,y): slope, meandering channel, wells |
| `fcn_chebcoef2d.m`, `fcn_chebval2d.m` | Chebyshev expansion of the field and its evaluation |
| `fcn_fieldbasins.m` | Metastable basins from the field alone (gradient flow, merge by barrier) |
| `fcn_regionlabels.m` | Regions from the field: basins, with the channel basin split into bed and slopes |
| `fcn_langevingenerator.m`, `fcn_edgelist.m` | Points → kNN graph → generator with detailed balance; edge list |
| `fcn_fieldgft.m` | Graph Fourier basis, orthonormal in L²(π) |
| `fcn_samplingset.m` | Observation-set rules (the paper uses greedy and random) |
| `fcn_mobilityedges_true.m`, `fcn_mobilityedges_model.m` | True edge mobility (river 4, banks 0.2, land 0.8) and the model (one value per region, one for the banks) |
| `fcn_fitmobility.m`, `fcn_lsqcheck.m` | Nonlinear least squares from three starts, with convergence checks |
| `main_mobility_estimation.m` | **Main experiment**: regions, true mobility, observation sets, estimation, sensitivity |
| `main_mobility_prediction.m` | Prediction errors ε_f and ε_p against the oracle (environment variables `FIELDGSP_DT`, `FIELDGSP_NOISE`) |
| `main_field_gft_figure.m` | Fig. 2 |
| `main_mobility_figure.m` | Fig. 3 |
| `main_mobility_figure2.m` | Fig. 4 |

The remaining scripts belong to supplementary checks and to an earlier version of the manuscript (design of sampling sets on a field):
`main_mobility_realization_check.m`, `main_mobility_evolution.m`, `main_mobility_massflow.m`, `main_mobility_supplement_tables.m`,
`main_sampling_study.m`, `main_fieldmass_check.m`, `main_metastable_check.m`, `main_kramers_check.m`, `main_realization_check.m`,
`main_terrain_ensemble.m`, `main_supplement_tables.m`, `main_sipsymp_illustrations.m`, `main_terms_illustration.m`,
`fcn_fieldtimescales.m`, `fcn_randomterrain.m`.
Some of them write LaTeX tables to a folder `docs/` at the root of the repository. The supplement that used those tables is not part of this repository; create the folder before running them.

## Reproducing the figures of the paper

The scripts write to `results/` at the root of the repository (not tracked). Run them from this folder, in this order.
The figure scripts only read the saved `.mat` files, so steps 1 and 2 are needed once.

1. Main experiment (writes `results/mobility_estimation.mat`, which every other script reads):
   ```bash
   cd code_legacy
   matlab -batch "main_mobility_estimation"
   ```
2. Prediction errors:
   ```bash
   FIELDGSP_DT=0.05 FIELDGSP_NOISE=0    matlab -batch "main_mobility_prediction"   # -> mobility_prediction_dt0.05_noise0.mat
   FIELDGSP_DT=0.05 FIELDGSP_NOISE=0.01 matlab -batch "main_mobility_prediction"   # -> mobility_prediction_dt0.05_noise0.01.mat
   ```
3. Figures (PDF and PNG in `results/`):

   | Paper | Script | Output | Reads |
   |---|---|---|---|
   | Fig. 2 | `main_field_gft_figure` | `fig_field_gft.{pdf,png}` | `mobility_estimation.mat` |
   | Fig. 3 | `main_mobility_figure` | `fig_mobility_estimation.{pdf,png}` | the same and `mobility_prediction_dt0.05_noise0.01.mat` |
   | Fig. 4 | `main_mobility_figure2` | `fig_mobility_errors.{pdf,png}` | the same and `mobility_prediction_dt0.05_noise0.mat` |

   ```bash
   matlab -batch "main_field_gft_figure; main_mobility_figure; main_mobility_figure2"
   ```

Settings: `rng(7)`, N = 100, T = 0.07, k = 10, channel slope 0.3, B = 5 regions (bed, slp, w2, w3, w4),
P = 6 parameters, M = 5 observation points, J = 72 samples, Δt = 0.05, noise 0 and 1%.

Note on reproducibility across machines: without noise, the random observation set identifies some parameters only weakly,
and the point where `lsqnonlin` stops for that set depends on the MATLAB release and the operating system.
The greedy set and the 1% noise cases agree across the machines we tried.
