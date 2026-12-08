# Sample code: the ICASSP 2027 paper

S. Muramatsu, P. Sisaykeo, H. Kanauchi and M. Soma, "Field Graph Signal Processing: Discretizing a Field into a Graph with Data-Driven Mobility," submitted to IEEE ICASSP 2027.

`reproduce_paper.m` reproduces the setup of Table 1, the numbers of Secs. 5.2 and 5.3 and Figs. 2-4 with the `fieldgsp` library in [`../../code/`](../../code/).

## Run

From the root of the repository:

```bash
matlab -batch "run('examples/icassp2027/reproduce_paper.m')"
```

or, inside MATLAB, `run examples/icassp2027/reproduce_paper`.
The script prints the setup and the errors and writes the figures and `reproduce_paper.mat` to `results/icassp2027/` (not tracked).

Requirements: MATLAB with Optimization Toolbox (`lsqnonlin`) and Statistics and Machine Learning Toolbox (`pdist2`).

## What is reproduced

| Paper | Content | Step in `reproduce_paper.m` | Library |
|---|---|---|---|
| Table 1 | Field, regions, points, observation sets, estimator | 1 | `experiment.MobilitySetup`, `experiment.MobilityCase` |
| Sec. 5.2, Fig. 4(a) | Sensitivity of each region to each parameter; estimates without noise | 2 | `experiment.EstimationExperiment` |
| Sec. 5.3, Fig. 4(b) | Errors ε_f and ε_p against the oracle for a new excitation, noise 0 and 1% | 3 | `experiment.PredictionExperiment`, `experiment.Metrics` |
| Fig. 2 | Spectrum fixed by the field, partition and edge parameters, Gibbs ratio | 4 | `figures.fieldGftFigure` |
| Fig. 3 | Field and observation points, true edge mobility, error over time, water mass | 4 | `figures.mobilityFigure` |
| Fig. 4 | Sensitivity heat map and error dot plot | 4 | `figures.errorsFigure` |

## Steps of the procedure

The procedure of the paper (Sec. 4) has five steps, each a row of Table 1. Steps (a) to (d) use only the field; step (e) uses the data.
`experiment.MobilityCase` builds (a) to (d) in this order, with a comment at each step.

| Step | What is done | Part of `reproduce_paper.m` | Library (`code/+fieldgsp/`) |
|---|---|---|---|
| (a) field | The terrain U, its Chebyshev representation, T and the kernel | 1 | `field.TerrainPotential`, `field.ChebyshevField`, `graph.KnnKernel` |
| (b) regions | Basins of the gradient flow of U, merged below T; the channel split into bed and slopes | 1 | `partition.BasinPartition`, `partition.RegionLabels` |
| (c) discretization | N points, k nearest neighbors, the generator and its GFT | 1 | `graph.KnnKernel`, `graph.LangevinGenerator`, `graph.FieldGFT` |
| (d) observation | The observation set S (greedy or random); Δt and J | 1 | `sampling.SamplingRuleFactory`; `experiment.MobilitySetup` (Δt, J) |
| (e) mobility, prediction | Nonlinear least squares in log κ from three starts; prediction of a new excitation | 2, 3 | `mobility.RegionConstantModel`, `estimation.MobilityEstimator`, `estimation.MultiStartLsq`, `experiment.EstimationExperiment`, `experiment.PredictionExperiment` |

The true mobility that generates the data (`mobility.LeveeTruth`, Table 1 (c)) is set in part 1 and is not seen by the estimator.

Settings: `rng(7)`, N = 100 points, T = 0.07, k = 10 neighbors, channel slope 0.3, B = 5 regions (bed, slp, w2, w3, w4),
true mobility 4 in the river, 0.2 on the banks and 0.8 on land, P = 6 parameters, M = 5 observation points,
J = 72 samples at Δt = 0.05, noise 0 and 1%.

Names in the code: the regional mobilities κ_rr of the paper are parameters 1 to 5 and the bank mobility κ_b is parameter 6.
The proposed method is the predictor `"field+kappa_b"`. The other predictors of Fig. 4(b) are
`"field+kappa"` (one κ for the whole graph), `"field kappa=1"` (nominal), `"dist.+kappa"` (distance graph) and `"field modes K=10"` (DMD on the nominal field modes).
`out.E(set, method, 3)` is ε_f and `out.E(set, method, 5)` is ε_p for the new excitation at all N points.

## Expected output

The run takes about 4 minutes on a Linux workstation (R2026b). The last lines of the console output are the numbers quoted in Sec. 5.3:

```
== Sec. 5.3, greedy set, proposed method
    noise 0 : eps_f = 1.3e-09, eps_p = 1.5e-11
    noise 1%: eps_f = 1.1%, eps_p = 0.077%, kappa_b = 0.566 (true 0.2), regions within 7.8%
```

Estimated mobility (true value `[4 0.8 0.8 0.8 0.8 0.2]`, in the order bed, slp, w2, w3, w4, κ_b) and errors of the proposed method:

| Observation set | Noise | κ̂ | ε_f | ε_p |
|---|---|---|---|---|
| greedy | 0 | `[4 0.8 0.8 0.8 0.8 0.2]` | 1.3e-9 | 1.5e-11 |
| greedy | 1% | `[3.99 0.771 0.738 0.813 0.801 0.566]` | 0.0106 | 7.7e-4 |
| random | 0 | `[4 0.805 0.879 0 0.8 0.2]` | 0.384 | 3.3e-5 |
| random | 1% | `[4.002 0.791 0.892 0 0.802 0.202]` | 0.384 | 1.9e-4 |

Notes:

- The script also reports a third observation set, `field` (the deepest point of each region, chosen from the field alone). The paper reports the greedy and random sets.
- With 1% noise the regional mobilities stay within 7.8% of the truth (w2 = 0.738). The submitted manuscript says 3%; this is corrected in the final version.
- The random set has no point that sees well 3, so its κ for w3 goes to the lower bound (printed as 0). Without noise this set is weakly identified, and the digits of its row can differ between MATLAB releases and operating systems. The greedy rows and the 1% noise rows agreed on the machines we tried.
- Fig. 4 is written in two versions. `fig_mobility_errors.pdf` is the figure as submitted: noise-free prediction in panel (b), and in panel (a) the sensitivity of a record with Δt = 0.5. `fig_mobility_errors_noise0.01_sens0.05.pdf` is the figure of the revised paper: 1% noise in panel (b), which reproduces across machines, and in panel (a) the sensitivity of the same record as the estimation (Δt = 0.05). The pattern of panel (a) is the same in both.
- The figure functions take `'print',true` for a print-friendly drawing (vector patches instead of images, line styles that survive grayscale).
- The figures are written at their final size (9 pt text). Include them in LaTeX at natural size.

## Relation to the original scripts

The figures of the submitted paper were made by the scripts in [`../../code_legacy/`](../../code_legacy/) (`main_mobility_estimation`, `main_mobility_prediction`, `main_field_gft_figure`, `main_mobility_figure`, `main_mobility_figure2`).
The library used here performs the same computation in the same order; the tests in [`../../tests/`](../../tests/) compare it with golden data saved from those scripts.
See [`../../code/README.md`](../../code/README.md) for how closely the two agree.

## Further experiments

- `code/run_ablation.m` changes one component of the setup at a time (observation set, mobility model, kernel, temperature, regions, realization of the points, Chebyshev representation, record and noise) and tabulates the prediction errors.
- `code/run_regionvalues.m` repeats the estimation and prediction with a true mobility that differs from region to region.

Both write to `results/`.
