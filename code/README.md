# `code/`: the `fieldgsp` library

The library splits the computation of the paper into components that can be checked one at a time, replaced (ablation) and measured for their effect.
The original scripts are frozen in [`../code_legacy/`](../code_legacy/).
The tests in [`../tests/`](../tests/) check that the library agrees with them.

## Usage

```matlab
addpath('code')                                   % makes the package +fieldgsp visible
s = fieldgsp.experiment.MobilitySetup();          % setup of the paper (N = 100, k = 10, T = 0.07, ...)
c = s.build();                                    % field -> partition -> points -> true mobility -> GFT -> observation sets
pe = fieldgsp.experiment.PredictionExperiment();  % prediction-error experiment
pe.dt = 0.05; pe.noiseRel = 0.01;
out = pe.run(c);                                  % out.E(set, method, 1..5), out.kappaHat
```

Ablation (change one setting at a time and see its effect):

```matlab
base = fieldgsp.experiment.MobilitySetup();
variants = {"k=6",{'numNeighbors',6}; "no levee",{'leveeMob',0.8}; "T=0.1",{'temperature',0.1}};
tbl = fieldgsp.experiment.Ablation.sweep(base,variants,'dt',0.05,'noiseRel',0.01,'predictors',"field+kappa_b",'sets',"greedy")
```

## Tutorials

[`tutorial/en/`](tutorial/en/) (English) and [`tutorial/ja/`](tutorial/ja/) (Japanese) each have the same five plain-text Live Scripts (`.m`, MATLAB R2025a or later).
They run the components one by one, in this order: from the field to the regions, points and graph and GFT, mobility and observation sets, estimation and prediction, ablation and extension.
Each takes from a few seconds to about 20 seconds. Outputs are not embedded, so open them in the Live Editor and run them.

## Tests

From the root of the repository, run `buildtool test` or `runtests('tests')`. The tests do not call the legacy code.

- `tests/tBasicExamples.m`: small examples that can be checked by hand. Read it as a description of what each component promises.
- `tests/t*Equivalence.m`: comparison with the golden data in `tests/golden/`, which `tools/make_golden.m` saved once from the legacy code.
- `tests/tExperimentRegression.m`: regression of the experiment layer and a check of the numbers of the paper.

## Components

| Package | Classes | Role | Legacy code |
|---|---|---|---|
| `+field` | `Field` (abstract), `TerrainPotential`, `ChebyshevField`, `FunctionField` | The field U(x,y). The terrain is split into methods for the slope, the channel and the wells, so each contribution can be checked. The Chebyshev representation is `fit(field,degree,nodes)`. | `fcn_terrainpotential`, `fcn_chebcoef2d`, `fcn_chebval2d` |
| `+partition` | `BasinPartition`, `RegionLabels` | Basins from the field alone (steepest descent → saddles → merge by persistence → Gibbs mass; each stage is a static method) and regions (channel bed, slopes, wells). | `fcn_fieldbasins`, `fcn_regionlabels` |
| `+graph` | `KnnKernel`, `LangevinGenerator`, `FieldGFT` | kNN kernel (independent of U) → generator from the mobility and the exponential factor of detailed balance → eigendecomposition symmetrized by π, and time evolution. | `fcn_langevingenerator`, `fcn_edgelist`, `fcn_fieldgft` |
| `+mobility` | `MobilityModel` (abstract), `UniformMobility`, `LeveeTruth`, `RegionConstantModel` | How the mobility κ is given. The true value (river 4, levee 0.2, outside the channel 0.8; `LeveeTruth.nodeOutside` sets the outside value per node) and the estimation model (one constant per region and one for the banks) share one interface. | `fcn_mobilityedges_true`, `fcn_mobilityedges_model` |
| `+sampling` | `SamplingRule` (abstract) and six rules, `SamplingRuleFactory` | Rules for the observation set. Rules that use the field alone (`field`) and rules that need the basis (`greedy`) are exchanged through the same entry point. | `fcn_samplingset` |
| `+estimation` | `MultiStartLsq`, `MobilityEstimator` | Nonlinear least squares from three starts (failures are reported as warnings), and the chain model → GFT → trajectory → residual → estimate and sensitivity. | `fcn_fitmobility`, `fcn_lsqcheck`, Sec. 5 of the main script |
| `+prediction` | `Predictor` (abstract) and six methods, `PredictorFactory` | The proposed method and the baselines under one interface (`fit` → `predict`). | methods (1)-(6) of `main_mobility_prediction` |
| `+experiment` | `MobilitySetup`, `MobilityCase`, `EstimationExperiment`, `PredictionExperiment`, `Metrics`, `Ablation`, `RealizationExperiment`, `SamplingStudy` | Setup → assembled case → experiments → error definitions → ablation. | `main_mobility_estimation`, `main_mobility_prediction`, `main_mobility_realization_check`, `main_sampling_study` |
| `+figures` | `fieldGftFigure`, `mobilityFigure`, `errorsFigure` | Figs. 2, 3 and 4 of the paper. | `main_field_gft_figure`, `main_mobility_figure`, `main_mobility_figure2` |
| `+report` | `SupplementTablesA` | LaTeX tables of the supplement (the supplement itself is not part of this repository). | `main_mobility_supplement_tables` |

The figure functions write a PDF and a PNG with `exportgraphics`:

```matlab
fieldgsp.figures.fieldGftFigure(c,outDir,'print',tf)
fieldgsp.figures.mobilityFigure(c,estOut,predOut,outDir,'print',tf)                      % predOut: prediction with 1% noise
fieldgsp.figures.errorsFigure(c,estOut,predOut,outDir,'sensDt',0.05,'lines',tf,'print',tf)
```

The test `tFigures` checks that the files are written and that the page size equals that of the legacy scripts. The content of the pictures is checked by eye.

Two more components come from an earlier version of the manuscript (design of sampling sets on a field):
`field.RandomTerrain(seed,family)`, a family of random terrains (`random`, `confluence`, `branch`, `few`, `many`, `nochannel`; legacy `fcn_randomterrain`), and
`partition.FieldTimescales(field,T,partition,gridSize)`, which gives the relaxation and escape rates of the basins, the bandwidth K and the prediction gap from the field alone (legacy `fcn_fieldtimescales`).

## Conventions kept to agree with the legacy code

- The order of the numerical operations is that of the legacy functions; they were only split into components. Random numbers are consumed in the same order as in the legacy scripts: `rng(seedPoints)` → points, `rng(seedRandomSet)` → random set → uniform excitation, `rng(seedNoise)` → training noise (for each set).
- Eigenvalue indices start at 0 (`eigVal(k+1) = λ_k`). `genL = Q − diag(Q1)` is the L of the paper with the sign reversed.
- The estimated log κ is clipped to ±20. Values such as κ = 2.1e-9 or 4.9e8 mean that the estimate hit this bound.

### How closely the library agrees with the legacy code (checked 2026-11-10, Linux, R2026b)

The test tolerances (components 1e-10, experiment layer 1e-6) are on the safe side. In practice the following agree **bit for bit**
(compared with `isequal` against the golden data in `tests/golden/` and against the saved results of the legacy scripts):

- the field (terrain U, Chebyshev coefficients, values at the points), the basin partition (labels, minVal, barrier, gibbsMass) and the region labels;
- the kNN kernel, the generator, the Gibbs measure, ε, the eigenvalues and basis of the GFT (true and nominal), the true mobility, the mobility of the estimation model, the six observation-set rules and the sensitivity matrix;
- `EstimationExperiment` (κ̂ and singular values of all 12 rows, `sensByBasin`) and `PredictionExperiment` (errors E and κ̂ of all methods and sets at Δt = 0.05, noise 1%).

Only `simulate` and `fit` in `tEstimationEquivalence` do not agree bit for bit (relative 3e-11 and 3e-9). The cause is how the golden data were made, not the structure of the code.
The golden trajectory Y was made from the true matrix `MedgeTrue`, while `simulate` in the library goes through `model.at(kappaTrue)`.
The model forms the edge mobility by the harmonic mean 2ab/(a+b), which for a = b = 0.8 differs from 0.8 by 1 ulp (2.8e-17).
`eigs` amplifies this to 3e-13 in the basis and 3e-11 in the trajectory, and the least-squares solution, which stops in a flat valley with residual about 1e-9, moves by 3e-9.
The legacy `fcn_mobilityedges_model` uses the same harmonic mean, so the legacy estimate contains the same 1 ulp; if the trajectory is made from `MedgeTrue`, the library also agrees with the golden data bit for bit.

The 1e-6 of the experiment layer absorbs the difference in where `lsqnonlin` stops between MATLAB releases and operating systems (weakly identified rows diverge). It is unrelated to the difference between the two code bases.

## Driver scripts

`run_ablation.m` starts from the setup of the paper and changes one item at a time: the observation set, the mobility model (with or without κ_b for the banks, the value at the levee), the kernel of the graph (k, ε), the temperature T, the partition into regions, the realization of the points, the Chebyshev representation, and the record and noise.
It tabulates the prediction errors and saves them to `results/ablation_<date>.mat`.
The columns `regionsSeen` (regions that the observation set contains) and `sigmaMin` (smallest singular value of the sensitivity matrix) are there to prevent misreading:
a row whose κ hits the lower bound 2e-9 means that no observation point sees that region. When a variant changes the nominal GFT, the greedy set changes too.

`run_regionvalues.m` runs the same estimation and prediction with a true mobility that differs from region to region, next to the setup of the paper
(Δt = 0.05, noise 0 and 1%, observation sets by the field rule, greedy and random, proposed method).
The truth of the paper has three values (river 4, levee 0.2, uniform 0.8 outside the channel).
Here the outside value is given per region by `MobilitySetup.regionValues = [slp w2 w3 w4]` (for example `[0.8 0.5 1.5 0.3]`), which is passed to `LeveeTruth.nodeOutside` (one value per node, N×1).
Both are optional; with the default (empty) the results are those of the paper.
The estimation model (constant per region, plus the levee) is unchanged, so the truth stays within the model class. The output is `results/regionvalues_<date>.mat`.
Result (Linux, R2026b): without noise, the greedy set and the field rule recover all mobilities, and the random set returns 0 for w3. With 1% noise and the greedy set, w2 and the levee are the parameters that degrade.

## Not yet moved to the library

The checks of the earlier version (`main_fieldmass_check`, `main_metastable_check`, `main_kramers_check`, `main_realization_check`, `main_terrain_ensemble`),
the tables `main_supplement_tables`, and the auxiliary figures (`main_mobility_evolution`, `main_mobility_massflow`, `main_sipsymp_illustrations`, `main_terms_illustration`) exist only in `code_legacy/`.
