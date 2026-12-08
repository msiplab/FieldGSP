# FieldGSP

Field Graph Signal Processing (field GSP): MATLAB code for graph signal processing that starts from the field that produces the graph.

## Idea

Conventional graph signal processing starts from a graph that is given or learned from data.
Field GSP starts one step earlier.
The primitive is a triple $(X, W, \mu)$ of a domain, a kernel and a measure.
If $\mu$ is continuous the triple gives an integral operator; if $\mu$ is atomic, $\mu=\sum_i \delta_{x_i}$, it gives a weighted graph, and conventional GSP is recovered.
A graph signal is then a sample of a state that lives on the field.

For a potential field $U$ (here, a terrain with a river channel, a levee and wells) the transition rates

$$q_{ij} = \kappa_{ij}\exp\left(-\frac{U_j-U_i}{2T}\right)$$

satisfy detailed balance with respect to the Gibbs measure $\pi \propto e^{-U/T}$.
Weights, graph Fourier transform and dynamics follow from $U$, up to a few parameters with a physical meaning, the mobility $\kappa$.
This repository estimates the mobility from graph signals observed at a few points and predicts the response to a new excitation.

## Contents

| Folder | Contents |
|---|---|
| [`code/`](code/) | The `fieldgsp` library (MATLAB package `+fieldgsp`), two driver scripts and tutorials. See [`code/README.md`](code/README.md). |
| [`examples/icassp2027/`](examples/icassp2027/) | Sample code: reproduces the setup, the numbers and Figs. 2-4 of the ICASSP 2027 paper with the library. |
| [`tests/`](tests/) | Unit tests of the library, including the comparison with golden data saved from the legacy scripts. |
| [`code_legacy/`](code_legacy/) | The original scripts that produced the numbers and figures of the paper. Kept unchanged; comments are in Japanese. See [`code_legacy/README.md`](code_legacy/README.md). |
| [`tools/`](tools/) | `make_golden.m`, which saved the golden data in `tests/golden/` from the legacy scripts. |

## Requirements

- MATLAB R2025a or later (the tutorials are plain-text Live Scripts). The results in this repository were checked with R2026b on Linux.
- Optimization Toolbox (`lsqnonlin`).
- Statistics and Machine Learning Toolbox (`pdist2`).

## Quick start

```matlab
addpath('code')
s = fieldgsp.experiment.MobilitySetup();          % setup of the paper (N = 100, k = 10, T = 0.07, ...)
c = s.build();                                    % field -> regions -> points -> true mobility -> GFT -> observation sets
pe = fieldgsp.experiment.PredictionExperiment();  % prediction against the oracle
pe.dt = 0.05; pe.noiseRel = 0.01;
out = pe.run(c);                                  % out.E(set, method, 1..5), out.kappaHat
```

To reproduce the paper:

```bash
matlab -batch "run('examples/icassp2027/reproduce_paper.m')"
```

To learn the components one at a time, open the Live Scripts in [`code/tutorial/en/`](code/tutorial/en/) (English) or [`code/tutorial/ja/`](code/tutorial/ja/) (Japanese) in the Live Editor and run them in order.

To run the tests, from the root of the repository:

```bash
matlab -batch "buildtool test"
```

## Paper

S. Muramatsu, P. Sisaykeo, H. Kanauchi and M. Soma, "Field Graph Signal Processing: Discretizing a Field into a Graph with Data-Driven Mobility," submitted to IEEE ICASSP 2027.

The correspondence between the paper and the code is in [`examples/icassp2027/README.md`](examples/icassp2027/README.md).

## Related projects

- [TanSacNet](https://github.com/msiplab/TanSacNet): locally structured unitary networks (LSUN)
- [AuGFT](https://github.com/msiplab/AuGFT): augmented graph Fourier transform

## License

MIT License. See [`LICENSE`](LICENSE).

## Acknowledgement

The authors thank Hiroyasu Yasuda (The University of Tokyo) and Kiyoshi Hayasaka (Niigata University) for their advice.
This work was supported by JSPS KAKENHI Grant Numbers JP26H02490 and JP24K21314.
