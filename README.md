# Fixed-Partition QRK

MATLAB code for *Quantile Randomized Kaczmarz with Logarithmic Subsample Size and Infinite-Horizon Convergence* by Junren Chen, Jingyi Liu, Deanna Needell, and Ming Yuan.

The experiments use MATLAB R2026b. No additional toolboxes are required.

| Figure | Experiment | Entry point |
|---|---|---|
| 1 | Original and fixed-partition QRK over 100,000 iterations | [run_figure1.m](figure1/run_figure1.m) |
| 2 | Squared error versus iteration and runtime | [run_figure2.m](figure2/run_figure2.m) |
| 3 | Success probability versus block size, measurement count, and corruption rate | [run_figure3.m](figure3/run_figure3.m) |
| 4 | Walnut CT reconstruction with persistent detector faults | [run_figure4.m](figure4/run_figure4.m) |

## Reproduction

From the repository root in MATLAB, run the line for the desired figure.

```matlab
addpath('figure1'); run_figure1
addpath('figure2'); run_figure2
addpath('figure3'); run_figure3
addpath('figure4'); run_figure4
```

Each command writes a PDF and `results.mat` to the corresponding figure's `output/` directory. Figure 1 uses the single realization shown in the paper (seed 3).

Figure 2 times the iteration loops after warm-up, excluding one-time setup. With `D = 800`, the 12 full blocks cover 9,600 rows. All 10,000 rows remain eligible for updates. Timings vary with hardware, MATLAB version, and system load.

Figure 3 runs 8,000 simulations. By default, one session computes the four parts serially and reuses completed parts. For parallel execution, run `addpath('figure3'); run_figure3(w)` in four separate MATLAB sessions, replacing `w` with 1, 2, 3, and 4, respectively. Once all four finish, run the Figure 3 command above to combine the results and plot. Start with an empty `figure3/output/` to repeat the simulations.

## Walnut data

Figure 4 downloads `Data82.mat` and `GroundTruthReconstruction.mat` from [Zenodo](https://zenodo.org/records/1254206). For offline use, place both files in `figure4/data/`. The code adds offsets to channels 30 and 60 of the measured sinogram and uses a downsampled, calibrated reference for evaluation.

K. Hämäläinen et al. (2015), *Tomographic X-ray data of a walnut*, version 1.0.0. [DOI 10.5281/zenodo.1254206](https://doi.org/10.5281/zenodo.1254206). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Dataset documentation](https://arxiv.org/abs/1502.04064).
