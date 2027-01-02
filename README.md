# Halpern acceleration for nonnegative CP factorization

[Experiment guide](paper/README.md) · [Figure scripts](paper/plot_paper_figures.m)

The [paper](paper/) directory contains the MATLAB code for the six synthetic classes, Enron and MNIST. The four comparison methods are AHALS, HER, inexact Gauss–Newton and L-BFGS-B.

## Quick start

Start MATLAB in the repository root. The demo generates a small example in memory. The last two commands check the experiment settings and preview the synthetic study.

~~~matlab
cd paper
RunMeFirst
demo_ntcpf(false)          % small in-memory HFB-E-BF example
check_paper_presets        % check experiment plans without solving
run_experiments('screen','plan')
~~~

The demo runs without external datasets or solvers. For the full comparison, see [Setup](paper/README.md#setup-for-the-full-comparison). The [L-BFGS-B-C sources and license](paper/L-BFGS-B-C-master/) are included. Install Tensorlab separately for GN.

## Reproducing the experiments

This repository provides the code and plotting scripts. Raw datasets and precomputed experiment results are not included. The experiment launchers default to `plan`, which previews the workload without running the solvers.

| Study | How to generate local results | Figures |
| --- | --- | --- |
| [Synthetic tensors](paper/README.md#synthetic-experiments) | Run the six-class `screen` preset with `'new'` to generate tensors, shared starts and solver results. | 5 and 6 |
| [Enron](paper/README.md#enron) | Prepare the tensor from a local `emails.csv` or supply a compatible prepared tensor, then run the study. | 7 |
| [MNIST](paper/README.md#mnist-classification-and-figure-8) | Prepare the data, run the factorization and complete the classification stage. | 8 |

By default, the experiments write results under `paper/allatonce/results/`. If you already have the required records, you can [redraw Figures 5–8](paper/README.md#figures-5-to-8) directly from those files without rerunning the experiments.
