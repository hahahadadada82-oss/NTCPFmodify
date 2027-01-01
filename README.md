# Halpern acceleration for nonnegative CP factorization

[Experiment guide](paper/README.md) · [Figure scripts](paper/plot_paper_figures.m) · [Results archive instructions](#saved-results) · [Releases](https://github.com/hahahadadada82-oss/NTCPFmodify/releases)

The [paper](paper/) directory contains the final MATLAB workflows for the six synthetic classes, Enron and MNIST. The four comparison methods are AHALS, HER, inexact Gauss–Newton and L-BFGS-B.

## Quick start

In MATLAB, start in the repository root.

~~~matlab
cd paper
RunMeFirst
demo_ntcpf(false)          % small in-memory HFB-E-BF example
check_paper_presets        % check experiment plans without solving
run_experiments('screen','plan')
~~~

See the [experiment guide](paper/README.md) for solver dependencies, matched inputs, safeguard settings and figure export. The L-BFGS-B-C source and license are [included](paper/L-BFGS-B-C-master/). Install Tensorlab separately for GN.

## Saved results

The code and the experiment records are distributed separately. Use only a release that lists the final results assets. Download **all** numbered volumes and `results.sha256` into the same directory. GitHub's automatically generated source archives contain code only.

With Python 3.9 or newer, run the following from the repository root. Replace the example directory with the folder containing the downloaded files.

~~~sh
python results_archive.py join "D:/NTCPF/volumes"
~~~

The [utility](results_archive.py) verifies the SHA-256 digest of each volume and the combined ZIP. Extract the resulting `results.zip` into a separate empty directory such as `D:/NTCPF/results`. Keep the seven top-level folders together.

| Folder | Records |
| --- | --- |
| `study` | Main synthetic experiments |
| `selected` | Selected configurations |
| `inner_with_baselines` | Inner-tolerance comparisons |
| `C02_HER_R5_inner` | Additional HER results for C02 |
| `C04_single_method` | Individual C04 runs |
| `safeguard_ablation` | Safeguard comparisons |
| `real_data` | Real-data studies |

Use the extracted directory as the input to [plot_paper_figures](paper/plot_paper_figures.m). The figure reader searches inside the chosen directory, so either `study` in an archive or `studies` in a fresh run works. It requires the original figure inputs listed in the [guide](paper/README.md#figures-5-to-8). Keep historical results separate from fresh runs. Resume checks include the source version and the experiment settings.

~~~matlab
% From paper/ in MATLAB
RunMeFirst
plot_paper_figures('profiles','D:/NTCPF/results/study')
plot_paper_figures('enron','D:/NTCPF/results/real_data')
~~~

### Packaging results for a release

This optional step is for the maintainer. Check that the archive is suitable for public distribution, including the contents of MAT files, original datasets and local paths. The script checks filenames only. It never uploads anything. From the repository root, run

~~~sh
python results_archive.py check "D:/NTCPF/code.zip"
python results_archive.py split "D:/NTCPF/code.zip" "D:/NTCPF/release-assets"
~~~

Attach the numbered files and `results.sha256` to the [GitHub release](https://github.com/hahahadadada82-oss/NTCPFmodify/releases) for the corresponding commit. Each full volume is 1.5 GiB. The original archive is left intact.
