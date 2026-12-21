# Figure 12 radar plots

Run from the repository root using the [figure environment](../README.md).

```sh
python3 Manuscript_figures/Radar_plots/plot_radar.py
```

[Metrics](data/metrics.csv) contains one row per model and 14 columns
numbered as in the figure. [Axes](data/axes.csv) supplies the metric names,
tasks and rounded plotting limits. Values use percentages except for the
force MAE (axis 4, eV/Å), Spearman correlation (9), count of nonconverged
paths out of 154 (11) and barrier MAE (13, eV). The phase stability and
ordering values use full relaxation.

The inputs correspond to the 12 rows marked `figure_12=1` in `Model_index.csv`
in [dataset version 1.0.0](https://doi.org/10.5281/zenodo.25470466).
They include the eleven main models and MACE-OMAT. The numerical inputs
retain the NEB precision used for the plots. Supplementary Table 9 rounds
those values for display.

For each axis, the script applies the paper's fixed limits.

```text
score = (value - worst_limit) / (best_limit - worst_limit)
radius = 0.10 + 0.90 × score
```

Axes 3, 4, 10, 11 and 13 have decreasing limits, so smaller errors or counts
give larger radii. The dashed line is the median radius across all twelve
models for each axis. The website uses the wider 32-model comparison and
different axis limits.

The default output directory `generated/` contains `Figure_12.png` (600 dpi),
`Figure_12.pdf`, `Figure_12.svg`, `model_radii.csv` and `axis_summary.csv`.
