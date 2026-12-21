# Reproducing the manuscript figures

All inputs for these seven plots are included. No model weights, external
datasets or GPU are needed. Run the commands from the repository root.

| Figures | Script | What it computes |
|---|---|---|
| 7 and S18 | [Elemental enrichment](Elemental_enrichment/README.md) | Median enrichment factors for 84 elements across 11 models |
| S19–S22 | [Elemental enrichment](Elemental_enrichment/README.md) | Individual model values and summary columns for the same four criteria |
| 12 | [Radar plots](Radar_plots/README.md) | Fourteen scores for 12 models and the median profile |

## Quick run

A single environment with NumPy, pandas and Matplotlib can run both scripts.
The tested Python version is 3.12. The default `generated/` directories are
inside each component. Use `--out PATH` to choose another directory. Running
a script again replaces its files in that directory.

```sh
python3 Manuscript_figures/check_figures.py
python3 Manuscript_figures/Elemental_enrichment/plot_periodic_tables.py
python3 Manuscript_figures/Radar_plots/plot_radar.py
```

`check_figures.py` checks the enriched element counts, the MACE example from
Supplementary Table 4 and the 14 median radii without rendering any plots.

## Match the paper's rendering

The original figures used different Matplotlib versions. The following
commands create two isolated environments. Both use the same scientific
inputs and calculations as the quick run.

```sh
cd Manuscript_figures
python3.12 -m venv .venv-ef
.venv-ef/bin/python -m pip install -r Elemental_enrichment/requirements.txt
.venv-ef/bin/python Elemental_enrichment/plot_periodic_tables.py

python3.12 -m venv .venv-radar
.venv-radar/bin/python -m pip install -r Radar_plots/requirements.txt
.venv-radar/bin/python Radar_plots/plot_radar.py
```

The plots use Arial when available. The enrichment renderer also uses Arial
Narrow when present. The scripts fall back to Liberation Sans or DejaVu Sans.
Font files, operating systems and Matplotlib versions can change spacing
and antialiasing. Compare the generated CSVs to check the numerical results.

The scripts use the paper's model selections and input data. The interactive
[leaderboard](https://mogroupumd.github.io/FP-DeErr/) supports additional
models. See the component guides for the population and scale differences.
The [benchmark dataset](https://doi.org/10.5281/zenodo.25470466) contains
the complete model index and wider benchmark results.
