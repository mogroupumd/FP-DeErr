# Force prediction results

Download the relevant ZIP from [Zenodo](https://doi.org/10.5281/zenodo.25470466).
Each archive contains NumPy arrays, `force_metrics.csv` and `read_force.py`.
Extract each archive separately. Run the commands below in its extracted directory
with Python 3 and NumPy installed.

| ZIP file | Dataset directory | Models |
|---|---|---:|
| `01_Main_force.zip` | `matpes_pbe` and `omat24_rattled_1000` | 11 each |
| `02_MatPES_r2SCAN_force.zip` | `matpes_r2scan` | 3 |
| `05_Additional_force.zip` | `matpes_pbe` and `omat24_rattled_1000` | 22 and 21, respectively |

## Check one model

For example, run this in archive 01 to check the CHGNet atom count and force
magnitude MAE against the CSV. Omit `--model CHGNet` to check every model in that dataset.

```bash
python3 read_force.py matpes_pbe --model CHGNet
```

## Export notebook inputs

Run the lines for the selected archive. Exporting JSON can require several
gigabytes of disk space, and loading it can require substantially more memory.

```bash
# Archive 01 or 05
python3 read_force.py matpes_pbe --export matpes_pbe_force_results_standardized.json
python3 read_force.py omat24_rattled_1000 --export omat24_rattled_1000_force_results_standardized.json

# Archive 02
python3 read_force.py matpes_r2scan --export matpes_r2scan_force_results_standardized.json
```

The notebooks in `../analysis/` look for the exported JSON files under
`Force_error/data/` by default. Point the `with open(...)` line at the
exported file, or copy it here if that filename is free. Archives 01 and
05 use the same output names, so keep their exports separate. Start a fresh
kernel for each selection. Use the `model_key` and `model` columns of
`force_metrics.csv` to extend `MODEL_NAMES` for additional models.

## Regenerating from scratch

Each file is produced by Section 7 ("Strict All-Model Merge + Standardized Output") of its
corresponding notebook in `../generation/`:

| Standardized file | Generator notebook |
|---|---|
| `matpes_pbe_force_results_standardized.json` | `matpes_PBE_run_generator.ipynb` |
| `matpes_r2scan_force_results_standardized.json` | `matpes_r2scan_run_generator.ipynb` |
| `omat24_rattled_1000_force_results_standardized.json` | `matpes_run_generator_omat24_rattled1000.ipynb` |

This requires the raw dataset, a working environment per FP family, and (for the full datasets)
an HPC cluster. See each generator notebook's Sections 0-3 for configuration. Regenerating is not
required just to explore the analysis code: the small Cartesian-force example in `../examples/`
lets you run `build_force_results(...)` and inspect its output without either the full datasets or
a cluster.

## Schema

Each standardized file has this structure:

```json
{
  "schema_version": "1.0",
  "dataset_name": "...",
  "units": {"force": "eV/Å", "angle": "degree"},
  "generation_metadata": {...},
  "reference_population": {...},
  "models": {
    "<fp_name>": {
      "dft_force_magnitude":   [...],
      "fp_force_magnitude":    [...],
      "force_magnitude_error": [...],
      "force_angle_error":     [...],
      "force_vector_error":    [...],
      "structure_id":          [...],
      "atom_index":            [...]
    }
  }
}
```

`reference_population` is built once from the raw, unfiltered DFT-only data. It is independent of
any one FP's zero-force exclusions and is what a dataset-level force distribution or FE fraction
should be computed from, not a model-specific filtered array. Each entry under `models` contains
only that FP's own metric-valid atoms, plus `structure_id`/`atom_index` provenance.

Raw, per-structure Cartesian forces (both DFT and FP) are not in the standardized file. They
remain in the generator's per-chunk `results_*.json` checkpoints, together with every atom
(including the ones excluded from the standardized file's metric arrays) and a `null` angle
wherever it is undefined.

See the main [README](../README.md#standardized-data) for how analyses consume this object
(`force_results[model]`, the same shape `build_force_results(...)` returns).
