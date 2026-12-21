# Elemental enrichment on MatPES-PBE

Run from the repository root using the [figure environment](../README.md).

```sh
python3 Manuscript_figures/Elemental_enrichment/plot_periodic_tables.py
```

## Inputs and method

[Element counts](data/element_counts.csv) give the shared evaluated population
by element. [Event counts](data/event_counts.csv) give one row for each
qualifying element, model and error criterion. These are the integer counts
used for the revision. They cover 11 main models evaluated on the same
3,558,172 atoms. The [website exporter](../../Force_error/scripts/export_species_ef.py)
uses each model's own population, so the public per-model website counts
can differ slightly.

`species.py` uses all 89 elements in the baseline and shows values for the
84 elements with at least 2,000 observations. Five elements below this
threshold contribute to the totals. For each model and criterion, the
enrichment factor is

```text
EF = (element_events / element_n) / (all_events / all_n)
```

The `all_*` columns repeat the totals for a given model and criterion.
Summing them across rows would count the same atoms multiple times.
`parent_count` counts distinct parent materials containing the element.
`parent_with_event` counts those with at least one qualifying event. A dot
marks fewer than ten such parents. In the periodic tables a dot means at
least one model falls below this threshold.

| Criterion | Condition | Periodic table | Individual models |
|---|---|---|---|
| `acc` | Absolute force-magnitude error < 0.01 eV/Å | Fig. 7a | Fig. S19 |
| `lfe` | Absolute force-magnitude error > 1 eV/Å | Fig. 7b | Fig. S20 |
| `joint1` | `acc` and angle error < 1° | Fig. S18a | Fig. S21 |
| `joint20` | `acc` and angle error < 20° | Fig. S18b | Fig. S22 |

A favorable value is above 1 for accuracy and below 1 for large errors.
The calculation compares integer products before rounding. Medians are
taken across the 11 unrounded model values for each element.

## Outputs and checks

The script writes six 600 dpi PNGs, six vector PDFs, `enrichment_by_model.csv`
(3,696 rows) and `element_summary.csv` (336 rows) to `generated/`.
Figure 7 has 41 elements with median EF above 1 for highly accurate
predictions and 15 for large errors. The two joint criteria give 41 and 45.
The three accuracy criteria share 35 enriched elements.
