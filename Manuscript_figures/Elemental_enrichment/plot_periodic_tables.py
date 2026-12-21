"""Reproduce Fig. 7 and Supplementary Figs. 18–22 from the included event counts."""

from argparse import ArgumentParser
from pathlib import Path
from ef_plot import figure
from species import data, summary


def render(folder):
    folder.mkdir(parents=True, exist_ok=True)
    summary.to_csv(folder / "element_summary.csv", index=False)
    data[["element", "outcome", "model", "EF", "good", "few_parents"]].to_csv(
        folder / "enrichment_by_model.csv", index=False
    )
    for name, panels in (("Figure_07", "a,b"), ("Supplementary_Figure_18", "c,d")):
        figure(
            "Median",
            panels,
            dpi=600,
            folder=folder,
            name=name,
            inset="EF",
            show_inset_divider=False,
            inset_box=True,
            show_note=False,
            show_dataset=False,
        )
        print(f"Wrote {name} (PNG and PDF)", flush=True)
    for i, letter in enumerate("abcd", start=19):
        name = f"Supplementary_Figure_{i}"
        figure(
            "Median_counts",
            letter,
            "all",
            dpi=600,
            folder=folder,
            name=name,
            kind="heatmap",
            page=(6.5, 7.44),
            show_ref_note=False,
            show_summary_note=False,
            show_dataset=False,
            show_header_divider=False,
        )
        print(f"Wrote {name} (PNG and PDF)", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "generated")
    render(parser.parse_args().out)
