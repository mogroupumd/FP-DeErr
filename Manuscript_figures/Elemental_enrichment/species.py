"""Compute enrichment factors from the manuscript's common MatPES-PBE population."""

from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent

MODELS = [
    "MACE",
    "CHGNet",
    "M3GNet",
    "MatterSim",
    "UMA",
    "Orb",
    "DPA4",
    "GRACE",
    "M3GNet-MatPES",
    "TensorNet-MatPES",
    "MACE-MatPES",
]
KEYS = ["acc", "lfe", "joint1", "joint20"]
TITLE = [
    "Highly accurate force predictions",
    "Large-force-error atoms",
    "Joint force magnitude-angle accuracy",
    "Joint force magnitude-angle accuracy",
]
CONDITION = [
    "|Δ|F|| < 0.01 eV/Å",
    "|Δ|F|| > 1 eV/Å",
    "|Δ|F|| < 0.01 eV/Å and Δθ < 1°",
    "|Δ|F|| < 0.01 eV/Å and Δθ < 20°",
]


def load_counts(directory):
    counts = pd.read_csv(directory / "event_counts.csv", keep_default_na=False)
    coverage = pd.read_csv(directory / "element_counts.csv", keep_default_na=False).set_index(
        "element"
    )["shared_evaluated_atoms"]
    population = int(coverage.sum())
    eligible = coverage[coverage >= 2000]
    if not coverage.index.is_unique or population != 3558172 or len(eligible) != 84:
        raise ValueError("Expected 84 qualifying elements and 3,558,172 shared atoms.")
    expected = pd.MultiIndex.from_product([eligible.index, KEYS, MODELS])
    actual = pd.MultiIndex.from_frame(counts[["element", "outcome", "model"]])
    if not actual.is_unique or len(actual) != len(expected) or not actual.isin(expected).all():
        raise ValueError("Expected one row per element, criterion and model.")
    if (
        not (counts.element_n == counts.element.map(eligible)).all()
        or not (counts.all_n == population).all()
    ):
        raise ValueError("Element counts must refer to the shared population.")
    by_criterion = counts.groupby(["model", "outcome"])
    if (by_criterion.all_events.nunique() != 1).any() or not counts.all_events.between(
        1, population
    ).all():
        raise ValueError("Check totals for each model and criterion.")
    # The reference includes the five low-count elements even though they have no rows here.
    remainder = by_criterion.all_events.first() - by_criterion.element_events.sum()
    if not remainder.between(0, population - eligible.sum()).all():
        raise ValueError("Inconsistent numbers of events for low-count elements.")
    if not (
        counts.element_events.between(0, counts.element_n)
        & counts.parent_with_event.between(0, counts.parent_count)
        & (counts.parent_with_event <= counts.element_events)
    ).all():
        raise ValueError("Invalid event or parent counts.")
    counts["reference"] = counts.all_events / counts.all_n
    # Use exact integer comparisons near EF = 1. Round only when drawing labels.
    numerator = counts.element_events * counts.all_n
    denominator = counts.element_n * counts.all_events
    counts["EF"] = numerator / denominator
    counts["good"] = (numerator > denominator).where(
        counts.outcome != "lfe", numerator < denominator
    )
    counts["few_parents"] = counts.parent_with_event < 10
    summary = counts.groupby(["outcome", "element"], as_index=False).agg(
        median_EF=("EF", "median"),
        favorable_FPs=("good", "sum"),
        parents_flag=("few_parents", "any"),
        observations=("element_n", "first"),
    )
    return counts, summary


data, summary = load_counts(ROOT / "data")
