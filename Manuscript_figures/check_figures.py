"""Fast numerical checks for the manuscript figures. No plotting or downloads."""

from pathlib import Path
import unittest
import numpy as np
from Elemental_enrichment.species import data, summary, MODELS
from Radar_plots.plot_radar import load_metrics


class FigureChecks(unittest.TestCase):
    def test_enrichment(self):
        self.assertEqual(len(data), 3696)
        self.assertEqual(len(summary), 336)
        self.assertEqual(set(data.all_n), {3558172})
        enriched = {
            key: set(rows.loc[rows.median_EF > 1, "element"])
            for key, rows in summary.groupby("outcome")
        }
        self.assertEqual(
            {key: len(elements) for key, elements in enriched.items()},
            {"acc": 41, "lfe": 15, "joint1": 41, "joint20": 45},
        )
        shared = enriched["acc"] & enriched["joint1"] & enriched["joint20"]
        self.assertEqual(len(shared), 35)
        self.assertEqual(
            set(summary.loc[(summary.outcome == "lfe") & (summary.favorable_FPs == 0), "element"]),
            {"Mo", "W", "Pu"},
        )

    def test_mace_example(self):
        # Supplementary Table 4
        rows = data[(data.model == "MACE") & (data.outcome == "lfe")].set_index("element")
        self.assertEqual(set(rows.all_events), {122349})
        self.assertEqual(rows.at["O", "element_events"], 40722)
        self.assertEqual(rows.at["W", "element_events"], 3419)
        self.assertAlmostEqual(rows.at["W", "EF"], 3.46, places=2)
        self.assertAlmostEqual(rows.at["O", "EF"], 1.34, places=2)

    def test_radar(self):
        directory = Path(__file__).resolve().parent / "Radar_plots" / "data"
        _, radii, median = load_metrics(directory)
        self.assertEqual(set(radii.index), set(MODELS) | {"MACE-OMAT"})
        self.assertEqual(radii.shape, (12, 14))
        # CHGNet has 5.6% on a 4–20% axis and 2 on a 4–0 path-count axis.
        self.assertAlmostEqual(radii.at["CHGNet", 1], 0.19)
        self.assertAlmostEqual(radii.at["CHGNet", 11], 0.55)
        np.testing.assert_allclose(
            median,
            [
                0.386875,
                0.25,
                0.8155,
                0.742272727273,
                0.562272727273,
                0.7876,
                0.48925,
                0.80425,
                0.79,
                0.807142857143,
                0.775,
                0.599787151703,
                0.814267729914,
                0.702211187505,
            ],
            rtol=0,
            atol=1e-10,
        )


if __name__ == "__main__":
    unittest.main()
