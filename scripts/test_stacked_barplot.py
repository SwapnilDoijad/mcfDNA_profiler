import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

from stacked_barplot import create_plots


HEADER = (
    "sample\ttotal_reads\treads_0-20bp\treads_21-35bp\treads_36-50bp"
    "\treads_51-100bp\treads_101-250bp\treads_251-500bp\treads_501+bp\n"
)


class PercentagePlotTests(unittest.TestCase):
    def test_percentages_and_empty_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "lengths.tsv"
            path.write_text(
                HEADER
                + "first\t4\t1\t3\t0\t0\t0\t0\t0\n"
                + "second\t10\t2\t8\t0\t0\t0\t0\t0\n"
                + "empty\t0\t0\t0\t0\t0\t0\t0\t0\n"
            )
            plots = {}

            def save_plot(filename, **kwargs):
                ax = plt.gcf().axes[0]
                plots[Path(filename).name] = (
                    [patch.get_height() for patch in ax.patches],
                    [text.get_text() for text in ax.texts],
                )

            with patch.object(plt, "savefig", side_effect=save_plot):
                create_plots(path, tmp)

            heights, labels = plots["stacked_barplot_percent.png"]
            self.assertEqual(heights[:6], [25.0, 20.0, 0.0, 75.0, 80.0, 0.0])
            self.assertEqual(labels, ["No reads"])

    def test_inconsistent_total_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "lengths.tsv"
            path.write_text(HEADER + "sample\t4\t1\t1\t0\t0\t0\t0\t0\n")
            with self.assertRaisesRegex(ValueError, "bins must sum"):
                create_plots(path, tmp)


if __name__ == "__main__":
    unittest.main()
