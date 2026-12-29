import contextlib
import io
import json
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


class DemoTest(unittest.TestCase):
    def test_run_notebook_and_render_plot(self):
        path = Path(__file__).resolve().parents[1] / "demo.ipynb"
        notebook = json.loads(path.read_text(encoding="utf-8"))
        namespace = {}
        self.addCleanup(plt.close, "all")
        with contextlib.redirect_stdout(io.StringIO()), self.assertWarnsRegex(
            RuntimeWarning, "deposition"
        ):
            for cell in notebook["cells"]:
                if cell["cell_type"] == "code":
                    exec("".join(cell["source"]), namespace)
        self.assertAlmostEqual(namespace["result"]["i_m"], .06075013, places=7)
        self.assertEqual(len(namespace["ax"].lines), 5)
        for line in namespace["ax"].lines:
            self.assertTrue(np.isfinite(line.get_ydata()).all())
        namespace["fig"].canvas.draw()
