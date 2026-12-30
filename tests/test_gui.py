import unittest
from pathlib import Path

from streamlit.testing.v1 import AppTest


class CalculatorTests(unittest.TestCase):
    def test_psd_plot(self):
        from src.psd_view import distribution_plot

        fig = distribution_plot([100, 120], [30, 70],
                                [(20, "red", None), (50, "blue", 110), (80, "green", None)], 7335)
        self.assertEqual(fig.layout.xaxis.type, "log")
        self.assertFalse(fig.layout.shapes)
        self.assertEqual(fig.data[-1].text[0], "<b>D50</b>")
        self.assertEqual(len(fig.data), 3)

    def test_always_visible_psd(self):
        path = Path(__file__).resolve().parents[1] / "app.py"
        app = AppTest.from_file(str(path), default_timeout=60).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.metric[2].value, "60.75 m/km")
        self.assertEqual([tab.label for tab in app.tabs], ["Calculator", "Theory"])
        self.assertIn("7,335.00", app.tabs[1].info[0].value)
        self.assertEqual(len(app.tabs[1].get("download_button")), 1)
        self.assertFalse(app.get("file_uploader"))
        self.assertEqual([item.label for item in app.expander], ["Advanced settings"])
        self.assertEqual(len(app.get("plotly_chart")), 2)
        self.assertFalse(any(item.label == "Solids input" for item in app.radio))
        next(i for i in app.number_input if i.label == "Internal diameter (mm)").set_value(200.).run()
        self.assertIn("3,000.00", app.tabs[1].info[0].value)
        next(i for i in app.number_input if i.label.startswith("Solids density")).set_value(900.).run()
        self.assertTrue(app.tabs[0].error)
        self.assertEqual(len(app.tabs[1].get("download_button")), 1)
        self.assertFalse(app.exception)

    def test_interpretation_tracks_inputs(self):
        path = Path(__file__).resolve().parents[1] / "app.py"
        app = AppTest.from_file(str(path), default_timeout=60).run()
        self.assertIn("heterogeneous deposition", app.tabs[0].markdown[-2].value)
        self.assertIn("0.578 m/s above", app.tabs[0].markdown[-2].value)
        self.assertIn("Stratified particles", app.tabs[0].markdown[-1].value)
        self.assertIn("43.7%", app.tabs[0].markdown[-1].value)
        next(i for i in app.number_input if i.label == "Velocity (m/s)").set_value(3.5).run()
        self.assertIn("below", app.tabs[0].warning[-1].value)
        self.assertIn("unreliable", app.tabs[0].warning[-1].value)
        next(i for i in app.number_input if i.label == "Solids (%)").set_value(0.).run()
        self.assertFalse(app.exception)
        self.assertIn("zero solids", app.tabs[0].markdown[-2].value)
        self.assertFalse(app.tabs[0].warning)
