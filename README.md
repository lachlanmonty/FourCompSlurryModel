# Four-Component Slurry Model

**[Open the Four-Component Slurry Model](https://fourcompslurrymodel.streamlit.app/)**

A Python implementation of [GIW’s four-component model](ref/GIW%204-Component%20Model%20Summary%202022-09-03.pdf) with an interactive Streamlit app for estimating friction losses and deposition velocities in horizontal slurry pipelines.

Enter your pipe and slurry properties, then paste particle size (µm) and cumulative passing (%). The app splits the solids into four fractions, plots each contribution to friction and compares your operating velocity with the deposition estimates. Export the results to Excel.

> **Model limits** — The model assumes a Newtonian carrier fluid. Deposition estimates are for screening only. Friction predictions are invalid below the stationary deposition limit.

## Run locally

With Python 3.10 or later, run `python -m venv .venv` from the repository root. Activate it with `.\.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` on macOS or Linux.

```sh
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address localhost
```

[Model notes and test cases](MODEL_NOTES.md) · [Example notebook](demo.ipynb)
