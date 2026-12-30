# Four-Component Slurry Model

**[Open the Four-Component Slurry Model](https://fourcompslurrymodel.streamlit.app/)**

A Python implementation of [GIW’s four-component model](ref/GIW%204-Component%20Model%20Summary%202022-09-03.pdf) with an interactive Streamlit app for estimating friction losses and deposition velocities in horizontal slurry pipelines.

Enter your pipe and slurry properties, then paste particle size (µm) and cumulative passing (%). The app splits the solids into four fractions, plots each contribution to friction and compares your operating velocity with the deposition estimates. Export the results to Excel.

> **Model limits** — The model assumes a Newtonian carrier fluid. Deposition estimates are for screening only. Friction predictions are invalid below the stationary deposition limit.

## How the four components work

Particle size determines how much support a grain gets from turbulence and how much it relies on contact with the pipe wall. The model divides the solids by volume into four fractions.

![Cumulative particle size distribution showing the four solids fractions and the median of the heterogeneous fraction](ref/4-component-model.png)

| Fraction | Particle size | How the particles travel |
|---|---|---|
| **Xf** · Carrier fines | Below 40 µm | Fines move with the liquid and can change its viscosity. |
| **Xp** · Pseudo-homogeneous | 40–200 µm | Turbulence keeps the particles suspended. |
| **Xh** · Heterogeneous | 200 µm to 1.5% of pipe diameter | Turbulence and contact with the pipe wall both support the grains. |
| **Xs** · Fully stratified | Above 1.5% of pipe diameter | Coarse grains slide along the bottom of the pipe. |

The last cutoff depends on the pipe. In a 489 mm pipe it falls at **7,335 µm**. Change the diameter and the same slurry can have a different split between Xh and Xs.

### From particle size to friction loss

The model starts with carrier fluid friction and adds the extra loss from each coarser fraction. The total gradient represents metres of water head lost per metre of pipe.

![Pipe cross-section and GIW equations for adding the four friction contributions](ref/friction-loss.png)

In the GIW example below, each fraction contains 25% of the solids. The curves on the right show why equal shares of solids can contribute very different amounts of friction at the same velocity.

![GIW example comparing the particle size distribution with total and component friction gradients across flow velocities](ref/example.png)

*Figures from [R. J. Visintainer, GIW Industries (2022)](ref/GIW%204-Component%20Model%20Summary%202022-09-03.pdf), slides 7, 12 and 30.*

## Run locally

With Python 3.10 or later, run `python -m venv .venv` from the repository root. Activate it with `.\.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` on macOS or Linux.

```sh
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address localhost
```

[Model notes and test cases](MODEL_NOTES.md) · [Example notebook](demo.ipynb)
