
# FourCompSlurryModel

Python implementation of the [4-Component Slurry Model](https://www.ksb.com/en-us/services/service-for-slurry-pumps/hydraulic-lab).

## Quick start

With Python 3.10 or later, open a terminal in the repository root.
Create a virtual environment once with `python -m venv .venv`.
Activate it with `.\.venv\Scripts\Activate.ps1` in Windows PowerShell
or `source .venv/bin/activate` on macOS and Linux.

```sh
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address localhost
```

Open the local URL printed in the terminal if your browser doesn't open
automatically. Press Ctrl+C in the terminal to stop the calculator.

## Using the calculator

The initial PSD is synthetic and reproduces the page 30 component inputs.
Paste two numeric columns (µm and cumulative percent passing). Use 25 for 25%, with one solids density.
The app interpolates passing linearly against log size, including the midpoint
of passing within the heterogeneous band for its median. Outside the measured
range only 0% and 100% tails are extended. The mass and volume selector reinterprets the entered
percentage. Export the current calculation before closing the browser.

Water head uses 9.81 kPa/m (GIW slide 12). Terminal velocity refers to the
0.015 D reference particle in the existing V100 correlation, not the maximum
particle size or a recommended transport speed. Scope is horizontal friction only.

## Tests and Python example

Run the tests from the repository root with the environment activated.

```sh
python -m unittest discover -s tests -v
```

The calculation uses NumPy. Matplotlib renders the demo and its integration test.
Open [demo.ipynb](demo.ipynb) in a Jupyter environment for the velocity sweep.

```python
from src.FourCompSlurryModel import pressure_gradient

result = pressure_gradient(
    4.5, D=0.489, e=2e-6, Ss=2.65, Cv=0.20,
    Xf=0.25, Xp=0.25, Xh=0.25, Xs=0.25,
    d50_h=0.00068, mu_l=0.001307,
)
print(result["i_m"])  # approximately 0.06075 m/m
```

Pass a speed in m/s or a sequence of speeds as the first argument. Use metres
for pipe diameter, roughness and particle diameter, and Pa.s for viscosity.
Specify the four solids fractions as proportions summing to one. Omit
`d50_h` when the heterogeneous fraction is absent. The result contains
`i_m`, the sum of `i_f`, `delta_i_p`, `delta_i_h` and `delta_i_s`, plus
the component deposition estimates `Vsm_h` and `Vsm_s` in m/s.

This calculation covers horizontal friction with a Newtonian carrier.
It warns when any speed is below an active component deposition estimate.
The estimates are a screening check. GIW excludes flow below stationary
deposition from the model's validity range (page 41).

## Checking the GIW examples

[Reference slides](ref/GIW%204-Component%20Model%20Summary%202022-09-03.pdf)
pages 30-37 supply eight plots covering seven distinct mixtures. Pages 30
and 34 repeat the same case. [Test data](tests/giw.csv) records the four
fraction weights and approximate black-curve readings at 4.5, 6 and 7.5 m/s.
Equal weights give exact thirds where the slides display 0.33.

The tests use approximate water properties at 10 degrees C (Sl = 1,
mu_l = 0.001307 Pa.s). The calculated page 30 mixture gravity is 1.330
versus 1.328 on the slide. The original notebook's 20 degree C case
is also checked separately, including its rounded particle diameter.

The comparison tolerances are 0.003 m/m for totals and 0.0015 m/m for
page 30 component annotations. These are project regression thresholds
for approximate graph readings and property differences. They do not
establish predictive accuracy. The tests also check the numerical
solver, high velocities, invalid inputs and headless notebook rendering.
GitHub Actions runs the suite on pushes and pull requests.

## Flow regimes

![friction-loss](ref/friction-loss.png)
The four slurry flow regimes are:

- Carrier Fluid
- Pseudo-homogeneous
- Heterogeneous
- Fully Stratified

![4-component-model](ref/4-component-model.png)

The Carrier Fluid regime considers particles smaller than 40 μm. These solid particles mix with liquid in such a way that mixture viscosity is affected.

The Pseudo-homogeneous regime considers particles larger than 40 μm and smaller than 200 μm. Due to the turbulence, the solid particles are supported within the fluid. The mixture's viscosity is not affected by this regime.

The Heterogeneous regime considers particles larger than 200 μm and smaller than 1.5% of the pipe's diameter (μm). Particles of this size begin to settle creating a heterogeneous mixture where the solids are found in greater concentration at the bottom of the pipe. Turbulence in the fluid and contact with the pipe wall support these solids from settling out of the fluid.

The Fully Stratified regime considers particles larger than 1.5% of the pipe's diameter (μm). Solids are primarily supported by the pipe wall and will slide along the bottom of the pipe. A sliding bed friction model is used for this flow regime.

Reference:

- [AFT Fathom 4-Component Slurry Model](https://docs.aft.com/fathom13/4-Component-Slurry-Model.html)
- [GIW Industries Inc.](https://www.ksb.com/en-us/services/service-for-slurry-pumps/hydraulic-lab)
