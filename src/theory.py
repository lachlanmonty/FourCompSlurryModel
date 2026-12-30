"""Illustrated guide to the horizontal pipeline model."""
from pathlib import Path

import streamlit as st


REF = Path(__file__).resolve().parents[1] / "ref"


def render_theory(diameter_mm):
    st.subheader("How the four components work")
    st.write(
        "Two slurries can have the same median particle size and behave very differently. "
        "One might contain mostly sand of a similar size. The other might mix fine silt "
        "with coarse gravel. The fines change the liquid’s properties, while the gravel "
        "can slide along the bottom of the pipe. GIW models both effects in the same flow."
    )

    st.markdown("### 1. Split the solids by size")
    st.write(
        "Read the cumulative percentage passing at each cutoff. The difference between "
        "successive readings gives the share of solids in that size band. For example, "
        "if 25% passes 40 µm and 50% passes 200 µm, the band between them contains 25% of the solids."
    )
    st.image(str(REF / "4-component-model.png"),
             caption="GIW · Slide 7 — The four fractions add up to 100% of the solids.")
    st.markdown("""
| Fraction | Particle size | How the model treats it |
|---|---|---|
| **Xf** · Carrier fines | Below 40 µm | Fines mix with the liquid and change the carrier density and viscosity. |
| **Xp** · Pseudo-homogeneous | 40–200 µm | Turbulence supports the particles. They add density without further increasing viscosity. |
| **Xh** · Heterogeneous | 200 µm to 1.5% of pipe diameter | Turbulence carries part of the load. Contact with the pipe wall supports the rest. |
| **Xs** · Fully stratified | Above 1.5% of pipe diameter | Coarse particles move along the bottom. Sliding friction accounts for their extra resistance. |
""")
    st.info(
        f"**Your pipe** · At {diameter_mm:,.2f} mm internal diameter, the boundary between "
        f"Xh and Xs is **{15 * diameter_mm:,.2f} µm**. Increasing the diameter moves the "
        "boundary up, so some grains can move from Xs into Xh even when the sieve data stays the same."
    )
    st.write(
        "The calculator interpolates between sieve readings on a logarithmic size scale. "
        "It assumes one solids density, so mass and volume shares match. The fractions "
        "describe the solids alone. At 20% solids by volume, a 25% share occupies 5% "
        "of the total slurry volume."
    )

    st.divider()
    st.markdown("### 2. Build the friction curve")
    st.latex(r"i_m = i_f + \Delta i_p + \Delta i_h + \Delta i_s")
    st.write(
        "At each velocity, the calculation starts with the liquid and fines. Their density "
        "and viscosity, together with pipe diameter and roughness, determine the carrier "
        "friction through the Darcy–Weisbach equation. Each coarser fraction adds only "
        "its extra resistance."
    )
    st.image(str(REF / "friction-loss.png"),
             caption="GIW · Slide 12 — The total curve sums the four contributions at each speed.")
    st.write(
        "The fractions interact. Each coarser group travels through a mixture that already "
        "contains the finer particles. GIW accounts for the density of that mixture and "
        "uses empirical factors to describe how grains support one another. This support "
        "matters more at lower speeds, when particles concentrate near the bottom."
    )
    st.markdown(
        "**Reading the vertical axis** · A gradient of 0.060 m/m means a loss of 60 m "
        "of water head per kilometre, or about 589 kPa/km. To express that loss in "
        "metres of slurry head, divide the water head by the slurry specific gravity."
    )

    st.divider()
    st.markdown("### 3. Read the operating point")
    st.image(str(REF / "example.png"),
             caption="GIW · Slide 30 — Equal solids fractions in a 489 mm pipe. The app opens with a matching example.")
    st.markdown(
        "**Which particles account for the most loss?** At 4.5 m/s in the default "
        "example, stratified grains make up 25% of the solids but account for about "
        "44% of the calculated friction. Sliding along the wall makes this fraction "
        "particularly influential."
    )
    st.markdown(
        "**Which particles set the higher deposition estimate?** In the same example, "
        "the heterogeneous estimate is 3.92 m/s and the stratified estimate is 3.36 m/s. "
        "The operating point lies about 0.58 m/s above the higher estimate. The fraction "
        "that contributes most to friction can differ from the one that sets this threshold."
    )
    st.markdown(
        "**What do the dotted lines mean?** The calculator estimates the onset of a "
        "stationary bed for each active coarse fraction. For Xh it uses the median size "
        "within that band, which can differ from the overall D50. For Xs it uses the "
        "1.5% pipe diameter cutoff. Terminal settling velocity describes a particle "
        "falling through fluid, a different motion from transport along a pipe."
    )
    st.warning(
        "Use these estimates for screening. Operating above both does not guarantee "
        "deposit-free flow. Below stationary deposition, a bed changes the flow area "
        "and roughness, invalidating the model. This calculator covers horizontal friction "
        "with a Newtonian carrier and excludes static lift and pump performance."
    )
    st.caption(
        "R. J. Visintainer · The 4-Component Models for Slurry Pipeline Friction and Pump "
        "Solids Effect · © 2022 GIW Industries Inc. · Flow regimes and interactions, slides "
        "4–8 · Friction and deposition, 12–28 · Examples, 30–37 · Limits, 38–41."
    )
    reference = REF / "GIW 4-Component Model Summary 2022-09-03.pdf"
    with reference.open("rb") as pdf:
        st.download_button("Download GIW reference (PDF)", pdf, reference.name,
                           mime="application/pdf", on_click="ignore")
