"""Local horizontal pipeline calculator."""
import io
import warnings

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from src import FourCompSlurryModel as model
from src.psd_view import render_psd
from src.interpretation import interpret
from src.theory import render_theory

st.set_page_config(page_title="Slurry | Pipeline hydraulics", layout="wide")
names = ["Carrier", "Pseudo-homogeneous", "Heterogeneous", "Stratified"]
colors = ["#147c92", "#8e71ce", "#d9902f", "#c75354"]
example = pd.DataFrame({"Size (µm)": [10., 40., 200., 680., 7335., 12000.],
                        "Passing (%)": [0., 25., 50., 62.5, 75., 100.]})
with st.sidebar:
    st.subheader("Pipeline")
    mm = st.number_input("Internal diameter (mm)", 14., value=489.)
    rough = st.number_input("Roughness (mm)", 0., value=0.002, format="%.4f", step=.001)
    length = st.number_input("Length (m)", 0., value=1000.)
    area = np.pi * (mm / 2000)**2
    if st.radio("Operating point", ["Velocity", "Flow rate"], horizontal=True) == "Velocity":
        v = st.number_input("Velocity (m/s)", .001, value=4.5, step=.1, format="%.3f")
    else:
        v = st.number_input("Flow rate (m³/h)", .01, value=1500.) / (3600 * area)
    st.subheader("Slurry")
    solid = st.number_input("Solids density (kg/m³)", 1., value=2650.)
    liquid = st.number_input("Liquid density (kg/m³)", 1., value=1000.)
    visc = st.number_input("Liquid viscosity (mPa·s)", .001, value=1.307, format="%.3f")
    basis = st.radio("Solids basis", ["Volume", "Mass"], horizontal=True)
    c = st.number_input("Solids (%)", 0., 99.99, 20.) / 100
    cv = c if basis == "Volume" else c * liquid / (solid * (1-c) + c * liquid)
    with st.expander("Advanced settings"):
        friction = st.number_input("Sliding friction coefficient", .01, value=.5)
        vmax = st.number_input("Plot upper speed (m/s)", 1., value=10.)
    if st.button("Reset inputs"):
        st.session_state.clear()
        st.rerun()

st.caption("PIPELINE HYDRAULICS    /    GIW FOUR-COMPONENT MODEL")
st.title("Slurry transport")
calculator, theory = st.tabs(["Calculator", "Theory"])
# Keep the guide available even when input validation stops the calculator.
with theory:
    render_theory(mm)

with calculator:
    st.caption("Horizontal pipe · Newtonian carrier · Results update as you edit. Start with the example or enter your own distribution.")
    table, x, median = render_psd(example, mm)

    if solid <= liquid or rough >= mm:
        st.error("Solids must be denser than liquid and roughness smaller than pipe diameter.")
        st.stop()
    params = dict(D=mm/1000, e=rough/1000, Ss=solid/1000, Sl=liquid/1000, Cv=cv,
                  Xf=x[0], Xp=x[1], Xh=x[2], Xs=x[3], d50_h=median*1e-6 if median else None,
                  mu_l=visc/1000, mu_s=friction)
    speeds = np.unique(np.r_[np.linspace(min(.5,v), max(vmax,v), 200), v])
    idx = np.searchsorted(speeds, v)
    try:
        with warnings.catch_warnings(), np.errstate(all="raise"):
            warnings.filterwarnings("ignore", message="Velocity below a component.*")
            warnings.filterwarnings("ignore", message="D outside GIW.*")
            result = model.pressure_gradient(speeds, **params)
    except (ValueError, RuntimeError, ArithmeticError) as error:
        st.error(str(error))
        st.stop()
    vh, vs = result["Vsm_h"], result["Vsm_s"]
    limit = max(vh or 0, vs or 0)
    density = liquid + cv * (solid-liquid)
    gradient = result["i_m"][idx]
    st.subheader("Operating point")
    if limit and v <= limit:
        st.warning("At or below a component deposition estimate. Stationary deposits may invalidate the friction prediction.")
    if limit and not 75 <= mm <= 1500:
        st.warning("Outside the GIW V100 estimate range of 75–1500 mm.")
    if visc > 8:
        st.warning("Liquid viscosity exceeds the 8 mPa·s discussed on GIW slide 41.")
    for col,(label,value) in zip(st.columns(4), [
            ("Line velocity", f"{v:.3f} m/s"),
            ("Deposition estimate", f"{limit:.3f} m/s" if limit else "N/A"),
            ("Water head", f"{1000*gradient:.2f} m/km"),
            ("Friction loss", f"{9.81*length*gradient:.2f} kPa")]):
        col.metric(label,value)
    st.caption(f"{area*v*3600:,.1f} m³/h · {density:,.1f} kg/m³ mixture · {100*cv:.2f}% by volume · {100*cv*solid/density:.2f}% by mass")
    fig = go.Figure()
    data = {"Velocity (m/s)": speeds, "Total (m/m)": result["i_m"]}
    for name,field,color in zip(names+["Total"], ["i_f","delta_i_p","delta_i_h","delta_i_s","i_m"], colors+["#328554"]):
        data[name+" (m/m)"] = result[field]
        fig.add_scatter(x=speeds,y=result[field],name=name,mode="lines",
                        line=dict(color=color,width=4 if field=="i_m" else 2))
    label_count = 0
    if limit:
        fig.add_vrect(x0=speeds[0], x1=max(speeds[0], min(limit,speeds[-1])),
                      fillcolor="#d9902f",opacity=.13,line_width=0)
        # Labels stack from the plot edge upwards.
        for name,value,color in [("Stratified",vs,colors[3]),("Heterogeneous",vh,colors[2])]:
            if value and speeds[0] <= value <= speeds[-1]:
                fig.add_vline(x=value,line_color=color,line_dash="dot")
                fig.add_annotation(
                    x=value, y=1, yref="paper", yanchor="bottom",
                    xanchor="left" if value <= speeds[-1] / 2 else "right",
                    text=f"<b>{name} deposition</b> · {value:.2f} m/s",
                    ax=0, ay=-10-32*label_count, arrowcolor=color, arrowwidth=2,
                    bordercolor=color, borderpad=4, bgcolor="white",
                    font=dict(color="#283747", size=12), captureevents=False,
                )
                label_count += 1
    accent = "#d94614"
    guide = dict(color=accent, width=2, dash="dash")
    fig.add_shape(type="line", x0=v, x1=v, y0=0, y1=gradient, line=guide)
    fig.add_shape(type="line", x0=0, x1=v, y0=gradient, y1=gradient, line=guide)
    fig.add_scatter(x=[v], y=[gradient], mode="markers", name="Operating point",
                    marker=dict(symbol="diamond", size=19, color=accent,
                                line=dict(color="white", width=2)))
    fig.add_annotation(
        x=v, y=gradient,
        text=f"<b>Operating point</b><br>{v:.2f} m/s · {gradient:.4f} m/m",
        ax=38 if v <= speeds[-1] / 2 else -38,
        xanchor="left" if v <= speeds[-1] / 2 else "right",
        ay=48 if gradient > .65 * max(result["i_m"]) else -48,
        arrowcolor=accent, arrowwidth=2, standoff=12,
        bgcolor="#fff5ed", bordercolor=accent, borderpad=5,
        font=dict(color="#802e0b", size=13), captureevents=False,
    )
    fig.update_layout(xaxis_title="Line velocity (m/s)",yaxis_title="Water head gradient (m/m)",
                      legend_orientation="h", margin=dict(t=15+32*label_count,l=10,r=10,b=10),
                      height=450+32*label_count, hovermode="x unified")
    fig.update_traces(hovertemplate="%{y:.4f} m/m<extra>%{fullData.name}</extra>")
    tick_step = max(1, int(np.ceil(speeds[-1] / 12)))
    fig.update_xaxes(
        range=[0, float(speeds[-1]) * 1.02], hoverformat=".2f",
        tick0=0, dtick=tick_step, showgrid=True, gridcolor="rgba(128,128,128,0.32)",
        minor=dict(tick0=0, dtick=tick_step / 2, showgrid=True,
                   gridcolor="rgba(128,128,128,0.16)"),
    )
    fig.update_yaxes(rangemode="tozero", minallowed=0, showgrid=True,
                     gridcolor="rgba(128,128,128,0.25)")
    st.plotly_chart(fig)
    st.caption("Shading indicates speeds below the higher active deposition estimate. Dotted lines mark component estimates within the plot. These are screening values only.")
    sf = model.Sf(liquid/1000,x[0],cv,solid/1000)
    mu = model.mu_f(visc/1000,model.Cvf(cv,x[0]))
    v100 = model.V100_s(mm/1000, solid/1000, sf)
    details = {"Heterogeneous deposition (m/s)":vh, "Stratified deposition (m/s)":vs,
               "Terminal settling at 0.015 D (m/s)":v100**3/(1800*9.81*mm/1000),
               "Pseudo-homogeneous V100 (m/s)":v100, "Carrier density (kg/m³)":sf*1000,
               "Carrier viscosity (mPa·s)":mu*1000, "Reynolds number":model.re_number(sf,mu,mm/1000,v),
               "Darcy friction factor":model.swamee_jain(rough/1000,mm/1000,sf,mu,v),
               "Pressure gradient (kPa/km)":9810*gradient, "Water head loss (m)":gradient*length}
    st.subheader("Calculation details")
    st.caption("Terminal settling is the GIW slide 28 reference particle estimate, even if that size is absent. Blank deposition values indicate inactive components.")
    df = pd.DataFrame(data)
    df["Below deposition estimate"] = speeds < limit
    rows = []
    for label, value in {**details, **df.iloc[idx].to_dict()}.items():
        parameter, _, unit = label.partition(" (")
        rows.append((parameter, value, unit.removesuffix(")") or "—"))
    summary = pd.DataFrame(rows, columns=["Parameter", "Value", "Unit"])
    display_values = []
    for parameter, value, unit in rows:
        places = {"m/s": 2, "mPa·s": 3, "m/m": 4}.get(unit, 2)
        if parameter == "Reynolds number":
            places = 0
        elif parameter == "Darcy friction factor":
            places = 5
        if pd.isna(value):
            display_values.append("—")
        elif isinstance(value, (bool, np.bool_)):
            display_values.append("Yes" if value else "No")
        elif value != 0 and round(float(value), places) == 0:
            display_values.append(f"{value:.2e}")
        else:
            display_values.append(f"{value:,.{places}f}")
    st.table(summary.assign(Value=display_values).set_index("Parameter"))
    buffer = io.BytesIO()
    with pd.ExcelWriter(buffer,engine="openpyxl") as writer:
        pd.Series({**params,"Length (m)":length,"Velocity (m/s)":v},name="SI inputs").to_excel(writer,sheet_name="Inputs")
        table.to_excel(writer,sheet_name="PSD",index=False)
        summary.to_excel(writer,sheet_name="Operating point",index=False)
        df.to_excel(writer,sheet_name="Sweep",index=False)
        for sheet in writer.sheets.values():
            for column in sheet.columns:
                sheet.column_dimensions[column[0].column_letter].width = max(18,len(str(column[0].value))+3) if column[0].column != 1 else 42
    st.download_button("Download Excel results",buffer.getvalue(),"slurry.xlsx",type="primary")

    st.subheader("What the results mean")
    check, explanation = interpret(result, idx, v, length, cv, x)
    if limit and v <= limit:
        st.warning(f"{check} {explanation}")
    else:
        st.markdown(check)
        st.markdown(explanation)
    st.caption("Horizontal pipe friction with a Newtonian carrier. Excludes elevation changes "
               "and pump performance. Source: R. J. Visintainer, GIW (2022), "
               "The 4-Component Models for Slurry Pipeline Friction and Pump Solids Effect, "
               "slides 4, 12, 17–27 and 38–41.")
