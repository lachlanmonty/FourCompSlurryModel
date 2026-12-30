"""Particle distribution editor and readouts for the local calculator."""
import numpy as np
import plotly.graph_objects as go
import streamlit as st

from .distribution import passing_size, split_psd

PLOT_HEIGHT = 340
ROW_HEIGHT = 32
MARKERS = [(20, "#cb671b"), (50, "#8656c5"), (80, "#12886b")]


def distribution_plot(size, passing, percentiles, cutoff):
    fig = go.Figure()
    # Leave space for endpoint markers without expanding to unmeasured cutoffs.
    low, high = np.log10([size[0], size[-1]])
    pad = .05 * (high - low)
    for cut in (40, 200, cutoff):
        if size[0] <= cut <= size[-1]:
            fig.add_vline(x=cut, line=dict(color="rgba(125,137,154,.75)", dash="dot", width=1),
                          layer="below")
    fig.add_scatter(
        x=size, y=passing, mode="lines+markers", fill="tozeroy",
        fillcolor="rgba(16,148,163,.065)", line=dict(color="#11849a", width=3),
        marker=dict(size=7, color="white", line=dict(color="#11849a", width=2)),
        hovertemplate="%{x:,.2f} µm · %{y:.1f}% passing<extra></extra>",
    )
    for percent, color, diameter in percentiles:
        if diameter is None:
            continue
        # Guides stop at the curve so they don't cross the other percentiles.
        fig.add_scatter(
            x=[10**(low-pad), diameter, diameter], y=[percent, percent, 0],
            mode="lines", line=dict(color=color, width=1.3, dash="dash"),
            opacity=.7, hoverinfo="skip",
        )
        position = "bottom right" if np.log10(diameter) < (low+high)/2 else "top left"
        fig.add_scatter(
            x=[diameter], y=[percent], mode="markers+text",
            text=[f"<b>D{percent}</b>"], textposition=position,
            textfont=dict(color=color, size=14),
            marker=dict(size=13, color=color, line=dict(color="white", width=2)),
            hovertemplate=f"D{percent} · {diameter:,.2f} µm · {percent}% passing<extra></extra>",
        )
    fig.update_layout(
        height=PLOT_HEIGHT, showlegend=False, margin=dict(t=10, b=8, l=8, r=12),
        xaxis=dict(type="log", range=[low-pad, high+pad], title="Particle size (µm)",
                   dtick=1 if high-low >= 1 else "D1", ticks="outside",
                   showgrid=True, gridcolor="rgba(125,137,154,.32)",
                   minor=dict(dtick="D1", ticks="outside", ticklen=3,
                              showgrid=True, gridcolor="rgba(125,137,154,.13)")),
        yaxis=dict(range=[-2, 103], dtick=10, ticksuffix="%", zeroline=False,
                   showgrid=True, gridcolor="rgba(125,137,154,.19)"),
    )
    return fig


def render_psd(example, mm):
    cutoff = 15 * mm
    st.subheader("Particle size distribution")
    left, right = st.columns([.36, .64], gap="medium")
    left.markdown("**Input** · Sieve data")
    right.markdown("**Result** · Cumulative passing")
    table = left.data_editor(
        example, key="sample", num_rows="dynamic", hide_index=True,
        row_height=26, height=PLOT_HEIGHT + ROW_HEIGHT * len(MARKERS),
        column_config={
            "Size (µm)": st.column_config.NumberColumn("Size (µm)", min_value=0),
            "Passing (%)": st.column_config.NumberColumn("Passing (%)", min_value=0, max_value=100),
        },
    ).dropna(how="all")
    left.caption("Paste size and % passing from Excel. Delete unused rows.")
    left.download_button("Example CSV", example.to_csv(index=False), "example.csv", type="tertiary")
    try:
        fractions, median, size, passing = split_psd(*table.to_numpy().T, mm)
    except ValueError as error:
        right.error(str(error))
        st.stop()

    percentiles = [(p, color, passing_size(size, passing, p)) for p, color in MARKERS]
    stack = right.container(gap=None)
    stack.plotly_chart(distribution_plot(size, passing, percentiles, cutoff),
                       config={"displaylogo": False, "scrollZoom": False})
    rows = []
    for p, color, d in percentiles:
        value = f"{d:,.1f} <small>µm</small>" if d is not None else "<small>Out of range</small>"
        rows.append(f"""<div>
            <b><i style="background:{color}"></i>D{p}</b>
            <small>{p}% passing</small><strong>{value}</strong>
        </div>""")
    stack.html(f"""
    <style>
    .psd-values {{background:rgba(120,140,155,.075);border-radius:12px;padding:0 14px}}
    .psd-values div {{height:{ROW_HEIGHT}px;display:grid;grid-template-columns:24% 1fr auto;
        align-items:center;font-size:15px;font-variant-numeric:tabular-nums}}
    .psd-values div+div {{border-top:1px solid rgba(120,140,155,.18)}}
    .psd-values i {{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:8px}}
    .psd-values small {{font-weight:400;opacity:.75;font-size:13px}}
    </style>
    <div class="psd-values">{''.join(rows)}</div>
    """)
    right.caption("Logarithmic size scale · Dotted lines mark the component cutoffs within the measured range.")

    st.markdown("**Solids split** · Share of total solids")
    boundary = f"{cutoff:,.2f}".rstrip("0").rstrip(".")
    bands = ["Below 40", "40–200", f"200–{boundary}", f"Above {boundary}"]
    components = ["Carrier fines", "Pseudo-homogeneous", "Heterogeneous", "Stratified"]
    lines = "".join(
        f"<tr><td><b>{symbol}</b></td><td>{name}</td><td>{band}</td><td><b>{part:.2%}</b></td></tr>"
        for symbol, name, band, part in zip(("Xf", "Xp", "Xh", "Xs"), components, bands, fractions)
    )
    st.html(f"""
    <style>
    table.psd-split {{width:100%;border-collapse:collapse;font-size:15px;font-variant-numeric:tabular-nums}}
    table.psd-split :is(th,td) {{text-align:left;padding:8px 10px;border:0;
        border-bottom:1px solid rgba(120,140,155,.20)}}
    table.psd-split th {{font-size:13px;font-weight:500;background:rgba(120,140,155,.075)}}
    table.psd-split :is(th,td):nth-last-child(-n+2) {{text-align:right}}
    </style>
    <div style="overflow-x:auto"><table class="psd-split" aria-label="Solids split">
    <thead><tr><th>Variable</th><th>Component</th><th>Size (µm)</th><th>Share</th></tr></thead>
    <tbody>{lines}</tbody></table></div>
    """)
    note = f"Stratified cutoff **{boundary} µm** (1.5% of pipe diameter)"
    if median is not None:
        note += f" · Heterogeneous d50 **{median:,.2f} µm**"
    st.caption(note)
    return table, fractions, median
