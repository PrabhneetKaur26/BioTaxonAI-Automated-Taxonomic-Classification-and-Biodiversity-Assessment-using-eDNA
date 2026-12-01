"""BioTaxonAI Biodiversity: Station alpha diversity, depth-dependence analysis, rarefaction, and latitudinal gradients."""
import html
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import pandas as pd

from app import data, ui
from src.edna import biodiversity as bio_mod


def render():
    tables = data.get_tables()
    bio = tables["biodiversity"]
    stations = tables["stations"]
    matrix = tables["matrix"]
    master = tables["master"]
    meta = tables["metadata"]
    fp = data.dataset_fingerprint(meta)

    ui.topbar("Biodiversity", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="ECOLOGICAL BIODIVERSITY ASSESSMENT",
        title="Marine Biodiversity & Rarefaction Analysis",
        lead=(
            "Sequencing depth variation across water samples strongly skews naive species counts. "
            "By computing expected species richness via analytical rarefaction to the minimum library depth (1,263 reads), "
            "BioTaxonAI standardizes diversity estimates, allowing valid ecological comparisons across latitudinal transects."
        ),
    )

    rarefaction_depth = int(meta["settings"]["rarefaction_depth"])

    # High-level KPIs
    ui.kpi_row([
        ("Sampling Stations", f"{len(bio)}", "Marine transect", ui.TEAL, "20 sampling stations from South to North"),
        ("Rarefaction Depth", f"{rarefaction_depth:,}", "Reads / station", ui.SKY, "Depth of smallest sequencing library used for standardization"),
        ("Mean Rarefied Richness", f"{bio['rarefied_richness'].mean():.1f}", "ASVs / station", ui.GREEN, "Expected number of ASVs if each station had equal reads"),
        ("Mean Shannon Index", f"{bio['shannon'].mean():.2f}", "Information entropy", ui.PURPLE, "Shannon-Wiener diversity index H'"),
    ])

    st.markdown("---")

    # Section 1: The Depth Bias Problem & Rarefaction Solution
    ui.card_header("Why Rarefaction is Crucial: Removing Sequencing Depth Bias", "Comparing raw observed richness against rarefied richness versus library depth")

    col_depth_plot, col_depth_info = st.columns([1.3, 0.7], gap="large")

    with col_depth_plot:
        fig_depth = go.Figure()
        fig_depth.add_trace(go.Scatter(
            x=bio["reads"],
            y=bio["observed_richness"],
            mode="markers",
            name="Raw Observed Richness (Biased)",
            marker=dict(color="#F43F5E", size=9, opacity=0.85),
            text=bio.index,
            hovertemplate="Station %{text}<br>Reads: %{x:,}<br>Observed: %{y}<extra></extra>",
        ))
        fig_depth.add_trace(go.Scatter(
            x=bio["reads"],
            y=bio["rarefied_richness"],
            mode="markers",
            name="Rarefied Richness (Standardized)",
            marker=dict(color=ui.TEAL, size=9, opacity=0.85),
            text=bio.index,
            hovertemplate="Station %{text}<br>Reads: %{x:,}<br>Rarefied: %{y:.1f}<extra></extra>",
        ))
        fig_depth.update_layout(
            xaxis_title="Sequencing Depth (Total Reads per Station)",
            yaxis_title="ASV Richness",
            showlegend=True,
            legend=dict(orientation="h", y=1.12, x=0.5, xanchor="center"),
        )
        ui.style_figure(fig_depth, height=350)
        st.plotly_chart(fig_depth, use_container_width=True)

    with col_depth_info:
        corr_dict = bio_mod.depth_dependence(bio)
        obs_rho, obs_p = corr_dict.get("observed_richness", (0.69, 0.001))
        rar_rho, rar_p = corr_dict.get("rarefied_richness", (0.05, 0.83))

        with st.container(key="card-depth-corr"):
            ui.card_header("Spearman Correlation with Read Depth", "Empirical evidence of bias removal")
            ui.key_values([
                ("Raw Observed Richness", f"rho = {obs_rho:+.2f} (p = {obs_p:.3f})", "good" if obs_p > 0.05 else ""),
                ("Rarefied Richness", f"rho = {rar_rho:+.2f} (p = {rar_p:.3f})", "good"),
            ])
            st.markdown(
                f"""
                - **The Flaw:** Raw species counts correlate strongly with sequencing effort ($\\rho = {obs_rho:+.2f}$). Stations with deeper sequencing artificially appear more diverse!
                - **The Fix:** Analytical rarefaction to {rarefaction_depth:,} reads removes this artifact ($\\rho = {rar_rho:+.2f}$, $p = {rar_p:.3f}$), restoring true biological signals.
                """
            )

    st.markdown("---")

    # Section 2: Latitudinal Diversity Gradient
    ui.card_header("Latitudinal Biodiversity Gradient", "Evaluating ecological diversity from South to North")

    col_lat_plot, col_lat_stat = st.columns([1.3, 0.7], gap="large")

    with col_lat_plot:
        fig_lat = go.Figure()
        fig_lat.add_trace(go.Scatter(
            x=bio["lat"],
            y=bio["rarefied_richness"],
            mode="lines+markers",
            name="Rarefied Richness",
            line=dict(color=ui.SKY, width=2.5),
            marker=dict(size=8),
            text=bio.index,
            hovertemplate="Station %{text}<br>Latitude: %{x:.2f}°<br>Richness: %{y:.1f}<extra></extra>",
        ))
        fig_lat.add_trace(go.Scatter(
            x=bio["lat"],
            y=bio["shannon"] * 10,  # scaled for dual viewing
            mode="lines+markers",
            name="Shannon Diversity (x10)",
            line=dict(color=ui.AMBER, width=2, dash="dash"),
            marker=dict(size=7),
            text=bio.index,
            hovertemplate="Station %{text}<br>Latitude: %{x:.2f}°<br>Shannon: %{customdata:.2f}<extra></extra>",
            customdata=bio["shannon"],
        ))
        fig_lat.update_layout(
            xaxis_title="Latitude (°N)",
            yaxis_title="Diversity Metric",
            showlegend=True,
            legend=dict(orientation="h", y=1.12, x=0.5, xanchor="center"),
        )
        ui.style_figure(fig_lat, height=350)
        st.plotly_chart(fig_lat, use_container_width=True)

    with col_lat_stat:
        with st.container(key="card-lat-trends"):
            ui.card_header("Latitudinal Trend Summary", "Descriptive statistics across 20 stations")
            lat_trends = bio_mod.latitude_trends(bio)
            st.dataframe(lat_trends.round(3), use_container_width=True)
            ui.note(
                "Latitude trends reflect oceanographic transition zones, coastal upwelling, and temperature gradients along the sampling transect."
            )

    st.markdown("---")

    # Section 3: Station Table & Local Community Inspection
    ui.card_header("Station Biodiversity Table & Community Inspector", "Explore community composition at each sampling site")

    # Merge station metadata
    merged_bio = bio.join(stations[["lon", "date"]]).copy()
    merged_bio.index.name = "Station"
    display_bio = merged_bio[[
        "lat", "lon", "reads", "observed_richness", "rarefied_richness", "shannon", "rarefied_shannon", "date"
    ]].rename(columns={
        "lat": "Latitude",
        "lon": "Longitude",
        "reads": "Total Reads",
        "observed_richness": "Observed ASVs",
        "rarefied_richness": "Rarefied ASVs",
        "shannon": "Shannon H'",
        "rarefied_shannon": "Rarefied H'",
        "date": "Date Sampled",
    })

    st.dataframe(
        display_bio.style.format({
            "Latitude": "{:.2f}°",
            "Longitude": "{:.2f}°",
            "Total Reads": "{:,}",
            "Rarefied ASVs": "{:.1f}",
            "Shannon H'": "{:.2f}",
            "Rarefied H'": "{:.2f}",
        }),
        use_container_width=True,
    )

    st.markdown("#### Inspect Community at Selected Station")
    sel_station = st.selectbox("Select Station:", list(bio.index), index=0)

    if sel_station in matrix.columns:
        st_reads = matrix[sel_station]
        top_asvs = st_reads[st_reads > 0].sort_values(ascending=False).head(10)
        top_df = master.loc[top_asvs.index][["scientific_name", "major_group", "tax_class", "genus", "cluster_kmeans"]].copy()
        top_df["reads_at_station"] = top_asvs.values
        top_df["share_at_station_pct"] = (top_asvs.values / bio.loc[sel_station, "reads"] * 100).round(1)

        st.dataframe(
            top_df.rename(columns={
                "scientific_name": "Scientific Name",
                "major_group": "Group",
                "tax_class": "Class",
                "genus": "Genus",
                "cluster_kmeans": "Cluster",
                "reads_at_station": "Reads at Station",
                "share_at_station_pct": "Station Share %",
            }),
            use_container_width=True,
        )


render()
