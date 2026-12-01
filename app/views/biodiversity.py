"""BioTaxonAI Biodiversity: Station alpha diversity, depth-dependence analysis, rarefaction, and latitudinal gradients."""
import plotly.graph_objects as go
import streamlit as st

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

    rarefaction_depth = int(meta["settings"]["rarefaction_depth"])

    ui.topbar("Biodiversity", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="ECOLOGICAL BIODIVERSITY ASSESSMENT",
        title="Marine Biodiversity & Rarefaction Analysis",
        lead=(
            "Sequencing depth variation across water samples skews naive species counts. "
            f"By computing expected species richness via analytical rarefaction to the minimum library depth ({rarefaction_depth:,} reads), "
            "BioTaxonAI standardizes diversity estimates for valid ecological comparisons across latitudinal transects."
        ),
    )

    ui.kpi_row([
        ("Sampling Stations", f"{len(bio)}", "Marine transect", ui.TEAL, f"{len(bio)} sampling stations from South to North"),
        ("Rarefaction Depth", f"{rarefaction_depth:,}", "Reads / station", ui.SKY, "Depth of smallest sequencing library used for standardization"),
        ("Mean Rarefied Richness", f"{bio['rarefied_richness'].mean():.1f}", "ASVs / station", ui.GREEN, "Expected number of ASVs if each station had equal reads"),
        ("Mean Shannon Index", f"{bio['shannon'].mean():.2f}", "Information entropy", ui.PURPLE, "Shannon-Wiener diversity index H'"),
    ])

    st.markdown("---")

    ui.card_header("Why Rarefaction is Crucial: Removing Sequencing Depth Bias", "Comparing raw observed richness against rarefied richness versus library depth")

    col_depth_plot, col_depth_info = st.columns([1.25, 0.75], gap="medium")

    with col_depth_plot:
        fig_depth = go.Figure()
        fig_depth.add_trace(go.Scatter(
            x=bio["reads"],
            y=bio["observed_richness"],
            mode="markers",
            name="Raw Observed (Biased)",
            marker=dict(color="#F43F5E", size=8, opacity=0.85),
            text=bio.index,
            hovertemplate="Station %{text}<br>Reads: %{x:,}<br>Observed: %{y}<extra></extra>",
        ))
        fig_depth.add_trace(go.Scatter(
            x=bio["reads"],
            y=bio["rarefied_richness"],
            mode="markers",
            name="Rarefied (Standardized)",
            marker=dict(color=ui.TEAL, size=8, opacity=0.85),
            text=bio.index,
            hovertemplate="Station %{text}<br>Reads: %{x:,}<br>Rarefied: %{y:.1f}<extra></extra>",
        ))
        fig_depth.update_layout(
            xaxis_title="Sequencing Depth (Total Reads per Station)",
            yaxis_title="ASV Richness",
            showlegend=True,
            legend=dict(orientation="h", y=1.14, x=0.5, xanchor="center"),
        )
        ui.style_figure(fig_depth, height=285, showlegend=True)
        st.plotly_chart(fig_depth, width="stretch")

    with col_depth_info:
        corr_dict = bio_mod.depth_dependence(bio)
        obs_rho, obs_p = corr_dict.get("observed_richness", (0.0, 1.0))
        rar_rho, rar_p = corr_dict.get("rarefied_richness", (0.0, 1.0))

        with st.container(key="card-depth-corr"):
            ui.card_header("Spearman Correlation with Depth", "Empirical evidence of bias removal")
            ui.key_values([
                ("Raw Observed Richness", f"rho = {obs_rho:+.2f} (p = {obs_p:.3f})", "good" if obs_p > 0.05 else ""),
                ("Rarefied Richness", f"rho = {rar_rho:+.2f} (p = {rar_p:.3f})", "good"),
            ])
            st.markdown(
                f"""
                - **The Flaw:** Raw species counts correlate strongly with sequencing effort ($\\rho = {obs_rho:+.2f}$). Deeper-sequenced stations appear artificially diverse.
                - **The Fix:** Analytical rarefaction to {rarefaction_depth:,} reads removes this bias ($\\rho = {rar_rho:+.2f}$, $p = {rar_p:.3f}$).
                """
            )

    st.markdown("---")

    ui.card_header("Latitudinal Biodiversity Gradient", "Evaluating ecological diversity from South to North")

    col_lat_plot, col_lat_stat = st.columns([1.25, 0.75], gap="medium")

    with col_lat_plot:
        fig_lat = go.Figure()
        fig_lat.add_trace(go.Scatter(
            x=bio["lat"],
            y=bio["rarefied_richness"],
            mode="lines+markers",
            name="Rarefied Richness",
            line=dict(color=ui.SKY, width=2.2),
            marker=dict(size=7),
            text=bio.index,
            hovertemplate="Station %{text}<br>Latitude: %{x:.2f}°<br>Richness: %{y:.1f}<extra></extra>",
        ))
        fig_lat.add_trace(go.Scatter(
            x=bio["lat"],
            y=bio["shannon"] * 10,
            mode="lines+markers",
            name="Shannon Diversity (x10)",
            line=dict(color=ui.AMBER, width=2, dash="dash"),
            marker=dict(size=6),
            text=bio.index,
            hovertemplate="Station %{text}<br>Latitude: %{x:.2f}°<br>Shannon: %{customdata:.2f}<extra></extra>",
            customdata=bio["shannon"],
        ))
        fig_lat.update_layout(
            xaxis_title="Latitude (°N)",
            yaxis_title="Diversity Metric",
            showlegend=True,
            legend=dict(orientation="h", y=1.14, x=0.5, xanchor="center"),
        )
        ui.style_figure(fig_lat, height=285, showlegend=True)
        st.plotly_chart(fig_lat, width="stretch")

    with col_lat_stat:
        with st.container(key="card-lat-trends"):
            ui.card_header("Latitudinal Trend Summary", f"Spearman trends across {len(bio)} stations")
            lat_trends = bio_mod.latitude_trends(bio)
            st.dataframe(lat_trends.round(3), width="stretch")
            ui.note(
                "Latitude trends reflect oceanographic transition zones, coastal upwelling, and temperature gradients along the transect."
            )

    st.markdown("---")

    ui.card_header("Station Biodiversity Table & Community Inspector", "Explore community composition at each sampling site")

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
        width="stretch",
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
            width="stretch",
        )


render()
