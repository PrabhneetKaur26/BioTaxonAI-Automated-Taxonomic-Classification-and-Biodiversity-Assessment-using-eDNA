"""BioTaxonAI Sequence Space: 2D manifold embeddings (UMAP & PCA), clustering overlays, and nearest-neighbour sequence investigator."""
import html
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import pandas as pd

from app import data, ui
from src.edna import store


def render():
    tables = data.get_tables()
    master = tables["master"]
    matrix = tables["matrix"]
    stations = tables["stations"]
    Z = tables["Z"]
    meta = tables["metadata"]
    fp = data.dataset_fingerprint(meta)

    ui.topbar("Sequence Space", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="ALIGNMENT-FREE 2-D MANIFOLD VISUALIZATION",
        title="Explore eDNA Sequence Space",
        lead=(
            "Sequences are vectorized by 4-mer frequencies (256 dimensions) and reduced to 20 principal components (~70% variance). "
            "Here we visualize the manifold in 2D using UMAP or PCA. Observe how unlabelled sequence reads self-assemble into coherent taxonomic groupings."
        ),
    )

    # Filter & Controls bar
    col_proj, col_color, col_search = st.columns([1, 1.2, 1.8], gap="medium")

    with col_proj:
        projection = st.radio("Embedding:", ["UMAP (Non-linear)", "PCA (Linear PC1 vs PC2)"], horizontal=True)
        proj_prefix = "umap" if "UMAP" in projection else "pca"
        x_col, y_col = f"{proj_prefix}1", f"{proj_prefix}2"

    with col_color:
        color_choice = st.selectbox(
            "Color By:",
            ["K-Means Cluster", "Major Group (Validation)", "Isolation Forest Anomaly Score", "GC Content", "Log10 Total Reads", "Ward Cluster", "DBSCAN Cluster"],
            index=0,
        )

    with col_search:
        search_query = st.text_input(
            "Search / Filter ASVs:",
            placeholder="e.g. ASV_066, Clausocalanus, or DNA fragment (e.g. ACCTGAGG)",
            help="Type an ASV ID, genus, species, or 8+ bp DNA fragment to filter points.",
        )

    # Perform search filtering
    filtered_df = store.search_asvs(master, query=search_query)

    # Setup coloring
    df_plot = filtered_df.copy()
    hover_cols = {
        "asv_id": df_plot.index,
        "major_group": True,
        "tax_class": True,
        "genus": True,
        "scientific_name": True,
        "total_reads": ":,",
        "n_stations": True,
        "if_score": ":.3f",
        "cluster_kmeans": True,
        x_col: False,
        y_col: False,
    }

    if color_choice == "K-Means Cluster":
        df_plot["color_val"] = "Cluster " + df_plot["cluster_kmeans"].astype(str)
        fig = px.scatter(
            df_plot,
            x=x_col,
            y=y_col,
            color="color_val",
            color_discrete_sequence=ui.CLUSTER_COLORS,
            hover_name=df_plot.index,
            hover_data=hover_cols,
            labels={x_col: f"{proj_prefix.upper()} 1", y_col: f"{proj_prefix.upper()} 2", "color_val": "Cluster"},
        )
    elif color_choice == "Major Group (Validation)":
        fig = px.scatter(
            df_plot,
            x=x_col,
            y=y_col,
            color="major_group",
            color_discrete_map=ui.GROUP_COLORS,
            hover_name=df_plot.index,
            hover_data=hover_cols,
            labels={x_col: f"{proj_prefix.upper()} 1", y_col: f"{proj_prefix.upper()} 2", "major_group": "Group"},
        )
    elif color_choice == "Isolation Forest Anomaly Score":
        fig = px.scatter(
            df_plot,
            x=x_col,
            y=y_col,
            color="if_score",
            color_continuous_scale="Viridis",
            hover_name=df_plot.index,
            hover_data=hover_cols,
            labels={x_col: f"{proj_prefix.upper()} 1", y_col: f"{proj_prefix.upper()} 2", "if_score": "IF Anomaly Score"},
        )
    elif color_choice == "GC Content":
        fig = px.scatter(
            df_plot,
            x=x_col,
            y=y_col,
            color="gc_content",
            color_continuous_scale="Tealgrn",
            hover_name=df_plot.index,
            hover_data=hover_cols,
            labels={x_col: f"{proj_prefix.upper()} 1", y_col: f"{proj_prefix.upper()} 2", "gc_content": "GC %"},
        )
    elif color_choice == "Log10 Total Reads":
        import numpy as np
        df_plot["log_reads"] = np.log10(df_plot["total_reads"] + 1)
        fig = px.scatter(
            df_plot,
            x=x_col,
            y=y_col,
            color="log_reads",
            color_continuous_scale="Plasma",
            hover_name=df_plot.index,
            hover_data=hover_cols,
            labels={x_col: f"{proj_prefix.upper()} 1", y_col: f"{proj_prefix.upper()} 2", "log_reads": "Log10 Reads"},
        )
    elif color_choice == "Ward Cluster":
        df_plot["color_val"] = "Ward " + df_plot["cluster_ward"].astype(str)
        fig = px.scatter(
            df_plot,
            x=x_col,
            y=y_col,
            color="color_val",
            color_discrete_sequence=ui.CLUSTER_COLORS,
            hover_name=df_plot.index,
            hover_data=hover_cols,
            labels={x_col: f"{proj_prefix.upper()} 1", y_col: f"{proj_prefix.upper()} 2", "color_val": "Ward Cluster"},
        )
    else:  # DBSCAN
        df_plot["color_val"] = df_plot["cluster_dbscan"].apply(lambda c: "Noise (-1)" if c == -1 else f"DBSCAN {c}")
        fig = px.scatter(
            df_plot,
            x=x_col,
            y=y_col,
            color="color_val",
            hover_name=df_plot.index,
            hover_data=hover_cols,
            labels={x_col: f"{proj_prefix.upper()} 1", y_col: f"{proj_prefix.upper()} 2", "color_val": "DBSCAN"},
        )

    fig.update_traces(marker=dict(size=7, opacity=0.88, line=dict(width=0.6, color="#0B1224")))
    fig.update_layout(showlegend=True, legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1))
    ui.style_figure(fig, height=540)

    st.plotly_chart(fig, use_container_width=True)

    st.caption(f"Showing {len(filtered_df):,} of {len(master):,} ASVs matching filters. Hover points for full metadata.")

    # Sequence Deep Dive Investigator
    st.markdown("---")
    ui.card_header("Sequence-Level Deep Dive & Nearest Neighbours", "Investigate sequence geometry and closest evolutionary relatives in 20D PCA space")

    asv_options = list(filtered_df.index) if len(filtered_df) > 0 else list(master.index)
    default_index = asv_options.index("ASV_066") if "ASV_066" in asv_options else 0
    selected_asv = st.selectbox("Select ASV to investigate:", asv_options, index=default_index)

    if selected_asv:
        asv_row = master.loc[selected_asv]
        col_meta, col_nn = st.columns([1, 1], gap="large")

        with col_meta:
            with st.container(key="card-asv-meta"):
                ui.card_header(f"{selected_asv} Profile", f"{asv_row.get('scientific_name', 'Unassigned')}", badge=f"Cluster {asv_row['cluster_kmeans']}")
                ui.key_values([
                    ("Taxonomic Group", str(asv_row.get("major_group", "Unassigned")), ""),
                    ("Class / Order", f"{asv_row.get('tax_class', '-')} / {asv_row.get('tax_order', '-')}", ""),
                    ("Genus", str(asv_row.get("genus", "-")), ""),
                    ("Total Reads", f"{asv_row['total_reads']:,} reads across {asv_row['n_stations']} stations", "good"),
                    ("Sequence Length", f"{asv_row['length']} bp", "mono"),
                    ("GC Content", f"{asv_row['gc_content']:.1f}%", "mono"),
                    ("Isolation Forest Rank", f"#{asv_row['if_rank']} (Score {asv_row['if_score']:.3f})", "good" if asv_row["if_rank"] <= 40 else ""),
                    ("Review Status", str(asv_row.get("review_status", "-")), ""),
                ])

                with st.expander("View 18S rRNA DNA Sequence"):
                    st.code(asv_row["DNA_sequence"], language="text")

        with col_nn:
            with st.container(key="card-asv-nn"):
                ui.card_header("Nearest Neighbours in 20D PCA Space", "Top 5 geometrically closest sequences in unlabelled feature space")
                nn_table = store.nearest_neighbours(Z, master, selected_asv, n=5)
                st.dataframe(
                    nn_table.style.format({"distance": "{:.2f}"}),
                    use_container_width=True,
                )

                # Station Profile
                st.markdown("**Latitudinal Distribution Across 20 Stations:**")
                st_profile = store.asv_station_profile(matrix, stations, selected_asv)
                bar_fig = px.bar(
                    st_profile.reset_index(),
                    x="index",
                    y="reads",
                    hover_data=["lat", "reads"],
                    labels={"index": "Station", "reads": "Read Count", "lat": "Latitude"},
                )
                bar_fig.update_traces(marker_color=ui.SKY)
                ui.style_figure(bar_fig, height=200)
                st.plotly_chart(bar_fig, use_container_width=True)


render()
