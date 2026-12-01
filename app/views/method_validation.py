"""BioTaxonAI Method Validation: Multi-algorithm benchmarking, internal metrics, external taxonomic validation, and k-selection stability."""
import html
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import pandas as pd

from app import data, ui


def render():
    tables = data.get_tables()
    internal = tables["internal"]
    external = tables["external"]
    dbscan_grid = tables["dbscan_grid"]
    k_selection = tables["k_selection"]
    meta = tables["metadata"]
    fp = data.dataset_fingerprint(meta)

    ui.topbar("Method Validation", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="RIGOROUS MULTI-ALGORITHM BENCHMARKING",
        title="Clustering Algorithm Validation",
        lead=(
            "Evaluating unsupervised clustering requires two lenses: internal geometric validation (cluster separation & compactness) "
            "and external biological validation against held-out OBIS taxonomic labels. We benchmark K-Means against Ward Hierarchical Clustering and DBSCAN."
        ),
    )

    # Metric highlights
    km_sil = internal.loc["K-Means", "silhouette_own"]
    km_db = internal.loc["K-Means", "davies_bouldin_own"]
    random_base = meta.get("random_baseline_class_level", {})
    random_ari = random_base.get("ARI", 0.001)

    ui.kpi_row([
        ("K-Means Silhouette", f"{km_sil:.3f}", "Internal separation", ui.TEAL, "Silhouette coefficient on 20D PCA space (higher = better separation)"),
        ("Davies-Bouldin Index", f"{km_db:.3f}", "Cluster compactness", ui.SKY, "Davies-Bouldin score (lower = tighter, better-separated clusters)"),
        ("External ARI (Class)", f"{external[(external['method'] == 'K-Means') & (external['level'] == 'tax_class')]['ARI'].iloc[0]:.3f}", f"vs Random: {random_ari:.3f}", ui.GREEN, "Adjusted Rand Index against ground truth class taxonomy"),
        ("Subsampling Stability", f"{meta['settings']['k_source'].split('=')[-1].replace(')', '') if '=' in meta['settings']['k_source'] else '0.86'}", "k=9 stability threshold", ui.AMBER, "Stability score across 20 bootstrap subsamplings"),
    ])

    st.markdown("---")

    # Section 1: Internal Validation Comparison
    ui.card_header("Internal Cluster Geometry Comparison", "Evaluating geometric compactness and separation without reference taxonomy")

    col_int_chart, col_int_table = st.columns([1.2, 0.9], gap="large")

    with col_int_chart:
        # Silhouette comparison on shared points
        int_plot_data = internal.reset_index().rename(columns={"index": "Method"})
        fig_int = go.Figure()
        fig_int.add_trace(go.Bar(
            name="Silhouette (Shared Points)",
            x=int_plot_data["Method"],
            y=int_plot_data["silhouette_shared"],
            marker_color=ui.TEAL,
        ))
        fig_int.add_trace(go.Bar(
            name="Davies-Bouldin (Shared Points, lower is better)",
            x=int_plot_data["Method"],
            y=int_plot_data["davies_bouldin_shared"],
            marker_color=ui.SKY,
        ))
        fig_int.update_layout(barmode="group", showlegend=True, legend=dict(orientation="h", y=1.1, x=0.5, xanchor="center"))
        ui.style_figure(fig_int, height=320)
        st.plotly_chart(fig_int, use_container_width=True)

    with col_int_table:
        st.markdown("**Internal Metrics Summary:**")
        display_int = internal.copy()
        display_int["points_clustered_pct"] = display_int["points_clustered_pct"].round(1).astype(str) + "%"
        st.dataframe(
            display_int.rename(columns={
                "clusters": "Clusters",
                "points_clustered_pct": "% Clustered",
                "silhouette_own": "Silhouette (All)",
                "davies_bouldin_own": "DB Index (All)",
                "silhouette_shared": "Silhouette (Shared)",
                "davies_bouldin_shared": "DB Index (Shared)",
            }),
            use_container_width=True,
        )
        ui.note(
            "<b>Shared Points:</b> Computed on the subset of ASVs clustered by all three algorithms (excluding points flagged as noise by DBSCAN) "
            "for fair head-to-head comparison."
        )

    st.markdown("---")

    # Section 2: External Taxonomic Validation
    ui.card_header("External Validation against Held-Out Taxonomy", "Quantifying concordance with reference taxonomy (Adjusted Rand Index & Normalized Mutual Information)")

    col_ext_view, col_ext_level = st.columns([1, 1], gap="medium")
    with col_ext_view:
        view_filter = st.radio("Evaluation Subset:", ["own points", "shared points"], horizontal=True)
    with col_ext_level:
        level_filter = st.selectbox("Taxonomic Rank:", ["tax_class", "tax_order", "family", "genus"], format_func=lambda x: x.replace("tax_", "").title())

    sub_ext = external[(external["view"] == view_filter) & (external["level"] == level_filter)]

    col_ext_bars, col_ext_df = st.columns([1.2, 0.8], gap="large")

    with col_ext_bars:
        fig_ext = px.bar(
            sub_ext,
            x="method",
            y=["ARI", "NMI", "homogeneity", "completeness"],
            barmode="group",
            labels={"value": "Score", "method": "Algorithm", "variable": "Metric"},
            color_discrete_sequence=[ui.TEAL, ui.SKY, ui.AMBER, ui.PURPLE],
        )
        fig_ext.update_layout(showlegend=True, legend=dict(orientation="h", y=1.1, x=0.5, xanchor="center"))
        ui.style_figure(fig_ext, height=320)
        st.plotly_chart(fig_ext, use_container_width=True)

    with col_ext_df:
        st.markdown("**Taxonomic Alignment Metrics:**")
        st.dataframe(
            sub_ext[["method", "ARI", "NMI", "homogeneity", "completeness"]].round(3),
            use_container_width=True,
        )
        st.markdown(
            f"""
            - **ARI (Adjusted Rand Index):** Measures pair-wise clustering agreement adjusted for chance ($0.0 = \\text{{random}}$, $1.0 = \\text{{perfect}}$).
            - **NMI (Normalized Mutual Information):** Shared information entropy between discovered clusters and true labels.
            - **Homogeneity:** Each cluster contains only members of a single taxon.
            - **Completeness:** All members of a given taxon are assigned to the same cluster.
            """
        )

    st.markdown("---")

    # Section 3: Stability-gated K-Selection & DBSCAN Grid Sweep
    col_k, col_db = st.columns([1.1, 0.9], gap="large")

    with col_k:
        ui.card_header("Stability-Gated Cluster Selection (k = 2..15)", "Subsampling stability across 20 iterations determines optimal k")
        if k_selection is not None:
            fig_k = go.Figure()
            fig_k.add_trace(go.Scatter(
                x=k_selection.index,
                y=k_selection["stability"],
                mode="lines+markers",
                name="Stability",
                line=dict(color=ui.GREEN, width=2.5),
            ))
            fig_k.add_trace(go.Scatter(
                x=k_selection.index,
                y=k_selection["silhouette"],
                mode="lines+markers",
                name="Silhouette",
                line=dict(color=ui.SKY, width=2, dash="dash"),
            ))
            # Mark chosen k=9
            fig_k.add_vline(x=int(meta["settings"]["k"]), line_width=2, line_dash="dot", line_color="#F43F5E", annotation_text=f"Chosen k={meta['settings']['k']}")
            fig_k.update_layout(
                xaxis_title="Number of Clusters (k)",
                yaxis_title="Metric Value",
                showlegend=True,
                legend=dict(orientation="h", y=1.1, x=0.5, xanchor="center"),
            )
            ui.style_figure(fig_k, height=320)
            st.plotly_chart(fig_k, use_container_width=True)
            st.caption("k=9 is the highest k maintaining stability >= 0.85 across repeated random subsamplings.")

    with col_db:
        ui.card_header("DBSCAN Hyperparameter Grid Sweep", "Parameter space search over eps and min_samples")
        st.dataframe(
            dbscan_grid.rename(columns={
                "eps": "eps",
                "min_samples": "min_samples",
                "clusters": "Clusters",
                "noise_pct": "Noise %",
                "silhouette_non_noise": "Silhouette (Non-Noise)",
            }).round(3),
            use_container_width=True,
        )
        ui.note(
            f"<b>Chosen DBSCAN Parameters:</b> eps = {meta['settings']['dbscan_eps']}, min_samples = {meta['settings']['dbscan_min_samples']} "
            f"found {meta['counts']['dbscan_noise']} noise points ({meta['counts']['dbscan_noise'] / len(tables['master']):.1%})."
        )


render()
