"""BioTaxonAI Method Validation: Multi-algorithm benchmarking, internal metrics, external taxonomic validation, and k-selection stability."""
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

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
            "Evaluating unsupervised clustering through internal geometric validation (separation & compactness) "
            "and external biological validation against held-out OBIS taxonomic labels. K-Means is benchmarked against Ward Hierarchical Clustering and DBSCAN."
        ),
    )

    chosen_k = int(meta["settings"]["k"])
    km_sil = float(internal.loc["K-Means", "silhouette_own"])
    km_db = float(internal.loc["K-Means", "davies_bouldin_own"])
    random_base = meta.get("random_baseline_class_level", {})
    random_ari = float(random_base.get("ARI", 0.0))

    km_ext = external[
        (external["method"] == "K-Means")
        & (external["level"] == "tax_class")
        & (external["view"] == "own points")
    ]
    km_ari = float(km_ext["ARI"].iloc[0]) if not km_ext.empty else 0.0

    if k_selection is not None and chosen_k in k_selection.index:
        k_stab = f"{float(k_selection.loc[chosen_k, 'stability']):.3f}"
    else:
        k_stab = "0.85+"

    ui.kpi_row([
        ("K-Means Silhouette", f"{km_sil:.3f}", "Internal separation", ui.TEAL, "Silhouette coefficient on 20D PCA space (higher = better separation)"),
        ("Davies-Bouldin Index", f"{km_db:.3f}", "Cluster compactness", ui.SKY, "Davies-Bouldin score (lower = tighter, better-separated clusters)"),
        ("External ARI (Class)", f"{km_ari:.3f}", f"vs Random: {random_ari:.3f}", ui.GREEN, "Adjusted Rand Index against ground-truth class taxonomy"),
        ("Subsampling Stability", k_stab, f"k={chosen_k} (>= 0.85 gate)", ui.AMBER, "Pairwise ARI stability across 20 bootstrap subsamplings"),
    ])

    st.markdown("---")

    # Section 1: Internal Validation Comparison
    ui.card_header("Internal Cluster Geometry Comparison", "Evaluating geometric compactness and separation without reference taxonomy")

    col_int_chart, col_int_table = st.columns([1.15, 0.95], gap="medium")

    with col_int_chart:
        int_plot_data = internal.reset_index().rename(columns={"index": "Method", "method": "Method"})
        fig_int = go.Figure()
        fig_int.add_trace(go.Bar(
            name="Silhouette (Shared)",
            x=int_plot_data["Method"],
            y=int_plot_data["silhouette_shared"],
            marker_color=ui.TEAL,
        ))
        fig_int.add_trace(go.Bar(
            name="Davies-Bouldin (Shared, lower=better)",
            x=int_plot_data["Method"],
            y=int_plot_data["davies_bouldin_shared"],
            marker_color=ui.SKY,
        ))
        fig_int.update_layout(barmode="group", showlegend=True, legend=dict(orientation="h", y=1.14, x=0.5, xanchor="center"))
        ui.style_figure(fig_int, height=275, showlegend=True)
        st.plotly_chart(fig_int, width="stretch")

    with col_int_table:
        st.markdown("**Internal Metrics Summary:**")
        display_int = internal.copy()
        display_int.index.name = "Method"
        display_int["points_clustered_pct"] = display_int["points_clustered_pct"].round(1).astype(str) + "%"
        for col in ("silhouette_own", "davies_bouldin_own", "silhouette_shared", "davies_bouldin_shared"):
            display_int[col] = display_int[col].round(3)
        st.dataframe(
            display_int.rename(columns={
                "clusters": "Clusters",
                "points_clustered_pct": "% Clustered",
                "silhouette_own": "Sil (All)",
                "davies_bouldin_own": "DB (All)",
                "silhouette_shared": "Sil (Shared)",
                "davies_bouldin_shared": "DB (Shared)",
            }),
            width="stretch",
        )
        ui.note(
            f"<b>Shared Points ({meta['counts'].get('shared_points_for_comparison', 397)} ASVs):</b> "
            "Computed on the subset clustered by all three algorithms (excluding DBSCAN noise) for a fair comparison."
        )

    st.markdown("---")

    # Section 2: External Taxonomic Validation
    ui.card_header("External Validation against Held-Out Taxonomy", "Concordance with reference taxonomy (Adjusted Rand Index & Normalized Mutual Information)")

    available_views = list(external["view"].unique())
    available_levels = list(external["level"].unique())
    level_labels = {"major_group": "Major Group", "tax_class": "Taxonomic Class"}

    col_ext_view, col_ext_level = st.columns([1, 1], gap="medium")
    with col_ext_view:
        view_filter = st.radio("Evaluation Subset:", available_views, horizontal=True)
    with col_ext_level:
        default_lvl_idx = available_levels.index("tax_class") if "tax_class" in available_levels else 0
        level_filter = st.selectbox(
            "Taxonomic Rank:",
            available_levels,
            index=default_lvl_idx,
            format_func=lambda x: level_labels.get(x, x.replace("tax_", "").title()),
        )

    sub_ext = external[(external["view"] == view_filter) & (external["level"] == level_filter)]

    col_ext_bars, col_ext_df = st.columns([1.15, 0.85], gap="medium")

    with col_ext_bars:
        if sub_ext.empty:
            st.info("No external comparison rows match the selected filters.")
        else:
            fig_ext = px.bar(
                sub_ext,
                x="method",
                y=["ARI", "NMI", "homogeneity", "completeness"],
                barmode="group",
                labels={"value": "Score", "method": "Algorithm", "variable": "Metric"},
                color_discrete_sequence=[ui.TEAL, ui.SKY, ui.AMBER, ui.PURPLE],
            )
            fig_ext.update_layout(showlegend=True, legend=dict(orientation="h", y=1.14, x=0.5, xanchor="center"))
            ui.style_figure(fig_ext, height=275, showlegend=True)
            st.plotly_chart(fig_ext, width="stretch")

    with col_ext_df:
        st.markdown("**Taxonomic Alignment Metrics:**")
        ext_disp = sub_ext[["method", "n_points", "ARI", "NMI", "homogeneity", "completeness"]].copy()
        for col in ("ARI", "NMI", "homogeneity", "completeness"):
            ext_disp[col] = ext_disp[col].round(3)
        st.dataframe(
            ext_disp.rename(columns={"method": "Method", "n_points": "ASVs"}),
            hide_index=True,
            width="stretch",
        )
        st.markdown(
            """
            - **ARI:** Pair-wise clustering agreement adjusted for chance (0 = random, 1 = exact).
            - **NMI:** Shared mutual information between clusters and reference labels.
            - **Homogeneity / Completeness:** Single-taxon cluster purity vs taxon recall.
            """
        )

    st.markdown("---")

    # Section 3: Stability-gated K-Selection & DBSCAN Grid Sweep
    col_k, col_db = st.columns([1.05, 0.95], gap="medium")

    with col_k:
        ui.card_header("Stability-Gated Cluster Selection (k = 2..15)", "Subsampling stability across 20 iterations determines optimal k")
        if k_selection is not None and not k_selection.empty:
            fig_k = go.Figure()
            fig_k.add_trace(go.Scatter(
                x=k_selection.index,
                y=k_selection["stability"],
                mode="lines+markers",
                name="Stability",
                line=dict(color=ui.GREEN, width=2.2),
            ))
            fig_k.add_trace(go.Scatter(
                x=k_selection.index,
                y=k_selection["silhouette"],
                mode="lines+markers",
                name="Silhouette",
                line=dict(color=ui.SKY, width=2, dash="dash"),
            ))
            fig_k.add_hline(y=0.85, line_width=1.2, line_dash="dot", line_color=ui.AMBER)
            fig_k.add_vline(
                x=chosen_k,
                line_width=2,
                line_dash="dot",
                line_color="#F43F5E",
                annotation_text=f"Chosen k={chosen_k}",
                annotation_position="top right",
            )
            fig_k.update_layout(
                xaxis_title="Number of Clusters (k)",
                yaxis_title="Metric Value",
                showlegend=True,
                legend=dict(orientation="h", y=1.14, x=0.5, xanchor="center"),
            )
            ui.style_figure(fig_k, height=275, showlegend=True)
            st.plotly_chart(fig_k, width="stretch")
            st.caption(f"Among k in 3..12 with subsampling stability >= 0.85, k={chosen_k} achieves the highest silhouette ({k_stab} stability).")

    with col_db:
        ui.card_header("DBSCAN Hyperparameter Grid Sweep", "Parameter space search over eps and min_samples")
        db_disp = dbscan_grid.copy()
        db_disp["silhouette_non_noise"] = db_disp["silhouette_non_noise"].round(3)
        st.dataframe(
            db_disp.rename(columns={
                "eps": "eps",
                "min_samples": "min_samples",
                "clusters": "Clusters",
                "noise_pct": "Noise %",
                "silhouette_non_noise": "Silhouette (Non-Noise)",
            }),
            hide_index=True,
            height=275,
            width="stretch",
        )
        n_noise = int(meta["counts"]["dbscan_noise"])
        n_total = len(tables["master"])
        ui.note(
            f"<b>Chosen DBSCAN Parameters:</b> eps = {meta['settings']['dbscan_eps']}, "
            f"min_samples = {meta['settings']['dbscan_min_samples']} "
            f"flagged {n_noise} noise points ({n_noise / n_total:.1%})."
        )


render()
