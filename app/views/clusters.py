"""BioTaxonAI Clusters: Cluster profiling, lineage purity, read share across stations, and cluster membership explorer."""
import html
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import pandas as pd

from app import data, ui


def render():
    tables = data.get_tables()
    profiles = tables["profiles"]
    read_share = tables["read_share"]
    master = tables["master"]
    meta = tables["metadata"]
    fp = data.dataset_fingerprint(meta)

    ui.topbar("Clusters", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="UNSUPERVISED TAXONOMIC GROUPINGS",
        title="Taxonomic Cluster Profiles",
        lead=(
            "K-Means clustering at k=9 groups the 498 sequence variants into biologically distinct ecological lineages. "
            "Although clustered purely on k-mer frequencies without taxonomic labels, the resulting clusters show high group and class purity when verified against OBIS reference taxonomy."
        ),
    )

    # Cluster Summary KPIs
    mean_purity = profiles["group_purity"].mean()
    max_purity = profiles["group_purity"].max()

    ui.kpi_row([
        ("Total Clusters", f"{len(profiles)}", "Optimal granularity", ui.TEAL, "Chosen via stability-gated heuristic (subsampling stability >= 0.85)"),
        ("Mean Group Purity", f"{mean_purity:.1%}", "Dominant major group", ui.SKY, "Average proportion of dominant major group per cluster"),
        ("Max Group Purity", f"{max_purity:.1%}", "Near-perfect isolation", ui.GREEN, "Highest single cluster group purity achieved"),
        ("Total ASVs Clustered", f"{profiles['size'].sum():,}", "100% partitioned", ui.PURPLE, "All 498 quality-controlled ASVs are assigned to a cluster"),
    ])

    st.markdown("### Cluster Profiles Summary")

    # Format table for clear presentation
    display_profiles = profiles.copy()
    display_profiles.index.name = "Cluster"
    display_profiles["group_purity_pct"] = (display_profiles["group_purity"] * 100).round(1).astype(str) + "%"
    display_profiles["class_purity_pct"] = (display_profiles["class_purity"] * 100).round(1).astype(str) + "%"
    display_profiles["mean_gc_pct"] = display_profiles["mean_gc"].round(1).astype(str) + "%"
    display_profiles["reads_share_pct_fmt"] = display_profiles["reads_share_pct"].round(1).astype(str) + "%"

    cols_to_show = [
        "size",
        "reads_share_pct_fmt",
        "dominant_group",
        "group_purity_pct",
        "dominant_class",
        "class_purity_pct",
        "mean_gc_pct",
        "top_genera",
        "representative_asv",
    ]
    rename_cols = {
        "size": "ASV Count",
        "reads_share_pct_fmt": "Reads %",
        "dominant_group": "Dominant Group",
        "group_purity_pct": "Group Purity",
        "dominant_class": "Dominant Class",
        "class_purity_pct": "Class Purity",
        "mean_gc_pct": "Mean GC",
        "top_genera": "Top Genera",
        "representative_asv": "Medoid ASV",
    }
    st.dataframe(
        display_profiles[cols_to_show].rename(columns=rename_cols),
        use_container_width=True,
    )

    st.markdown("---")

    # Spatial distribution: Cluster Read Share across Stations
    col_heat, col_pie = st.columns([1.4, 0.8], gap="large")

    with col_heat:
        ui.card_header("Spatial Cluster Distribution Across Stations", "Proportion of total reads at each station belonging to each cluster (S01=South to S20=North)")
        # Heatmap of read_share
        heat_data = read_share.copy()
        heat_data.index = [f"Cluster {i}" for i in heat_data.index]
        fig_heat = px.imshow(
            heat_data,
            labels=dict(x="Station", y="Cluster", color="Read Share"),
            color_continuous_scale="Teal",
            aspect="auto",
        )
        ui.style_figure(fig_heat, height=360)
        st.plotly_chart(fig_heat, use_container_width=True)

    with col_pie:
        ui.card_header("Cluster Size Breakdown", "Number of ASVs assigned per cluster")
        fig_donut = px.pie(
            profiles.reset_index(),
            values="size",
            names="cluster",
            hole=0.45,
            color="cluster",
            color_discrete_sequence=ui.CLUSTER_COLORS,
        )
        fig_donut.update_traces(textposition="inside", textinfo="percent+label")
        ui.style_figure(fig_donut, height=360)
        st.plotly_chart(fig_donut, use_container_width=True)

    st.markdown("---")

    # Cluster Explorer
    ui.card_header("Cluster Membership Deep Dive", "Select a cluster to inspect its members, taxonomic ranks, and representative ASV")

    selected_c = st.selectbox(
        "Select Cluster to Inspect:",
        options=list(range(len(profiles))),
        format_func=lambda c: f"Cluster {c} ({profiles.loc[c, 'dominant_group']} - {profiles.loc[c, 'size']} ASVs, {profiles.loc[c, 'reads_share_pct']:.1f}% reads)",
    )

    c_meta = profiles.loc[selected_c]
    c_asvs = master[master["cluster_kmeans"] == selected_c]

    col_c1, col_c2 = st.columns([1, 1], gap="large")

    with col_c1:
        with st.container(key=f"card-c-info-{selected_c}"):
            ui.card_header(f"Cluster {selected_c} Statistics", f"Dominant Lineage: {c_meta['dominant_group']}")
            ui.key_values([
                ("Cluster Size", f"{c_meta['size']} ASVs", ""),
                ("Reads Share", f"{c_meta['reads_share_pct']:.1f}% of all reads", "good"),
                ("Dominant Major Group", f"{c_meta['dominant_group']} ({c_meta['group_purity']:.1%} purity)", "good"),
                ("Dominant Class", f"{c_meta['dominant_class']} ({c_meta['class_purity']:.1%} purity)", ""),
                ("Unassigned Sequences", f"{c_meta['unassigned']} ASVs", ""),
                ("Poorly Resolved Sequences", f"{c_meta['poorly_resolved_pct']:.1f}%", ""),
                ("Mean GC Content", f"{c_meta['mean_gc']:.1f}%", "mono"),
                ("Representative ASV", str(c_meta["representative_asv"]), "mono"),
            ])

    with col_c2:
        with st.container(key=f"card-c-rep-{selected_c}"):
            rep_id = c_meta["representative_asv"]
            ui.card_header(f"Representative Marker: {rep_id}", "Centroid-nearest sequence in feature space")
            if rep_id in master.index:
                rep_row = master.loc[rep_id]
                ui.key_values([
                    ("Scientific Name", str(rep_row.get("scientific_name", "Unassigned")), ""),
                    ("Genus / Family", f"{rep_row.get('genus', '-')} / {rep_row.get('family', '-')}", ""),
                    ("Reads across Stations", f"{rep_row['total_reads']:,} reads ({rep_row['n_stations']} stations)", "good"),
                    ("Length / GC", f"{rep_row['length']} bp / {rep_row['gc_content']:.1f}% GC", "mono"),
                ])
                st.caption("18S rRNA DNA Sequence:")
                st.code(rep_row["DNA_sequence"], language="text")

    st.markdown(f"**All {len(c_asvs)} ASVs in Cluster {selected_c}:**")
    st.dataframe(
        c_asvs[["scientific_name", "major_group", "tax_class", "genus", "total_reads", "n_stations", "length", "gc_content", "if_rank", "review_status"]].rename(
            columns={
                "scientific_name": "Scientific Name",
                "major_group": "Group",
                "tax_class": "Class",
                "genus": "Genus",
                "total_reads": "Total Reads",
                "n_stations": "Stations",
                "length": "Length (bp)",
                "gc_content": "GC %",
                "if_rank": "Anomaly Rank",
                "review_status": "Status",
            }
        ),
        use_container_width=True,
    )


render()
