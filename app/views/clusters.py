"""BioTaxonAI Clusters: Cluster profiling, lineage purity, read share across stations, and cluster membership explorer."""
import plotly.express as px
import streamlit as st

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
            f"K-Means clustering at k={len(profiles)} groups {len(master):,} sequence variants into biologically distinct ecological lineages. "
            "Clustered purely on k-mer frequencies without taxonomic labels, the clusters show high group and class purity against OBIS reference taxonomy."
        ),
    )

    mean_purity = float(profiles["group_purity"].mean())
    max_purity = float(profiles["group_purity"].max())

    ui.kpi_row([
        ("Total Clusters", f"{len(profiles)}", "Optimal granularity", ui.TEAL, "Chosen via stability-gated heuristic (subsampling stability >= 0.85)"),
        ("Mean Group Purity", f"{mean_purity:.1%}", "Dominant major group", ui.SKY, "Average proportion of dominant major group per cluster"),
        ("Max Group Purity", f"{max_purity:.1%}", "Near-perfect isolation", ui.GREEN, "Highest single cluster group purity achieved"),
        ("Total ASVs Clustered", f"{int(profiles['size'].sum()):,}", "100% partitioned", ui.PURPLE, "All quality-controlled ASVs are assigned to a cluster"),
    ])

    st.markdown("### Cluster Profiles Summary")

    display_profiles = profiles.copy()
    display_profiles.index.name = "Cluster"
    display_profiles["group_purity_pct"] = (display_profiles["group_purity"] * 100).round(1).astype(str) + "%"
    display_profiles["class_purity_pct"] = (display_profiles["class_purity"] * 100).round(1).astype(str) + "%"
    display_profiles["mean_gc_pct"] = (display_profiles["mean_gc"] * 100).round(1).astype(str) + "%"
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
        width="stretch",
    )

    st.markdown("---")

    col_heat, col_pie = st.columns([1.35, 0.85], gap="medium")

    with col_heat:
        ui.card_header("Spatial Cluster Distribution Across Stations", "Proportion of reads at each station belonging to each cluster (S01=South to S20=North)")
        heat_data = read_share.copy()
        heat_data.index = [f"Cluster {i}" for i in heat_data.index]
        fig_heat = px.imshow(
            heat_data,
            labels=dict(x="Station", y="Cluster", color="Read Share"),
            color_continuous_scale="Teal",
            aspect="auto",
        )
        ui.style_figure(fig_heat, height=295)
        st.plotly_chart(fig_heat, width="stretch")

    with col_pie:
        ui.card_header("Cluster Size Breakdown", "Number of ASVs assigned per cluster")
        pie_df = profiles.reset_index().copy()
        pie_df["cluster_label"] = "Cluster " + pie_df["cluster"].astype(str)
        color_map = {f"Cluster {i}": ui.cluster_color(i) for i in profiles.index}
        fig_donut = px.pie(
            pie_df,
            values="size",
            names="cluster_label",
            hole=0.46,
            color="cluster_label",
            color_discrete_map=color_map,
        )
        fig_donut.update_traces(textposition="inside", textinfo="percent+label")
        ui.style_figure(fig_donut, height=295)
        st.plotly_chart(fig_donut, width="stretch")

    st.markdown("---")

    ui.card_header("Cluster Membership Deep Dive", "Select a cluster to inspect its members, taxonomic ranks, and representative ASV")

    selected_c = st.selectbox(
        "Select Cluster to Inspect:",
        options=list(profiles.index),
        format_func=lambda c: f"Cluster {c} ({profiles.loc[c, 'dominant_group']} - {int(profiles.loc[c, 'size'])} ASVs, {profiles.loc[c, 'reads_share_pct']:.1f}% reads)",
    )

    c_meta = profiles.loc[selected_c]
    c_asvs = master[master["cluster_kmeans"] == selected_c]

    col_c1, col_c2 = st.columns([1, 1], gap="medium")

    with col_c1:
        with st.container(key=f"card-c-info-{selected_c}"):
            ui.card_header(f"Cluster {selected_c} Statistics", f"Dominant Lineage: {c_meta['dominant_group']}")
            ui.key_values([
                ("Cluster Size", f"{int(c_meta['size'])} ASVs", ""),
                ("Reads Share", f"{float(c_meta['reads_share_pct']):.1f}% of all reads", "good"),
                ("Dominant Major Group", f"{c_meta['dominant_group']} ({float(c_meta['group_purity']):.1%} purity)", "good"),
                ("Dominant Class", f"{c_meta['dominant_class']} ({float(c_meta['class_purity']):.1%} purity)", ""),
                ("Unassigned Sequences", f"{int(c_meta['unassigned'])} ASVs", ""),
                ("Poorly Resolved Sequences", f"{float(c_meta['poorly_resolved_pct']):.1f}%", ""),
                ("Mean GC Content", f"{float(c_meta['mean_gc']):.1%}", "mono"),
                ("Representative ASV", str(c_meta["representative_asv"]), "mono"),
            ])

    with col_c2:
        with st.container(key=f"card-c-rep-{selected_c}"):
            rep_id = c_meta["representative_asv"]
            ui.card_header(f"Representative Marker: {rep_id}", "Centroid-nearest sequence in feature space")
            if rep_id in master.index:
                rep_row = master.loc[rep_id]
                ui.key_values([
                    ("Scientific Name", ui.fmt_val(rep_row.get("scientific_name"), "Unassigned"), ""),
                    ("Genus / Family", f"{ui.fmt_val(rep_row.get('genus'))} / {ui.fmt_val(rep_row.get('family'))}", ""),
                    ("Reads across Stations", f"{int(rep_row['total_reads']):,} reads ({int(rep_row['n_stations'])} stations)", "good"),
                    ("Length / GC", f"{int(rep_row['length'])} bp / {float(rep_row['gc_content']):.1%} GC", "mono"),
                ])
                st.caption("18S rRNA DNA Sequence:")
                st.code(rep_row["DNA_sequence"], language="text")

    st.markdown(f"**All {len(c_asvs)} ASVs in Cluster {selected_c}:**")
    c_disp = c_asvs[["scientific_name", "major_group", "tax_class", "genus", "total_reads", "n_stations", "length", "gc_content", "if_rank", "review_status"]].copy()
    c_disp["gc_content"] = (c_disp["gc_content"] * 100).round(1)
    st.dataframe(
        c_disp.rename(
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
        width="stretch",
    )


render()
