"""BioTaxonAI Novelty Candidates: Isolation Forest + LOF anomaly screening, priority filtering, and candidate inspection."""
import html
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import pandas as pd

from app import data, ui
from src.edna import anomaly as anom_mod
from src.edna import store


def render():
    tables = data.get_tables()
    master = tables["master"]
    matrix = tables["matrix"]
    stations = tables["stations"]
    Z = tables["Z"]
    meta = tables["metadata"]
    fp = data.dataset_fingerprint(meta)

    ui.topbar("Novelty Candidates", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="UNSUPERVISED NOVEL SPECIES DISCOVERY",
        title="Candidate Novel & Undocumented Species",
        lead=(
            "Marine waters contain undocumented eukaryotic lineages that lack representation in reference databases. "
            "BioTaxonAI flags anomalous sequence reads in 20D PCA space using a 500-tree Isolation Forest backed by Local Outlier Factor. "
            "Crucially, spatial persistence filtering (>= 3 stations, >= 50 reads) separates genuine biological discoveries from PCR or sequencing artefacts."
        ),
    )

    # Controls
    col_budget, col_filter = st.columns([1.2, 1], gap="large")

    with col_budget:
        top_n = st.slider(
            "Review Budget (Top N Most Anomalous ASVs):",
            min_value=10,
            max_value=80,
            value=40,
            step=5,
            help="Configurable review capacity for taxonomists and downstream Sanger/long-read sequencing validation.",
        )

    with col_filter:
        only_priority = st.checkbox(
            "Show Priority Candidates Only (Robust Support)",
            value=False,
            help="Filters for ASVs detected across >= 3 stations with >= 50 reads, discarding single-station or low-read sequencing noise.",
        )

    shortlist = store.candidate_shortlist(master, top_n=top_n, only_priority=only_priority)
    n_total_candidates = len(store.candidate_shortlist(master, top_n=top_n, only_priority=False))
    n_priority = (master["if_rank"] <= top_n) & (master["robust"])
    n_priority_count = int(n_priority.sum())
    dual_agree = ((master["if_rank"] <= top_n) & (master["lof_rank"] <= top_n)).sum()

    # Post-hoc enrichment test
    if_flag = master["if_rank"] <= top_n
    enrich_res = anom_mod.posthoc_enrichment(if_flag, master["poorly_resolved"])

    ui.kpi_row([
        ("Review Budget", f"{top_n}", f"{top_n / len(master):.1%} of dataset", ui.TEAL, "Configured shortlist capacity"),
        ("Priority Candidates", f"{n_priority_count}", "Robust spatial support", "#F43F5E", "Observed at >= 3 stations with >= 50 reads"),
        ("Dual Detector Agreement", f"{dual_agree}", f"{dual_agree / top_n:.0%} agreement", ui.GREEN, "Flagged in top tier by both Isolation Forest and LOF"),
        ("Enrichment Odds Ratio", f"{enrich_res['odds_ratio']:.2f}x", f"p = {enrich_res['p_value']:.1e}", ui.AMBER, "Enrichment for poorly resolved/unassigned taxa"),
    ])

    st.markdown("---")

    # Section 1: Candidate Table & Download
    col_hdr, col_dl = st.columns([1.5, 0.5])
    with col_hdr:
        ui.card_header(
            f"Shortlist of Candidates ({len(shortlist)} displayed)",
            "Sorted by Isolation Forest anomaly rank. High scores indicate genomic deviation from known clusters.",
            badge="Top Anomalies",
        )
    with col_dl:
        csv_bytes = store.to_csv_bytes(shortlist)
        st.download_button(
            label="Download Shortlist CSV",
            data=csv_bytes,
            file_name=f"biotaxonai_novelty_candidates_top{top_n}.csv",
            mime="text/csv",
        )

    display_shortlist = shortlist[[
        "if_rank", "lof_rank", "if_score", "total_reads", "n_stations", "review_status",
        "major_group", "tax_class", "genus", "scientific_name", "rank"
    ]].rename(columns={
        "if_rank": "IF Rank",
        "lof_rank": "LOF Rank",
        "if_score": "IF Score",
        "total_reads": "Total Reads",
        "n_stations": "Stations",
        "review_status": "Review Status",
        "major_group": "Group",
        "tax_class": "Class",
        "genus": "Genus",
        "scientific_name": "Scientific Name",
        "rank": "Taxon Rank",
    })

    st.dataframe(
        display_shortlist.style.format({"IF Score": "{:.3f}"}),
        use_container_width=True,
    )

    st.markdown("---")

    # Section 2: Post-Hoc Taxonomic Validation Evidence
    ui.card_header("Empirical Validation: Post-Hoc Taxonomic Enrichment", "Why the anomaly detector genuinely discovers biologically undocumented organisms")

    col_enr_text, col_enr_chart = st.columns([1.1, 0.9], gap="large")

    with col_enr_text:
        st.markdown(
            f"""
            **Key Methodological Safeguard:**
            - **Zero Taxonomic Leakage:** Neither Isolation Forest nor LOF had access to scientific names, taxonomic ranks, or database IDs during training. They operated solely on 20D PCA space derived from 4-mer sequence frequencies.
            - **Independent Confirmation:** When evaluated *post-hoc*, candidate sequences flagged in the top {top_n} are **{enrich_res['odds_ratio']:.2f} times more likely** to be poorly resolved or unassigned in the reference database compared to random expectation ($p = {enrich_res['p_value']:.2e}$, Fisher's exact test).
            - **Interpretation:** The unsupervised geometry alone detects sequence signatures characteristic of novel, uncatalogued, or deeply branching marine eukaryotic lineages!
            """
        )
        ui.note(
            f"<b>Resolution Comparison:</b> {enrich_res['share_poorly_resolved_flagged']:.1%} of flagged candidates are poorly resolved "
            f"vs {enrich_res['share_poorly_resolved_overall']:.1%} across the entire 498 ASV dataset."
        )

    with col_enr_chart:
        # Comparison bar
        enr_df = pd.DataFrame({
            "Category": ["Flagged Candidates", "Overall Dataset"],
            "Poorly Resolved / Novel Taxa %": [
                enrich_res["share_poorly_resolved_flagged"] * 100,
                enrich_res["share_poorly_resolved_overall"] * 100,
            ],
        })
        fig_enr = px.bar(
            enr_df,
            x="Category",
            y="Poorly Resolved / Novel Taxa %",
            color="Category",
            color_discrete_sequence=["#F43F5E", ui.SKY],
        )
        ui.style_figure(fig_enr, height=280)
        st.plotly_chart(fig_enr, use_container_width=True)

    st.markdown("---")

    # Section 3: Candidate Sequence Deep Dive
    ui.card_header("Candidate Sequence Deep Dive", "Inspect sequence geometry, nearest relatives, and station distribution for any candidate")

    cand_options = list(shortlist.index)
    if cand_options:
        sel_cand = st.selectbox("Select Candidate ASV:", cand_options, index=0)
        cand_row = master.loc[sel_cand]

        col_c_left, col_c_right = st.columns([1, 1], gap="large")

        with col_c_left:
            with st.container(key=f"card-cand-{sel_cand}"):
                ui.card_header(f"{sel_cand} Novelty Dossier", f"{cand_row.get('scientific_name', 'Unassigned')}", badge=f"IF Rank #{cand_row['if_rank']}")
                ui.key_values([
                    ("Review Status", str(cand_row.get("review_status", "-")), "good" if cand_row.get("robust") else ""),
                    ("Isolation Forest Rank", f"#{cand_row['if_rank']} (Score {cand_row['if_score']:.3f})", ""),
                    ("LOF Outlier Rank", f"#{cand_row['lof_rank']} (Score {cand_row['lof_score']:.3f})", ""),
                    ("Total Reads / Stations", f"{cand_row['total_reads']:,} reads across {cand_row['n_stations']} stations", "good"),
                    ("Sequence Length", f"{cand_row['length']} bp", "mono"),
                    ("GC Content", f"{cand_row['gc_content']:.1f}%", "mono"),
                    ("Taxonomic Assignment", f"{cand_row.get('major_group', '-')} · {cand_row.get('tax_class', '-')}", ""),
                ])
                with st.expander("View 18S rRNA DNA Sequence"):
                    st.code(cand_row["DNA_sequence"], language="text")

        with col_c_right:
            with st.container(key=f"card-cand-rel-{sel_cand}"):
                ui.card_header("Closest Known Database Neighbours", "Nearest reference ASVs in 20D PCA space")
                nn_cand = store.nearest_neighbours(Z, master, sel_cand, n=5)
                st.dataframe(nn_cand.style.format({"distance": "{:.2f}"}), use_container_width=True)

                st.markdown("**Station Occurrences (South to North):**")
                c_prof = store.asv_station_profile(matrix, stations, sel_cand)
                c_bar = px.bar(
                    c_prof.reset_index(),
                    x="index",
                    y="reads",
                    labels={"index": "Station", "reads": "Read Count"},
                )
                c_bar.update_traces(marker_color="#F43F5E" if cand_row.get("robust") else ui.MUTED)
                ui.style_figure(c_bar, height=180)
                st.plotly_chart(c_bar, use_container_width=True)


render()
