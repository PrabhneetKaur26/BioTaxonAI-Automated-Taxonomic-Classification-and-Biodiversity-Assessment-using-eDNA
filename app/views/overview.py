"""BioTaxonAI Overview: Executive summary, KPIs, taxonomic composition, and platform highlights."""
import streamlit as st
import pandas as pd

from app import data, nav, ui


def render():
    tables = data.get_tables()
    master = tables["master"]
    meta = tables["metadata"]
    bio = tables["biodiversity"]
    stations = tables["stations"]
    fp = data.dataset_fingerprint(meta)

    ui.topbar("Overview", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="UNSUPERVISED EDNA TAXONOMY & BIODIVERSITY PLATFORM",
        title="Identifying Taxonomy & Assessing Biodiversity from eDNA",
        lead=(
            "Environmental DNA (eDNA) from marine waters captures mixed genetic material from hundreds of organisms. "
            "BioTaxonAI automatically clusters unlabelled sequence reads into robust taxonomic groups, calculates depth-standardized "
            "biodiversity indices, and flags candidate novel or undocumented species without relying on prior reference annotations."
        ),
    )

    # 6 KPIs
    total_asvs = len(master)
    n_stations = len(stations)
    total_reads = int(master["total_reads"].sum())
    k_clusters = int(meta["settings"]["k"])
    mean_rarefied = float(bio["rarefied_richness"].mean())
    priority_novel = int((master["review_status"] == "Priority candidate").sum())

    ui.kpi_row([
        ("Total ASVs", f"{total_asvs:,}", "Clean amplicon variants", ui.TEAL, "Sequence variants passing quality control, length filters, and chimera cleaning"),
        ("Sampling Stations", f"{n_stations}", "Latitudinal transect", ui.SKY, "20 marine sampling stations spanning coastal and open waters"),
        ("Sequencing Reads", f"{total_reads:,}", "Total read count", ui.PURPLE, "Total 18S rRNA amplicon sequence reads across all stations"),
        ("Discovered Clusters", f"{k_clusters}", "Stability-gated K-Means", ui.GREEN, f"Unsupervised taxonomic clusters (k={k_clusters})"),
        ("Rarefied Richness", f"{mean_rarefied:.1f}", "Mean / station", ui.AMBER, f"Depth-standardized richness rarefied to {meta['settings']['rarefaction_depth']:,} reads"),
        ("Priority Novel Taxa", f"{priority_novel}", "Robust candidates", "#F43F5E", "Top anomaly candidates confirmed at >=3 stations with >=50 reads"),
    ])

    col1, col2 = st.columns([1.1, 0.9], gap="medium")

    with col1:
        with st.container(key="card-comp"):
            ui.card_header("Dataset Taxonomic Composition", f"{total_asvs:,} ASVs summarized by OBIS reference taxonomy (used for validation only)", badge="Ground Truth Validation")
            group_counts = master["major_group"].value_counts().to_dict()
            ui.group_stack(group_counts)
            ui.note(
                "<b>Reference Taxonomy Isolation:</b> Ground-truth reference taxonomy is held out entirely from feature extraction, "
                "PCA, and clustering. It is utilized exclusively <i>post-hoc</i> to validate cluster biological coherence and measure taxon purity."
            )

        with st.container(key="card-problem"):
            ui.card_header("The eDNA Challenge & Unsupervised Solution", "Why BioTaxonAI takes an alignment-free, unsupervised approach")
            st.markdown(
                """
                **The Problem:**
                - Marine eDNA samples contain complex mixtures of eukaryotic plankton, larvae, and microbial organisms.
                - Traditional reference databases (NCBI GenBank, SILVA, PR2) suffer from severe taxonomic gaps; upwards of 40–70% of marine microbial eukaryotes lack matching references.
                - Standard alignment workflows discard or misclassify unlabelled reads, missing ecological shifts and novel species.

                **BioTaxonAI's Solution:**
                1. **Alignment-Free K-mer Encoding:** Deconstructs each sequence into 4-mer frequencies ($4^4 = 256$ features), invariant to length and sequencing orientation.
                2. **Dimensionality Reduction:** 20 PCA components capture ~70% of genetic variance across sequences.
                3. **Stability-Gated Clustering:** Automated subsampling stability evaluation identifies optimal cluster granularity ($k=9$).
                4. **Depth-Corrected Biodiversity:** Analytical rarefaction and Shannon diversity overcome sequencing depth variation across stations.
                5. **Dual-Detector Novelty Screening:** Isolation Forest + LOF isolates genetically anomalous reads, filtering artefacts by spatial persistence.
                """
            )

    with col2:
        with st.container(key="card-pipe"):
            ui.card_header("Pipeline Architecture & Reproducibility", "End-to-end ML pipeline specifications")
            ui.key_values([
                ("Feature Extractor", "4-mer frequency (256-dim)", "mono"),
                ("PCA Space", f"{meta['settings']['pca_components']} components ({meta['pca_variance_explained']:.1%} variance)", "good"),
                ("Cluster Partitions", f"K-Means (k={k_clusters}), Ward Hierarchical, DBSCAN", ""),
                ("K-Means Silhouette", f"{meta['kmeans_internal']['silhouette']:.3f}", "good"),
                ("Rarefaction Depth", f"{meta['settings']['rarefaction_depth']:,} reads / station", "mono"),
                ("Anomaly Detection", f"Isolation Forest (500 trees) + LOF (top {meta['settings']['anomaly_top_fraction']:.0%})", ""),
                ("Run Timestamp (UTC)", f"{meta['created_utc'][:19]}", "mono"),
                ("Python / Scikit-Learn", f"{meta['python']} · sklearn {meta['library_versions']['scikit-learn']}", "mono"),
            ])

        with st.container(key="card-explore"):
            ui.card_header("Interactive Modules", "Navigate through the analysis workflows")
            st.markdown(
                """
                Explore individual facets of the analysis from the sidebar:
                - **Sequence Space:** Visualize 2D manifolds (UMAP/PCA) and inspect individual ASV nearest neighbors.
                - **Clusters:** Examine cluster purity, dominant taxonomic classes, and station read shares.
                - **Method Validation:** Benchmark K-Means vs Ward vs DBSCAN against internal and external metrics.
                - **Biodiversity:** Evaluate station richness, Shannon entropy, and latitudinal diversity gradients.
                - **Novelty Candidates:** Review the shortlist of flagged candidate species and verify their spatial support.
                - **Analyse Sequences:** Paste or upload new DNA reads to project them into sequence space in real time.
                - **Methodology:** Deep dive into mathematical formulas, algorithms, and references.
                """
            )


render()