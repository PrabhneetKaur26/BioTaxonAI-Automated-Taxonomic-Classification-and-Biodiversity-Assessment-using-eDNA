"""BioTaxonAI Analyse Sequences: Real-time taxonomic clustering and anomaly detection on new or user-uploaded eDNA reads."""
import html
import numpy as np
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import pandas as pd

from app import data, ui
from src.edna import features, store


SAMPLE_SEQUENCES = {
    "Known Marine Copepod (Clausocalanus)": (
        "TACCTGGTTGATCCTGCCAGTAGTCATATGCTTGTCTCAAAGATTAAGCCATGCATGTCTAAGTACGCACGGCCGGTACAGTGAAACTGCGAATGGCTCATTAAATCAGTTATGGTTCCTTTGGTCGCTCGCTCCTCTCCTACTTGGATAACTGTGGTAATTCTAGAGCTAATACATGCAACGAGCGCCGACCTCCTCTTCGGAGAGGGCGACGCGTTTATTTAGATACAGAACCAACCGGGCTTCGGTCTGGTCGGATCGTGTCGACTGACCAT"
    ),
    "Atypical / Deep-Sea Outlier Candidate": (
        "TACCTGGTTGATCCTGCCAGTAGTCATATGCTTGTCTCAAAGATTAAGCCATGCATGTCTAAGTATAAACTGCTTTTTTGCGAATGGCTCATTAAATCAGTTATCGTTACTTTGATTCCTCCTACTTGGATAACTGTGGTAATTCTAGAGCTAATACATGCAACGAATCCCGACTTTCTTTTCGGAAGGGACGATGCATTTATTAGATAAAAGGCCAGCCGGGCTCCTGCCCGATCGTCTCGACTCCTCAT"
    ),
    "Synthetic / Non-Marine Negative Control": (
        "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC"
    ),
}


def parse_fasta_or_raw(text):
    """Extract sequence strings from either FASTA format or raw nucleotide text."""
    lines = text.strip().splitlines()
    sequences = []
    current_label = "Query_1"
    current_seq = []

    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_seq:
                sequences.append((current_label, "".join(current_seq).upper()))
                current_seq = []
            current_label = line[1:].strip() or f"Query_{len(sequences)+1}"
        else:
            current_seq.append(line.upper())

    if current_seq:
        sequences.append((current_label, "".join(current_seq).upper()))

    return sequences


def render():
    tables = data.get_tables()
    models = data.get_models()
    master = tables["master"]
    profiles = tables["profiles"]
    Z = tables["Z"]
    meta = tables["metadata"]
    fp = data.dataset_fingerprint(meta)

    scaler = models["scaler"]
    pca = models["pca"]
    kmeans = models["kmeans"]
    iso = models["isolation_forest"]

    # Benchmark score threshold from 92nd percentile (top 8%)
    anomaly_threshold = float(master["if_score"].quantile(1.0 - meta["settings"]["anomaly_top_fraction"]))

    ui.topbar("Analyse Sequences", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="REAL-TIME INFERENCE & CLASSIFICATION",
        title="Analyse New eDNA Reads",
        lead=(
            "Upload or paste unlabelled 18S rRNA sequence reads to predict their taxonomic cluster, compute Isolation Forest novelty scores, "
            "identify closest known reference relatives in 20D PCA space, and visualize their position in sequence space."
        ),
    )

    # Input method selection
    col_input, col_sample = st.columns([1.4, 0.8], gap="large")

    with col_input:
        input_type = st.radio("Input Source:", ["Paste DNA Sequence / FASTA", "Upload FASTA File"], horizontal=True)

        user_seq_text = ""
        if input_type == "Paste DNA Sequence / FASTA":
            user_seq_text = st.text_area(
                "Enter DNA Sequence(s) (FASTA or plain A/C/G/T):",
                value=SAMPLE_SEQUENCES["Known Marine Copepod (Clausocalanus)"],
                height=150,
                help="Enter at least 40 bp of 18S rRNA sequence.",
            )
        else:
            uploaded_file = st.file_uploader("Upload .fasta or .txt file", type=["fasta", "fa", "txt"])
            if uploaded_file is not None:
                user_seq_text = uploaded_file.read().decode("utf-8")

    with col_sample:
        st.markdown("**Load Example Sequence:**")
        for name, seq in SAMPLE_SEQUENCES.items():
            if st.button(name, use_container_width=True):
                st.session_state["preset_seq"] = seq
                st.rerun()

        if "preset_seq" in st.session_state and input_type == "Paste DNA Sequence / FASTA":
            user_seq_text = st.session_state.pop("preset_seq")

    if not user_seq_text.strip():
        st.info("Paste a sequence above to run analysis.")
        return

    parsed = parse_fasta_or_raw(user_seq_text)
    if not parsed:
        st.error("No valid nucleotide sequences found.")
        return

    st.markdown("---")
    ui.card_header(f"Analysis Results ({len(parsed)} Sequence{'s' if len(parsed) > 1 else ''})", "Inference via 4-mer Scaler + PCA + K-Means + Isolation Forest")

    # If multiple sequences, let user select which one to inspect
    selected_idx = 0
    if len(parsed) > 1:
        labels = [f"{lbl} ({len(seq)} bp)" for lbl, seq in parsed]
        selected_label = st.selectbox("Select Sequence to View:", labels)
        selected_idx = labels.index(selected_label)

    label, seq = parsed[selected_idx]

    # Validate sequence
    clean_seq = "".join(c for c in seq if c in "ACGTN")
    if len(clean_seq) < 30:
        st.error(f"Sequence '{label}' is too short ({len(clean_seq)} bp). Must be at least 30 bp.")
        return

    # 1. Feature extraction
    X_query, _ = features.kmer_frequency_matrix([clean_seq], k=meta["settings"]["kmer_size"])
    gc = features.gc_content([clean_seq])[0]

    # 2. Scaling & PCA projection
    Z_query = pca.transform(scaler.transform(X_query))

    # 3. K-Means prediction
    pred_cluster = int(kmeans.predict(Z_query)[0])
    c_meta = profiles.loc[pred_cluster]

    # 4. Isolation Forest novelty score
    if_score = float(-iso.score_samples(Z_query)[0])
    is_novel = if_score >= anomaly_threshold

    # 5. Nearest neighbors in 20D PCA space
    dist_to_all = np.linalg.norm(Z - Z_query[0], axis=1)
    top_indices = np.argsort(dist_to_all)[:5]
    nn_df = master.iloc[top_indices][["cluster_kmeans", "major_group", "tax_class", "scientific_name", "rank"]].copy()
    nn_df.insert(0, "distance", dist_to_all[top_indices])

    # 6. Display KPI Results
    verdict_color = "#F43F5E" if is_novel else ui.GREEN
    verdict_text = "POTENTIAL NOVEL TAXON" if is_novel else "MATCHES KNOWN LINEAGE"

    ui.kpi_row([
        ("Predicted Cluster", f"Cluster {pred_cluster}", f"Dominant: {c_meta['dominant_group']}", ui.cluster_color(pred_cluster), "K-Means cluster in 20D PCA space"),
        ("Dominant Class", f"{c_meta['dominant_class']}", f"{c_meta['class_purity']:.1%} purity", ui.SKY, "Most frequent taxonomic class in predicted cluster"),
        ("Isolation Forest Score", f"{if_score:.3f}", f"Threshold: {anomaly_threshold:.3f}", verdict_color, "Anomaly score in 20D feature space (higher = more anomalous)"),
        ("Novelty Assessment", verdict_text, f"{'Exceeds top 8% anomaly budget' if is_novel else 'Within expected distribution'}", verdict_color, "Comparison against dataset anomaly distribution"),
        ("GC Content", f"{gc:.1f}%", f"Cluster mean: {c_meta['mean_gc']:.1f}%", ui.AMBER, "Percentage of Guanine and Cytosine bases"),
        ("Sequence Length", f"{len(clean_seq):,} bp", "18S rRNA amplicon", ui.PURPLE, "Nucleotide length"),
    ])

    col_res_left, col_res_right = st.columns([1, 1], gap="large")

    with col_res_left:
        with st.container(key="card-res-details"):
            ui.card_header("Predicted Taxonomic Affinity", f"Affinity to Cluster {pred_cluster}")
            ui.key_values([
                ("Cluster Medoid / Rep ASV", str(c_meta["representative_asv"]), "mono"),
                ("Cluster Dominant Group", f"{c_meta['dominant_group']} ({c_meta['group_purity']:.1%} purity)", "good"),
                ("Top Genera in Cluster", str(c_meta["top_genera"]), ""),
                ("Distance to Nearest ASV", f"{dist_to_all[top_indices[0]]:.2f} (in 20D PCA space)", "good"),
                ("Nearest ASV ID", str(master.index[top_indices[0]]), "mono"),
            ])

            st.markdown("**Closest Reference Database Sequences:**")
            st.dataframe(nn_df.style.format({"distance": "{:.2f}"}), use_container_width=True)

    with col_res_right:
        with st.container(key="card-res-pca"):
            ui.card_header("Placement in Sequence Space", "PC1 vs PC2 projection showing reference clusters and query position")

            # Plot PCA background points
            fig_placement = go.Figure()

            # Background reference ASVs
            for cid in sorted(master["cluster_kmeans"].unique()):
                sub = master[master["cluster_kmeans"] == cid]
                fig_placement.add_trace(go.Scatter(
                    x=sub["pca1"],
                    y=sub["pca2"],
                    mode="markers",
                    name=f"Cluster {cid}",
                    marker=dict(color=ui.cluster_color(cid), size=6, opacity=0.55),
                    hoverinfo="skip",
                ))

            # Query sequence marker
            query_pc1, query_pc2 = Z_query[0, 0], Z_query[0, 1]
            fig_placement.add_trace(go.Scatter(
                x=[query_pc1],
                y=[query_pc2],
                mode="markers+text",
                name="Query Sequence",
                text=["YOUR QUERY"],
                textposition="top center",
                textfont=dict(color="#FFF", size=13, family="Inter"),
                marker=dict(
                    color="#F43F5E" if is_novel else "#FBBF24",
                    size=16,
                    symbol="diamond",
                    line=dict(color="#FFFFFF", width=2),
                ),
                hovertemplate=f"<b>{html.escape(label)}</b><br>PC1: {query_pc1:.2f}<br>PC2: {query_pc2:.2f}<br>Score: {if_score:.3f}<extra></extra>",
            ))

            fig_placement.update_layout(
                xaxis_title="Principal Component 1",
                yaxis_title="Principal Component 2",
                showlegend=False,
            )
            ui.style_figure(fig_placement, height=360)
            st.plotly_chart(fig_placement, use_container_width=True)


render()
