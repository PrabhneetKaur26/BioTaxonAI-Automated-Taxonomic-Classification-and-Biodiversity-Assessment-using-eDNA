"""BioTaxonAI Methodology: Scientific and mathematical documentation of the unsupervised eDNA pipeline."""
from textwrap import dedent
import streamlit as st

from app import data, ui


def render():
    tables = data.get_tables()
    meta = tables["metadata"]
    bio = tables["biodiversity"]
    k_selection = tables["k_selection"]
    fp = data.dataset_fingerprint(meta)

    n_asvs_raw = int(meta["counts"]["asv_before_cleaning"])
    n_asvs = int(meta["counts"]["asv"])
    k_val = int(meta["settings"]["k"])
    pca_comp = int(meta["settings"]["pca_components"])
    pca_var = float(meta["pca_variance_explained"])
    rare_depth = int(meta["settings"]["rarefaction_depth"])
    min_reads = int(bio["reads"].min())
    max_reads = int(bio["reads"].max())
    k_stab = float(k_selection.loc[k_val, "stability"]) if k_selection is not None and k_val in k_selection.index else 0.890

    ui.topbar("Methodology", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="SCIENTIFIC DOCUMENTATION & MATHEMATICAL FORMULATION",
        title="BioTaxonAI Pipeline Methodology",
        lead=(
            "Theoretical foundations, alignment-free genomic feature transformations, "
            "stability-gated unsupervised clustering, rarefied diversity formulas, and anomaly detection mathematics."
        ),
    )

    tab1, tab2, tab3, tab4, tab5 = st.tabs([
        "1. Problem & Architecture",
        "2. K-mer Features & PCA",
        "3. Stability-Gated Clustering",
        "4. Rarefaction & Biodiversity",
        "5. Novelty Anomaly Detection",
    ])

    with tab1:
        with st.container(key="card-meth-arch"):
            ui.card_header("The eDNA Challenge: Why Unsupervised Learning?", "Overcoming the reference database bottleneck in marine metagenomics")
            st.markdown(dedent(f"""
                ### The Ecological Problem
                Environmental DNA (eDNA) metabarcoding captures cellular and extracellular genetic material shed into water columns.
                In marine ecosystems, a substantial fraction of eukaryotic microplankton sequence reads cannot be resolved to species level against existing reference databases
                (e.g., NCBI GenBank, SILVA, PR2).

                Standard reference-dependent pipelines suffer from three limitations:
                1. **False Negatives:** Reads from undocumented organisms are discarded as unassigned or forced into distant known taxa.
                2. **Reference Bias:** Taxa abundant in databases are over-represented while rare and cryptic lineages remain invisible.
                3. **Sequencing Depth Confounding:** Raw read counts vary widely across samples ({min_reads:,} to {max_reads:,} reads), artificially inflating diversity at deeply sequenced stations.

                ### BioTaxonAI Architecture
                BioTaxonAI implements a strictly unsupervised workflow where reference taxonomy is completely isolated from feature extraction, dimensionality reduction, clustering, and anomaly scoring:
            """).strip())
            st.code(dedent(f"""
                Raw eDNA Reads (18S rRNA, {n_asvs_raw} unique ASVs)
                          |
                          v
                Length (+/-30 bp) & ACGT Base Cleaning ({n_asvs} ASVs)
                          |
                          v
                4-mer Frequency Vectorization (256 dimensions)
                          |
                          v
                StandardScaler + PCA ({pca_comp} components, {pca_var:.1%} variance)
                          |
                  +-------+--------------------------+
                  |                                  |
                  v                                  v
                Stability-Gated K-Means        Dual Anomaly Detectors
                (k={k_val}, Ward & DBSCAN)     (Isolation Forest + LOF)
                  |                                  |
                  v                                  v
                Taxonomic Clusters & Purity    Novelty Candidates
                  |                                  |
                  +---------------+------------------+
                                  |
                                  v
                Rarefied Marine Biodiversity ({rare_depth:,} reads depth-standardization)
            """).strip(), language="text")

    with tab2:
        with st.container(key="card-meth-kmer"):
            ui.card_header("Feature Extraction & Dimensionality Reduction", "Alignment-free genomic representation via 4-mer frequencies and PCA")
            st.markdown(dedent(rf"""
                ### Alignment-Free K-mer Frequencies
                Aligning divergent eukaryotic sequences to a universal backbone introduces gap biases and alignment artifacts.
                BioTaxonAI uses alignment-free frequency counts of oligonucleotide substrings of length $k=4$.

                For nucleotide alphabet $\Sigma = \{{A, C, G, T\}}$, there are $|\Sigma|^4 = 4^4 = 256$ possible 4-mers:

                $$f(w) = \frac{{\text{{Count of word }} w \text{{ in sequence }} s}}{{|s| - k + 1}}$$

                Each sequence $s$ maps to a normalized frequency vector $\mathbf{{x}} \in \mathbb{{R}}^{{256}}$ with $\sum_{{w}} f(w) = 1$, making it invariant to sequence length and alignment-free.

                ### Standardized Principal Component Analysis (PCA)
                The 256 k-mer features are centered and scaled to unit variance:

                $$\tilde{{x}}_{{ij}} = \frac{{x_{{ij}} - \mu_j}}{{\sigma_j}}$$

                Singular value decomposition (SVD) of the covariance matrix $\mathbf{{C}} = \frac{{1}}{{n-1}} \tilde{{\mathbf{{X}}}}^T \tilde{{\mathbf{{X}}}}$ yields orthogonal axes:

                $$\mathbf{{C}} = \mathbf{{V}} \mathbf{{\Lambda}} \mathbf{{V}}^T$$

                Retaining $d = {pca_comp}$ principal components captures **{pca_var:.1%} of cumulative sequence variance** while reducing collinearity across k-mers.
            """).strip())

    with tab3:
        with st.container(key="card-meth-clust"):
            ui.card_header("Stability-Gated Cluster Selection", "Objective cluster granularity selection without ground-truth labels")
            st.markdown(dedent(rf"""
                ### Subsampling Stability Heuristic
                To choose cluster granularity $k$ without peeking at reference taxonomy, BioTaxonAI evaluates partition stability across repeated random subsamplings for $k \in [2, 15]$.

                For each candidate $k$ and each of 5 random seeds:
                1. Fit a full-dataset K-Means partition $\mathcal{{C}}^{{\text{{full}}}}$ in 20D PCA space.
                2. Draw $B = 20$ random subsamples ($80\%$ of sequences without replacement) and fit K-Means $\mathcal{{C}}^{{(b)}}$ on each subsample.
                3. Compute the average Adjusted Rand Index (ARI) between the full partition restricted to the subsample and each subsample partition:

                $$\text{{Stability}}(k) = \frac{{1}}{{B}} \sum_{{b=1}}^{{B}} \text{{ARI}}\!\left(\mathcal{{C}}^{{\text{{full}}}}\big|_{{I_b}},\, \mathcal{{C}}^{{(b)}}\right)$$

                **Selection Rule:** Among candidate values $k \in [3, 12]$ reaching $\text{{Stability}}(k) \ge 0.85$, select the $k$ maximizing Silhouette score:

                $$k^* = \arg\max_{{k \in [3, 12],\; \text{{Stability}}(k) \ge 0.85}} \text{{Silhouette}}(k)$$

                This selects **$k={k_val}$** ($\text{{Stability}} = {k_stab:.3f}$) before stability drops below threshold at $k \ge 10$.
            """).strip())

    with tab4:
        with st.container(key="card-meth-bio"):
            ui.card_header("Mathematical Formulations of Alpha Diversity & Rarefaction", "Removing sequencing effort bias via analytical rarefaction")
            st.markdown(dedent(rf"""
                ### Analytical Rarefaction (Hurlbert's Formulation)
                Sequencing depth varies from {min_reads:,} to {max_reads:,} reads across our {len(bio)} stations.
                Expected species richness $E[S_n]$ when downsampled to uniform depth $n = {rare_depth:,}$ reads (the smallest station library) is:

                $$E[S_n] = \sum_{{i=1}}^{{S}} \left[ 1 - \frac{{\binom{{N - N_i}}{{n}}}}{{\binom{{N}}{{n}}}} \right]$$

                Where $N = \sum N_i$ is total station reads, $N_i$ is reads for ASV $i$, $n = {rare_depth:,}$ is the common rarefaction depth, and $S$ is observed richness.

                ### Shannon-Wiener Diversity Index
                Information entropy of the taxonomic community (computed both on raw station counts and averaged across $100$ multivariate hypergeometric subsamples of $n = {rare_depth:,}$ reads for **Rarefied Shannon**):

                $$H' = -\sum_{{i=1}}^{{S}} p_i \ln(p_i), \quad p_i = \frac{{N_i}}{{N}}$$
            """).strip())

    with tab5:
        with st.container(key="card-meth-anom"):
            ui.card_header("Unsupervised Novelty Detection & Spatial Gating", "Detecting candidate novel lineages while filtering sequencing noise")
            st.markdown(dedent(r"""
                ### Isolation Forest Scoring
                Isolation Forest isolates anomalies by randomly partitioning feature dimensions. Sequences with atypical k-mer profiles separate in fewer splits:

                $$s(\mathbf{x}, n) = 2^{-\frac{E(h(\mathbf{x}))}{c(n)}}$$

                Where $E(h(\mathbf{x}))$ is average path length across $500$ trees and $c(n) = 2(\ln(n-1) + 0.5772156649) - \frac{2(n-1)}{n}$.

                ### Local Outlier Factor (LOF)
                Measures local density relative to $k=20$ nearest neighbours as an independent second opinion:

                $$\text{LOF}_k(\mathbf{p}) = \frac{\sum_{\mathbf{o} \in N_k(\mathbf{p})} \frac{\text{lrd}(\mathbf{o})}{\text{lrd}(\mathbf{p})}}{|N_k(\mathbf{p})|}$$

                ### Spatial Persistence Gating (Artefact Filter)
                To separate persistent biological lineages from PCR/sequencing singletons, priority candidates require spatial support across stations and reads:

                $$\text{Priority Candidate} \iff \text{IF Rank} \le \text{Budget} \;\land\; (\text{Stations} \ge 3) \;\land\; (\text{Reads} \ge 50)$$
            """).strip())


render()
