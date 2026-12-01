"""BioTaxonAI Methodology: Scientific and mathematical documentation of the unsupervised eDNA pipeline."""
import html
import streamlit as st

from app import data, ui


def render():
    tables = data.get_tables()
    meta = tables["metadata"]
    fp = data.dataset_fingerprint(meta)

    ui.topbar("Methodology", "OBIS eDNA 18S rRNA", fp)

    ui.hero(
        eyebrow="SCIENTIFIC DOCUMENTATION & MATHEMATICAL FORMULATION",
        title="BioTaxonAI Pipeline Methodology",
        lead=(
            "A comprehensive overview of the theoretical foundations, genomic feature transformations, "
            "unsupervised clustering algorithms, ecological diversity formulas, and anomaly detection mathematics powering BioTaxonAI."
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
            st.markdown(
                """
                ### The Ecological Problem
                Environmental DNA (eDNA) metabarcoding captures cellular and extracellular genetic material shed into water columns.
                In marine ecosystems, up to 70% of eukaryotic microplankton sequence reads cannot be matched against existing reference databases
                (e.g., NCBI GenBank, SILVA, PR2).

                Standard bioinformatics pipelines (such as BLAST or naive RDP classifiers) suffer from three fatal flaws:
                1. **False Negatives:** Reads from undocumented organisms are either discarded as unassigned or arbitrarily forced into distant known taxa.
                2. **Reference Bias:** Taxa present in reference databases are over-represented, while rare and cryptic lineages remain invisible.
                3. **Sequencing Depth Confounding:** Raw read counts vary by orders of magnitude across samples, artificially inflating diversity metrics at heavily sequenced stations.

                ### BioTaxonAI Architecture
                BioTaxonAI implements a strictly unsupervised workflow where reference taxonomy is completely isolated from training:
                ```
                Raw eDNA Reads (18S rRNA)
                          │
                          ▼
                Quality Filtering & Chimera Removal (498 ASVs)
                          │
                          ▼
                4-mer Frequency Vectorization (256 dimensions)
                          │
                          ▼
                StandardScaler + PCA (20 components, ~70% variance)
                          │
                  ┌───────┴──────────────────────────┐
                  ▼                                  ▼
           Stability-Gated K-Means           Dual Anomaly Detectors
           (k=9, Ward & DBSCAN Benchmarks)   (Isolation Forest + LOF)
                  │                                  │
                  ▼                                  ▼
           Taxonomic Clusters & Purity       Novelty Candidates
                  │                                  │
                  └───────────────┬──────────────────┘
                                  ▼
                   Rarefied Marine Biodiversity
                   (1,263 reads depth-standardization)
                ```
                """
            )

    with tab2:
        with st.container(key="card-meth-kmer"):
            ui.card_header("Feature Extraction & Dimensionality Reduction", "Alignment-free genomic representation via 4-mer frequencies and PCA")
            st.markdown(
                r"""
                ### Alignment-Free K-mer Frequencies
                Aligning hundreds of divergent eukaryotic sequences to a universal backbone introduces alignment artifacts and gap biases.
                BioTaxonAI employs an alignment-free frequency count of oligonucleotide substrings of length $k=4$.

                For nucleotide alphabet $\Sigma = \{A, C, G, T\}$, there are $|\Sigma|^4 = 4^4 = 256$ possible 4-mers:
                $$f(w) = \frac{\text{Count of word } w \text{ in sequence } s}{|s| - k + 1}$$

                Each sequence $s$ is mapped to a normalized frequency vector $\mathbf{x} \in \mathbb{R}^{256}$ such that $\sum_{w} f(w) = 1$.
                This representation is:
                - Invariant to variable sequence length.
                - Robust to sequencing indels.
                - Completely alignment-free.

                ### Standardized Principal Component Analysis (PCA)
                The 256 k-mer features are first centered and scaled to unit variance:
                $$\tilde{x}_{ij} = \frac{x_{ij} - \mu_j}{\sigma_j}$$

                We compute the singular value decomposition (SVD) of the covariance matrix $\mathbf{C} = \frac{1}{n-1} \tilde{\mathbf{X}}^T \tilde{\mathbf{X}}$:
                $$\mathbf{C} = \mathbf{V} \mathbf{\Lambda} \mathbf{V}^T$$

                Retaining $d = 20$ principal components captures **70.2% of the cumulative sequence variance** while eliminating noise and collinearity.
                """
            )

    with tab3:
        with st.container(key="card-meth-clust"):
            ui.card_header("Stability-Gated Cluster Selection", "Rigorous hyperparameter tuning without ground-truth labels")
            st.markdown(
                r"""
                ### Subsampling Stability Heuristic
                To objectively determine the optimal cluster granularity $k$ without looking at reference taxonomy, BioTaxonAI evaluates cluster stability across repeated random subsamplings.

                For each candidate $k \in [2, 15]$:
                1. We draw 20 random bootstrap subsamples (80% of data each).
                2. We fit independent K-Means models across 5 random seeds.
                3. We compute pairwise Adjusted Rand Index (ARI) on overlapping points between runs:
                $$\text{Stability}(k) = \frac{1}{\binom{B}{2}} \sum_{i < j} \text{ARI}(\mathcal{C}_i, \mathcal{C}_j)$$

                **Selection Rule:** We select the maximum $k$ such that $\text{Stability}(k) \ge 0.85$.
                This identified **$k=9$** as the optimal natural partition before cluster fragmentation occurs.
                """
            )

    with tab4:
        with st.container(key="card-meth-bio"):
            ui.card_header("Mathematical Formulations of Alpha Diversity & Rarefaction", "Removing sequencing effort bias via analytical rarefaction")
            st.markdown(
                r"""
                ### Analytical Rarefaction (Hurlbert's Formulation)
                Sequencing depth varies from 1,263 to 6,104 reads across our 20 stations.
                The expected species richness $E[S_n]$ when downsampled to a uniform library depth $n = 1,263$ (the minimum observed library) is given by:
                $$E[S_n] = \sum_{i=1}^{S} \left[ 1 - \frac{\binom{N - N_i}{n}}{\binom{N}{n}} \right]$$

                Where:
                - $N$ is the total read count for the station ($\sum N_i$).
                - $N_i$ is the number of reads for ASV $i$.
                - $n$ is the standardized rarefaction depth ($n = 1,263$).
                - $S$ is the total observed richness.

                ### Shannon-Wiener Diversity Index
                Information entropy of the taxonomic community:
                $$H' = -\sum_{i=1}^{S} p_i \ln(p_i), \quad p_i = \frac{N_i}{N}$$

                ### Simpson's Diversity Index
                Probability that two randomly sampled reads belong to different ASVs:
                $$1 - D = 1 - \sum_{i=1}^{S} p_i^2$$

                ### Pielou's Evenness
                Equitability of abundance distribution across observed taxa:
                $$J' = \frac{H'}{\ln(S)}$$
                """
            )

    with tab5:
        with st.container(key="card-meth-anom"):
            ui.card_header("Unsupervised Novelty Detection & Spatial Gating", "Detecting novel lineages while controlling for sequencing noise")
            st.markdown(
                r"""
                ### Isolation Forest Scoring
                Isolation Forest isolates anomalies by randomly partitioning feature dimensions. Because anomalous sequences possess atypical k-mer profiles, they are isolated in very few partition steps.

                The anomaly score $s(\mathbf{x}, n)$ for sequence $\mathbf{x}$ across an ensemble of 500 isolation trees is:
                $$s(\mathbf{x}, n) = 2^{-\frac{E(h(\mathbf{x}))}{c(n)}}$$
                Where $E(h(\mathbf{x}))$ is the average path length across all trees, and $c(n)$ is the average path length of unsuccessful searches in a Binary Search Tree:
                $$c(n) = 2 \left( \ln(n - 1) + 0.5772156649 \right) - \frac{2(n - 1)}{n}$$

                ### Local Outlier Factor (LOF)
                Measures local density relative to $k=20$ nearest neighbors:
                $$\text{LOF}_k(\mathbf{p}) = \frac{\sum_{\mathbf{o} \in N_k(\mathbf{p})} \frac{\text{lrd}(\mathbf{o})}{\text{lrd}(\mathbf{p})}}{|N_k(\mathbf{p})|}$$

                ### Spatial Persistence Gating (Artefact Filter)
                A critical innovation in BioTaxonAI: PCR errors, chimera escapees, and Illumina index hops frequently appear as singleton anomalies.
                We establish an ecological gating rule:
                $$\text{Priority Candidate} \iff \text{IF Rank} \le \text{Budget} \;\land\; (\text{Stations} \ge 3) \;\land\; (\text{Reads} \ge 50)$$
                This discards sequencing noise, prioritizing robust candidate species that persist across multiple marine sampling sites.
                """
            )


render()
