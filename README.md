# BioTaxonAI: Automated Taxonomic Classification and Biodiversity Assessment using eDNA

[![Python 3.13](https://img.shields.io/badge/python-3.13-blue.svg)](https://www.python.org/downloads/)
[![Streamlit App](https://img.shields.io/badge/Streamlit-1.67.0-FF4B4B.svg)](https://streamlit.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

An unsupervised machine learning platform for clustering unlabelled marine environmental DNA (eDNA 18S rRNA) amplicon reads, estimating depth-standardized ecological biodiversity, and discovering potentially novel or undocumented eukaryotic species without reference database bias.

---

## The Problem
Environmental DNA (eDNA) samples from marine and coastal waters capture mixed genetic material from hundreds of co-occurring micro- and macro-organisms. However:
1. **Reference Gaps:** 40–70% of marine eukaryotic sequences cannot be assigned by reference databases (NCBI/SILVA/PR2) because the organisms have never been cataloged.
2. **Alignment Bottlenecks:** Multiple sequence alignment across hypervariable regions introduces severe indel and gap artifacts.
3. **Sequencing Depth Bias:** Naive species counts strongly correlate with sequencing library depth rather than true ecological richness.

## The BioTaxonAI Solution
- **Alignment-Free K-mer Encoding:** Deconstructs reads into length-invariant 4-mer frequencies ($4^4 = 256$ dimensions).
- **Dimensionality Reduction:** 20 PCA components capture ~70% of sequence variance.
- **Stability-Gated Taxonomic Clustering:** Selects optimal granularity ($k=9$) based on subsampling stability ($\ge 0.85$).
- **Depth-Standardized Rarefaction:** Analytical rarefaction to 1,263 reads per station eliminates library depth bias.
- **Dual Anomaly Detection (Novelty Discovery):** Isolation Forest (500 trees) + Local Outlier Factor flags divergent lineages; spatial persistence filtering ($\ge 3$ stations, $\ge 50$ reads) filters sequencing noise.
- **Real-Time Inference:** Upload or paste new eDNA reads to predict cluster, assess novelty, and plot placement in sequence space.

---

## Quick Start (How to Run)

### Option 1: Double-click Launcher (Windows)
Double-click `run_app.bat` in the project root.

### Option 2: PowerShell / Command Line
Activate the virtual environment and run Streamlit:

```powershell
# From the project root:
.venv\Scripts\streamlit.exe run app/streamlit_app.py
```

Or activate the environment first:
```powershell
.venv\Scripts\Activate.ps1
streamlit run app/streamlit_app.py
```

The application will launch automatically at `http://localhost:8501`.

---

## Application Modules (8 Interactive Views)

1. **Overview (`/overview`):** High-level KPIs, dataset taxonomic composition, problem formulation, and pipeline highlights.
2. **Sequence Space (`/sequence-space`):** Interactive 2D UMAP & PCA manifolds, cluster overlays, DNA fragment search, and nearest-neighbour investigations.
3. **Clusters (`/clusters`):** Profiles for all 9 K-Means clusters, group and class purity, spatial read-share heatmap, and medoid sequence inspector.
4. **Method Validation (`/method-validation`):** Benchmarking K-Means vs Hierarchical (Ward) vs DBSCAN, internal geometry scores, external validation against held-out taxonomy, and $k$-selection stability curve.
5. **Biodiversity (`/biodiversity`):** Alpha diversity across 20 marine stations, empirical proof of sequencing depth bias removal via rarefaction, and latitudinal diversity gradients.
6. **Novelty Candidates (`/novelty`):** Shortlist of flagged candidate novel species, configurable review budget slider, priority spatial filtering, and post-hoc taxonomic enrichment evidence.
7. **Analyse Sequences (`/analyse`):** Real-time tool to input or upload unlabelled FASTA sequences, predict taxonomic cluster, calculate Isolation Forest novelty scores, and project coordinates in 2D space.
8. **Methodology (`/methodology`):** Detailed mathematical formulations, algorithmic workflow diagrams, and ecological literature citations.

---

## Pipeline Execution (Retraining)

To re-run the entire offline training pipeline from raw OBIS data:
```bash
.venv\Scripts\python.exe -m scripts.run_pipeline
```
This produces all models in `models/`, intermediate representations in `data/processed/`, and evaluation tables in `outputs/`.