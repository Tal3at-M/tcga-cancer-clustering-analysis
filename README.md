# Discovering Cancer Types from Gene Expression Without Labels

An unsupervised machine learning and dimensionality reduction study on the **TCGA-PANCAN-HiSeq-801x20531** gene expression dataset (801 samples × 20,531 genes), comparing representation learning methods and clustering algorithms without relying on class labels during training.

## Project Structure

- `clustering_project.ipynb` — End-to-end Jupyter notebook covering EDA, dimensionality reduction, clustering, scalability benchmarks, and evaluation.
- `report.md` — Technical report detailing methodology, experiments, and findings.
- `Discovering Cancer Types from Gene Expression Without Labels.pdf` — Formatted project report.
- `presentation.pptx` — Slide deck summarizing the workflow and results.
- `results.csv` — Exported evaluation metrics and experiment outputs.
- `figures/` — Generated plots (`A1`–`A5` EDA, `B1`–`B3` structure/dendrograms/projections, `C1`–`C7` ARI/NMI heatmaps, runtime/memory, preservation, and comparisons).
- `data/` — Excluded from Git tracking via `.gitignore` (`.tar.gz`, `.zip`, and raw CSV files).

## Dataset

- **Dataset:** `TCGA-PANCAN-HiSeq-801x20531` (801 samples, 20,531 gene features).
- **Note:** Raw archive and CSV files are not committed to the repository due to GitHub file/push size limits. Place the dataset locally under `data/TCGA-PANCAN-HiSeq-801x20531/` (`data.csv` and `labels.csv`) before re-running the notebook.

## Methods Covered

- **Exploratory Analysis:** Class distribution, gene variance profiling, top variable gene correlations, and PCA explained variance.
- **Dimensionality Reduction:** PCA, Isomap, LLE, t-SNE, UMAP, and distance-preservation / runtime / memory benchmarks.
- **Clustering & Evaluation:** K-Means, Hierarchical clustering, and DBSCAN evaluated with ARI, NMI, cross-tabulations, and scalability curves.

## Getting Started

```bash
git clone [https://github.com/Tal3at-M/tcga-cancer-clustering-analysis.git](https://github.com/Tal3at-M/tcga-cancer-clustering-analysis.git)
cd tcga-cancer-clustering-analysis
pip install numpy pandas scikit-learn matplotlib seaborn umap-learn jupyter
jupyter notebook clustering_project.ipynb
