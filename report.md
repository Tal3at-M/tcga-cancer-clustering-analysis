# Discovering Cancer Types from Gene Expression Without Labels

*Unsupervised learning project — clustering and dimensionality reduction on the TCGA pan-cancer RNA-Seq data.*

## 1. Introduction

We have 801 cancer patients, each described by the expression level of 20,531 genes. Every patient has one of five cancer types — BRCA (breast), KIRC (kidney), COAD (colon), LUAD (lung) and PRAD (prostate) — but we **hide** that label and ask two questions:

1. Can clustering algorithms automatically group the patients into their real cancer types?
2. Does dimensionality reduction (DR) make clustering on such high-dimensional data faster and better?

The true labels are used only to score the clusters (ARI, NMI) and by LDA, the single supervised DR method, which is reported as a reference ceiling rather than a fair competitor.

**Short answer:** yes and yes. The best unsupervised pipeline (**t-SNE + KMeans**) reaches **ARI 0.991 / NMI 0.986**, misplacing only 3 of 801 patients, and clustering on PCA-50 is **×81 faster** than on the original genes.

## 2. Dataset

- **Source:** UCI Machine Learning Repository, *Gene expression cancer RNA-Seq* (ID 401), a subset of The Cancer Genome Atlas (TCGA) pan-cancer HiSeq data. Downloaded automatically by the notebook into `data/` (the zip holds a `.tar.gz` with `data.csv` and `labels.csv`). The download worked, so the Olivetti-faces fallback was **not** needed.
- **Size:** 801 samples × 20,531 genes, no missing values. Values are on a log-like scale from 0 to about 21; 14.2% of all values are exactly zero.
- **Classes:** BRCA 300, KIRC 146, LUAD 141, PRAD 136, COAD 78 — unbalanced (BRCA is 37%), but every class is reasonably large (`figures/A1_class_distribution.png`).
- **Structure:** most genes vary little and a few vary a lot (`A2_gene_variance_hist.png`); the top-20 most variable genes form clearly correlated blocks (`A4_top20_correlation_heatmap.png`), a sign of redundancy. PCA needs 373 components for 90% and 530 for 95% of the variance; 50 components keep 63.7% (`A5_pca_explained_variance.png`).
- **Preprocessing:** 267 constant (zero-variance) genes were dropped, leaving 20,264; then every gene was standardised to mean 0 and standard deviation 1 (`StandardScaler`) so that no gene dominates the distances just because of its scale.

## 3. Methodology

**Pipeline:** data → drop constant genes → standard scaling → dimensionality reduction (or none) → clustering (k = 5) → evaluation.

- **Dimensionality reduction (7 methods).** Linear: PCA (50 components), LDA (4 = classes − 1, *supervised*), Gaussian Random Projection (50). Non-linear: Isomap (10, n_neighbors = 10), LLE (10, n_neighbors = 12), t-SNE (2, perplexity = 30), UMAP (10, n_neighbors = 15, min_dist = 0.1). Isomap, LLE, t-SNE and UMAP are fitted on the PCA-50 output, a common practice that removes noise and makes neighbour searches far cheaper.
- **Clustering (5 algorithms, 3 families).** K-means family: KMeans (k-means++, 10 restarts) and MiniBatchKMeans. Hierarchical: Agglomerative clustering with Ward linkage (plus a scipy dendrogram on PCA-50). Density-based: DBSCAN (min_samples = 5, `eps` chosen automatically at the elbow of the 5-nearest-neighbour distance curve) and HDBSCAN (min_cluster_size = 20).
- **Evaluation.** External: ARI and NMI against the hidden labels. Internal: Silhouette and Davies–Bouldin (noise points excluded). Also number of clusters, % noise, runtime (`time.perf_counter`) and peak memory (`tracemalloc`). For DR methods: trustworthiness (k = 10) and the Spearman correlation between pairwise distances before and after reduction (300-patient subsample).
- **Reproducibility.** `RANDOM_STATE = 42` everywhere; one reusable function runs all algorithms on any representation.

## 4. Experiments

8 representations (original + 7 DR) × 5 algorithms = **40 experiments**, all stored in `results.csv` (metrics, clustering time and memory, plus the DR fit time and memory of the representation). The whole notebook ran top to bottom in about 4.7 minutes on a laptop CPU (no GPU).

## 5. Results

**Table 1 – ARI (NMI in brackets) for every representation × algorithm.**

| Representation | KMeans | MiniBatchKMeans | Agglomerative | DBSCAN | HDBSCAN |
|---|---:|---:|---:|---:|---:|
| Original | 0.800 (0.856) | 0.591 (0.751) | 0.775 (0.833) | -0.006 (0.010) | 0.126 (0.232) |
| PCA | 0.815 (0.865) | 0.806 (0.828) | 0.777 (0.838) | 0.000 (0.009) | 0.385 (0.590) |
| LDA *(supervised)* | 0.996 (0.995) | 0.996 (0.995) | 0.998 (0.995) | 0.949 (0.919) | 0.995 (0.991) |
| GRP | 0.744 (0.785) | 0.689 (0.729) | 0.791 (0.767) | -0.000 (0.012) | 0.111 (0.264) |
| Isomap | 0.983 (0.972) | 0.979 (0.967) | 0.966 (0.956) | 0.346 (0.582) | 0.658 (0.770) |
| LLE | 0.959 (0.956) | 0.456 (0.609) | 0.925 (0.922) | 0.207 (0.404) | 0.623 (0.727) |
| t-SNE | 0.991 (0.986) | 0.991 (0.986) | 0.991 (0.986) | 0.821 (0.882) | 0.991 (0.986) |
| UMAP | 0.991 (0.986) | 0.991 (0.986) | 0.991 (0.986) | 0.841 (0.907) | 0.885 (0.935) |

**Table 2 – Cost and distance preservation of each DR method** (non-linear methods are fitted on PCA-50, so their time excludes the 4.1 s PCA step).

| DR method | Dims | Fit time (s) | Peak mem (MB) | Trustworthiness | Spearman dist. corr. | Best ARI |
|---|---:|---:|---:|---:|---:|---:|
| PCA | 50 | 4.11 | 159.7 | 0.993 | 0.942 | 0.815 |
| LDA | 4 | 36.75 | 676.0 | 0.759 | 0.347 | 0.998 |
| GRP | 50 | 0.23 | 8.4 | 0.963 | 0.820 | 0.791 |
| Isomap | 10 | 0.43 | 21.7 | 0.953 | 0.660 | 0.983 |
| LLE | 10 | 0.56 | 6.3 | 0.903 | 0.429 | 0.959 |
| t-SNE | 2 | 20.72 | 5.6 | 0.951 | 0.375 | 0.991 |
| UMAP | 10 | 2.69 | 4.0 | 0.948 | 0.347 | 0.991 |

**Table 3 – Clustering runtime on original vs. reduced data.**

| Algorithm | Original (s) | PCA-50 (s) | UMAP-10 (s) | Speed-up (PCA) |
|---|---:|---:|---:|---:|
| KMeans | 9.09 | 0.154 | 0.131 | ×59 |
| MiniBatchKMeans | 4.05 | 0.179 | 0.140 | ×23 |
| Agglomerative | 7.04 | 0.101 | 0.068 | ×69 |
| DBSCAN | 1.83 | 0.040 | 0.032 | ×46 |
| HDBSCAN | 31.49 | 0.186 | 0.121 | ×169 |
| **All 5** | **53.51** | **0.661** | **0.491** | **×81** |

Key figures:

- ARI heatmap — `figures/C1_ari_heatmap.png` (NMI version: `C1_nmi_heatmap.png`)
- 2-D views of every DR method, coloured by true type — `figures/B2_dr_2d_grid.png`
- Clustering runtime, original vs. reduced (log scale) — `figures/C3_clustering_runtime_scalability.png`
- Best clusters vs. true types on a UMAP map, and their crosstab — `figures/C4_best_predicted_vs_true.png`, `figures/C5_best_crosstab.png`

![ARI heatmap](figures/C1_ari_heatmap.png)

![Runtime original vs reduced](figures/C3_clustering_runtime_scalability.png)

![Best clusters vs true types](figures/C4_best_predicted_vs_true.png)

**Main observations**

1. **Best unsupervised result:** t-SNE + KMeans, ARI 0.991, NMI 0.986, Silhouette 0.717. 7 combinations tie at this ARI: t-SNE + KMeans, t-SNE + MiniBatchKMeans, t-SNE + Agglomerative, t-SNE + HDBSCAN, UMAP + KMeans, UMAP + MiniBatchKMeans, UMAP + Agglomerative. The crosstab shows only 3 misplaced patients.
2. **Baseline:** on the original genes the best ARI is 0.800 (KMeans); PCA-50 raises it slightly to 0.815, Isomap to 0.983, LLE to 0.959, t-SNE and UMAP to 0.991. Random Projection (0.791) does not improve on the original data.
3. **Speed:** all five algorithms together take 53.5 s on the original data, 0.66 s on PCA-50 (×81; ×11 including the PCA fit) and 0.49 s on UMAP-10 (×109). The largest clustering peak memory falls from 381 MB to 2.9 MB.
4. **Density methods:** on the original data DBSCAN returns 1 cluster (ARI -0.006) and HDBSCAN labels 51.1% of patients as noise (ARI 0.126). On t-SNE, HDBSCAN reaches ARI 0.991 with 0.0% noise.
5. **Algorithms on average** (mean ARI over the 8 representations): KMeans 0.910, Agglomerative 0.902, MiniBatchKMeans 0.812, HDBSCAN 0.597, DBSCAN 0.395.
6. **LDA (supervised):** LDA + Agglomerative reaches ARI 0.998 / NMI 0.995, the highest of all, as expected from a method that saw the labels.

## 6. Discussion

**Linear vs. non-linear DR.** PCA and Random Projection preserve global geometry best (Spearman distance correlation 0.94 and 0.82) but leave the five types partly overlapping, so clustering improves little over the original data. The non-linear methods (Isomap, LLE, t-SNE, UMAP) bend the space so that each type becomes a compact, separate group, which is exactly what k-means and Ward need: their best ARI rises from about 0.8 to 0.96–0.99. Isomap shows why: its embedding distances correlate 0.98 with *geodesic* distances (shortest path along the neighbour graph — "driving on roads") but only 0.72 with straight-line *Euclidean* distances ("flying"), i.e. it follows the curved shape of the data rather than straight lines.

**Why density methods struggle in very high dimensions.** In 20,000 dimensions all pairwise distances become large and similar (the *curse of dimensionality*): the k-distance curve is smooth with no clear gap, so any `eps` either joins almost everyone into one cluster (DBSCAN: 1 cluster) or leaves many points as noise (HDBSCAN: 51% noise). The same happens on PCA-50 for DBSCAN. On compact 2-D/10-D embeddings, density differences become visible and HDBSCAN works well (ARI 0.991 on t-SNE, 0.885 on UMAP). Density methods have the advantage of choosing the number of clusters themselves, but they need a low-dimensional input.

**LDA uses labels.** LDA's axes are chosen to separate the known classes, so its near-perfect ARI (0.998) is an upper bound, not a fair result. Its trustworthiness (0.76) is the lowest, because it throws away everything that does not separate the classes.

**t-SNE: great for pictures and clusters, not for global distances.** t-SNE ties for the best ARI and keeps local neighbourhoods (trustworthiness 0.95), but its Spearman distance correlation is only 0.38: the sizes of and gaps between clusters on a t-SNE map have no reliable meaning. UMAP behaves the same way (0.35). t-SNE also only produces 2–3 dimensions and cannot transform new patients without re-fitting.

**Speed and memory trade-offs.** Reducing first makes every clustering algorithm one to two orders of magnitude faster (×81 in total on PCA-50) and cuts clustering memory from 381 MB to a few MB. The DR step has its own cost: LDA was the most expensive (36.8 s, 676 MB, because it works on all genes), t-SNE took 20.7 s, PCA 4.1 s, while Random Projection was almost free (0.23 s). With one DR step reused by many clustering runs, the trade-off is clearly positive.

## 7. Limitations

- **k = 5 was given** to the k-means and hierarchical methods. In true discovery the number of types is unknown (it could be chosen with silhouette or the dendrogram).
- **One dataset and one random seed.** Non-linear DR and MiniBatchKMeans results can vary with the seed (e.g. MiniBatchKMeans on LLE: ARI 0.456 vs. 0.959 for KMeans).
- **Evaluation depends on labels**: ARI/NMI need the true types, and the cancer types are very distinct tissues, which makes this an easier problem than finding sub-types.
- **Simple hyper-parameter choices**: DBSCAN's automatic `eps` elbow, and fixed neighbour counts for Isomap/LLE/UMAP, were not tuned.
- **Timings are from one laptop run**; `tracemalloc` only measures Python/NumPy allocations, not total process memory. The silhouette score is computed in each representation's own space, so it is not comparable across representations.

## 8. Conclusion

Cancer types can be recovered from gene expression without any labels: after reducing the 20,264 genes with a non-linear method, simple k-means reaches ARI 0.991, almost matching the supervised LDA ceiling (0.998). Dimensionality reduction helps on both fronts — accuracy (best ARI 0.800 → 0.991) and speed (×81 faster clustering on PCA-50) — and it is what makes density-based methods usable at all. A practical recipe is **scale → PCA-50 → UMAP or t-SNE → k-means/Ward**, keeping PCA plots when faithful global distances matter.
