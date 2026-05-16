# 04 — Scanpy Spatial Basic Analysis Methods

**Tutorial source:** https://scanpy-tutorials.readthedocs.io/en/latest/spatial/basic-analysis.html  
**Platforms:** 10x Visium (mouse brain) + MERFISH (mouse cortex)  
**Purpose:** Foundational spatial transcriptomics workflow in Scanpy

---

## 1. Overview

This tutorial establishes the baseline workflow for spatial transcriptomics using Scanpy's built-in spatial functions. It differs from Tutorials 02 and 03 in that it uses Scanpy's native plotting (`sc.pl.spatial()`) rather than Squidpy's `sq.pl.spatial_scatter()`, and introduces a second spatial platform: MERFISH.

---

## 2. Visium Data — Loading and Preprocessing

### Reading Visium Output

```python
import scanpy as sc

adata = sc.read_visium(
    path='Data/Visium_mouse_brain/',
    count_file='filtered_feature_bc_matrix.h5',
)
adata.var_names_make_unique()
```

`sc.read_visium()` reads:
- The HDF5 count matrix (`filtered_feature_bc_matrix.h5`)
- Tissue positions (`tissue_positions_list.csv`)
- Scale factors (`scalefactors_json.json`)
- High-resolution tissue image (`tissue_hires_image.png`)

Spatial coordinates and scale factors are stored automatically in `adata.obsm['spatial']` and `adata.uns['spatial']`.

### QC Metrics

```python
sc.pp.calculate_qc_metrics(adata, inplace=True)
```

Key QC metrics for Visium:

| Metric | Description |
|--------|-------------|
| `total_counts` | Total UMI counts per spot |
| `n_genes_by_counts` | Number of genes detected per spot |
| `pct_counts_mt` | Percentage of counts from mitochondrial genes |

### Preprocessing Pipeline

```python
sc.pp.filter_genes(adata, min_cells=10)           # remove very rare genes
sc.pp.normalize_total(adata, target_sum=1e4)       # total-count normalise
sc.pp.log1p(adata)                                 # log(x+1) transform
sc.pp.highly_variable_genes(adata, flavor='seurat', n_top_genes=2000)
sc.pp.pca(adata)                                   # PCA on HVGs
sc.pp.neighbors(adata)                             # k-NN graph
sc.tl.umap(adata)                                  # UMAP
sc.tl.leiden(adata)                                # Leiden clustering
```

---

## 3. Spatial Visualisation with Scanpy

### Basic Spatial Plot

```python
sc.pl.spatial(adata, color='leiden')
```

`sc.pl.spatial()` overlays the cluster colour coding on the tissue image using the spatial coordinates stored during loading. This is the Scanpy equivalent of `sq.pl.spatial_scatter()`.

### Spatial Expression Maps

Individual gene expression can be mapped to spatial coordinates:

```python
sc.pl.spatial(adata, color=['Hpca', 'Ttr', 'Mbp'], ncols=3)
```

This reveals the spatial expression domains of known marker genes — for example, `Hpca` (hippocalcin) is enriched in the hippocampus, `Ttr` (transthyretin) in the choroid plexus, and `Mbp` (myelin basic protein) in white matter tracts.

---

## 4. Marker Gene Identification

Differentially expressed marker genes per Leiden cluster were identified:

```python
sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon')
sc.pl.rank_genes_groups(adata, n_genes=10, sharey=False)
```

The Wilcoxon rank-sum test was used as it is non-parametric (no normality assumption) and appropriate for sparse count data after log-normalization.

Top markers per cluster were then mapped spatially to confirm anatomical specificity:

```python
top_markers = [
    sc.get.rank_genes_groups_df(adata, group=str(g))['names'].values[0]
    for g in adata.obs['leiden'].cat.categories
]
sc.pl.spatial(adata, color=top_markers[:6])
```

---

## 5. MERFISH — Platform Background

MERFISH (Multiplexed Error-Robust Fluorescence In Situ Hybridization) is a subcellular-resolution spatial transcriptomics platform developed by the Zhuang lab (Chen et al., 2015). It images RNA molecules directly in tissue sections using sequential rounds of fluorescence hybridisation with error-correcting barcodes.

Key differences from Visium:

| Property | Visium | MERFISH |
|----------|--------|---------|
| Resolution | ~55 µm spots | Single-cell / subcellular |
| Gene panel | Whole transcriptome | Targeted (100–1,000 genes) |
| Capture method | Poly-A capture | Fluorescent in-situ hybridisation |
| Output unit | Spots (multi-cell) | Individual cells |
| Scale | ~5,000 spots | 10,000–1,000,000 cells |

---

## 6. MERFISH Data — Loading and Analysis

```python
adata_merfish = sq.datasets.merfish()
```

The MERFISH mouse cortex dataset contains individual cells with spatial coordinates and cluster annotations representing cortical cell types.

### Preprocessing

```python
sc.pp.normalize_total(adata_merfish, target_sum=1e4)
sc.pp.log1p(adata_merfish)
sc.pp.pca(adata_merfish)
sc.pp.neighbors(adata_merfish)
sc.tl.umap(adata_merfish)
```

### Spatial Visualisation

```python
sq.pl.spatial_scatter(
    adata_merfish,
    color='Cell_class',
    size=5,
)
```

The spatial map reveals cortical layer organisation: excitatory neuron subtypes are arranged in laminar patterns (L2/3, L4, L5, L6), inhibitory neurons are distributed throughout all layers, and non-neuronal cells (astrocytes, oligodendrocytes, microglia) show their own spatial patterns.

---

## 7. Cross-Platform Comparison: Visium vs MERFISH

| Analytical aspect | Visium | MERFISH |
|------------------|--------|---------|
| Unit of observation | Spot (mixed cell types) | Individual cell |
| Spatial resolution of clusters | Region-level (~55 µm) | Cell-level (~10 µm) |
| Gene coverage | Whole transcriptome | ~300 genes (panel) |
| Spatial statistics resolution | Spot-to-spot distances | Cell-to-cell distances |
| Best for | Discovery, whole transcriptome | Fine-resolution spatial mapping |

---

## Key Parameters Summary

| Step | Parameter | Value | Rationale |
|------|-----------|-------|-----------|
| Gene filter | `min_cells` | 10 | Remove very rare genes |
| Normalisation | `target_sum` | 10,000 | Standard total-count normalisation |
| HVG selection | `n_top_genes` | 2,000 | Standard whole-transcriptome HVG count |
| HVG flavour | `seurat` | — | Appropriate for log-normalized data |
| DE test | `wilcoxon` | — | Non-parametric, robust for sparse data |

---

## References

- Wolf, F.A. et al. (2018). Scanpy: large-scale single-cell gene expression data analysis. *Genome Biology*, 19, 15.
- Chen, K.H. et al. (2015). Spatially resolved, highly multiplexed RNA profiling in single cells. *Science*, 348, aaa6090.
- Palla, G. et al. (2022). Squidpy: a scalable framework for spatial omics analysis. *Nature Methods*, 19, 171–178.
- 10x Genomics Visium documentation: https://www.10xgenomics.com/spatial-transcriptomics
