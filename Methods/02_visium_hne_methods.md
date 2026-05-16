# 02 — Visium H&E Analysis Methods

**Tutorial source:** https://squidpy.readthedocs.io/en/stable/notebooks/tutorials/tutorial_visium_hne.html  
**Platform:** 10x Visium  
**Dataset:** Mouse Brain — coronal section (H&E stained)  
**Spots:** 2,688 | **Genes:** ~32,000

---

## 1. Platform Background

### What is Visium?

10x Visium is a spot-based spatial transcriptomics platform. The tissue is placed on a slide containing ~5,000 spatially barcoded capture spots arranged in a hexagonal grid. Each spot is ~55 µm in diameter and captures poly-adenylated RNA from the cells physically located above it. Because a single spot typically contains 1–10 cells (depending on tissue density), Visium provides spatial gene expression at the spot level rather than the single-cell level.

Alongside the gene expression capture, a high-resolution tissue image (brightfield H&E or fluorescence) is captured and registered to the spot coordinates. This image provides complementary morphological information.

### AnnData and ImageContainer

Squidpy uses two data structures for Visium:
- **AnnData** (`adata`): Spots × genes matrix with spatial coordinates stored in `adata.obsm['spatial']`
- **ImageContainer** (`img`): Multi-resolution tissue image with lazy loading support

```python
import squidpy as sq

adata = sq.datasets.visium_hne_adata()   # pre-processed AnnData
img   = sq.datasets.visium_hne_image()   # ImageContainer
```

---

## 2. Spatial Visualisation of Pre-annotated Clusters

The dataset includes 14 pre-annotated brain regions (cluster labels in `adata.obs['cluster']`). These were visualised overlaid on the tissue H&E image:

```python
sq.pl.spatial_scatter(
    adata,
    color='cluster',
    img=True,
    img_alpha=0.5,
)
```

This immediately reveals the spatial organisation of brain regions — hippocampus, cortex, corpus callosum, and so on occupy distinct anatomical positions.

---

## 3. Image Feature Extraction

### Rationale

The H&E image contains morphological information about each spot — texture, colour intensity, and cell density — that is not captured in the gene expression matrix. Squidpy can compute quantitative image features for each spot from the local image patch underneath it.

### Feature Types

```python
sq.im.calculate_image_features(
    adata,
    img,
    features="summary",       # mean, std, percentiles of pixel intensities
    key_added="img_features",
)
```

Multiple feature types are available:

| Feature type | Description |
|-------------|-------------|
| `summary` | Mean, std, percentiles of pixel intensities per channel |
| `texture` | GLCM texture features (contrast, correlation, homogeneity) |
| `histogram` | Pixel intensity histogram bins |
| `segmentation` | Cell count and morphology metrics (requires segmentation) |

### Multi-scale Features

Image features were computed at multiple image scales to capture structure at different spatial resolutions:

```python
sq.im.calculate_image_features(
    adata, img,
    features="summary",
    scale=1.0,
    key_added="img_features_1.0",
)
sq.im.calculate_image_features(
    adata, img,
    features="summary",
    scale=0.5,
    key_added="img_features_0.5",
)
```

---

## 4. Image-Based Clustering

Spots were clustered using only the image features (no gene expression), to test whether tissue morphology alone can recapitulate gene expression-based cluster assignments:

```python
import scanpy as sc

sc.pp.neighbors(adata, use_rep="img_features")
sc.tl.leiden(adata, key_added="image_leiden")
sq.pl.spatial_scatter(adata, color="image_leiden")
```

The degree of agreement between `image_leiden` and the gene-expression-based `cluster` annotation reflects how much biological signal the image carries.

---

## 5. Combining Gene Expression and Image Features

To leverage both data modalities simultaneously, the gene expression PCA embedding and the image feature matrix were concatenated:

```python
import numpy as np

adata.obsm["X_combined"] = np.concatenate(
    [adata.obsm["X_pca"], adata.obsm["img_features"]], axis=1
)
sc.pp.neighbors(adata, use_rep="X_combined")
sc.tl.leiden(adata, key_added="combined_leiden")
```

---

## 6. Spatial Graph Construction

A hexagonal grid spatial graph was constructed to reflect the Visium spot layout:

```python
sq.gr.spatial_neighbors(adata, coord_type='grid', n_rings=1)
```

`coord_type='grid'` uses the known hexagonal grid structure of the Visium slide. `n_rings=1` connects each spot to its 6 immediate hexagonal neighbors. This is the appropriate graph for Visium data (as opposed to the Delaunay graph used for Xenium).

---

## 7. Neighborhood Enrichment

```python
sq.gr.nhood_enrichment(adata, cluster_key='cluster')
sq.pl.nhood_enrichment(adata, cluster_key='cluster', method='ward')
```

The enrichment matrix reveals which brain regions are spatially adjacent to each other — for example, the hippocampus CA1 and CA3 regions are strongly co-enriched, while deep white matter tracts avoid gray matter regions.

---

## 8. Co-occurrence Score

```python
sq.gr.co_occurrence(adata, cluster_key='cluster')
sq.pl.co_occurrence(adata, cluster_key='cluster', clusters='Hippocampus')
```

The distance-dependent co-occurrence scores show how quickly the spatial enrichment of neighboring clusters decays with increasing distance — compact structures (e.g., the hippocampus) show sharper co-occurrence peaks than diffuse structures.

---

## 9. Ripley's L Statistic

Ripley's L is a summary statistic of the spatial point process for a given cell population. It measures whether cells of a given type are clustered, randomly distributed, or regularly spaced at each spatial scale (distance r):

- L(r) > r: clustered
- L(r) ≈ r: random (complete spatial randomness)
- L(r) < r: regular/dispersed

```python
sq.gr.ripley(adata, cluster_key='cluster', mode='L')
sq.pl.ripley(adata, cluster_key='cluster', mode='L')
```

---

## 10. Spatial Autocorrelation — Moran's I

```python
sq.gr.spatial_autocorr(adata, mode='moran')
```

Genes with the highest Moran's I values are the most spatially variable — their expression is strongly patterned by anatomical region rather than randomly distributed across spots.

---

## Key Parameters Summary

| Step | Parameter | Value | Rationale |
|------|-----------|-------|-----------|
| Spatial graph | `coord_type` | `grid` | Reflects hexagonal Visium layout |
| Spatial graph | `n_rings` | 1 | 6 immediate neighbors per spot |
| Image features | `features` | `summary` | Intensity summary statistics |
| Image features | `scale` | 1.0, 0.5 | Multi-scale feature extraction |
| Clustering | Leiden | default resolution | Applied to both gene expr and image embeddings |

---

## References

- Palla, G. et al. (2022). Squidpy: a scalable framework for spatial omics analysis. *Nature Methods*, 19, 171–178.
- Ripley, B.D. (1976). The second-order analysis of stationary point processes. *Journal of Applied Probability*, 13, 255–266.
- 10x Genomics Visium documentation: https://www.10xgenomics.com/spatial-transcriptomics
