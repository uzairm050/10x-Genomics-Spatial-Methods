# 03 — Visium Fluorescence Analysis Methods

**Tutorial source:** https://squidpy.readthedocs.io/en/stable/notebooks/tutorials/tutorial_visium_fluo.html  
**Platform:** 10x Visium  
**Dataset:** Mouse Brain — coronal section crop (fluorescence stained)  
**Notes:** Cropped region; demonstrates Squidpy image segmentation pipeline

---

## 1. Platform and Imaging Background

### Fluorescence vs H&E

The fluorescence imaging modality differs fundamentally from H&E in what it measures:

| Property | H&E | Fluorescence |
|----------|-----|-------------|
| Signal type | Qualitative morphological staining | Quantitative intensity per channel |
| Channels | Hematoxylin (nuclei) + Eosin (cytoplasm) | Typically DAPI (nuclei) + channel-specific markers |
| Information | Tissue architecture, cell morphology | Quantitative protein/marker levels |
| Segmentation difficulty | Harder (color-based) | Easier (DAPI channel = bright nuclei) |

The fluorescence image makes cell nuclei bright and well-separated, which enables more reliable automated segmentation compared to H&E.

### Data Loading

```python
import squidpy as sq

adata = sq.datasets.visium_fluo_adata_crop()   # pre-processed AnnData (cropped region)
img   = sq.datasets.visium_fluo_image_crop()   # ImageContainer with fluorescence image
```

The cropped region is used because image processing (segmentation + feature extraction) is computationally intensive; the crop reduces runtime while demonstrating the full pipeline.

---

## 2. Spatial Visualisation

Cluster annotations from the full-section analysis (14 brain regions) were visualised on the fluorescence image crop:

```python
sq.pl.spatial_scatter(
    adata,
    color='cluster',
    img=True,
    img_alpha=0.5,
)
```

---

## 3. Image Preprocessing — Gaussian Smoothing

Before segmentation, the DAPI (nuclear) channel was smoothed using a Gaussian filter to reduce high-frequency noise:

```python
sq.im.process(img, layer='image', method='smooth', sigma=4)
```

**Rationale:** Cell nuclei in DAPI images often show salt-and-pepper noise at the pixel level. Gaussian smoothing (σ=4) blurs this noise while preserving the coarser nuclear boundaries needed for segmentation. Too little smoothing → noisy segments; too much → merged nuclei.

---

## 4. Image Segmentation

### Method: Thresholding + Watershed

Segmentation was performed using Squidpy's built-in segmentation pipeline:

```python
sq.im.segment(
    img,
    layer='image_smooth',
    method='watershed',
    channel=0,       # DAPI channel
    thresh=0.36,     # intensity threshold for foreground/background
)
```

The segmentation pipeline applies:
1. **Intensity thresholding:** Pixels above `thresh` are classified as foreground (nuclei)
2. **Distance transform:** Each foreground pixel is assigned its distance to the nearest background pixel
3. **Watershed:** Treats the distance transform as a topographic surface and "floods" it from local maxima (cell centres) to segment touching nuclei

The output is a label image where each unique integer value corresponds to one segmented cell.

### Visualisation of Segmentation

```python
sq.pl.spatial_segment(
    adata,
    seg_cell_id='cell_id',
    color='cluster',
    seg_outline=True,
)
```

---

## 5. Segmentation Feature Extraction

After segmentation, per-spot features were computed from the segmented cells within each Visium spot:

```python
sq.im.calculate_image_features(
    adata,
    img,
    layer='image',
    features='segmentation',
    key_added='segmentation_features',
    features_kwargs={
        'segmentation': {
            'label_layer': 'segmented_watershed',
            'props': ['label', 'area', 'mean_intensity'],
        }
    }
)
```

The extracted segmentation features per spot include:

| Feature | Description |
|---------|-------------|
| `cell_count` | Number of cells (nuclei) segmented per spot |
| `mean_area` | Mean nucleus area across cells in the spot |
| `mean_intensity` | Mean fluorescence intensity per nucleus |

These features capture cell density (cell count), nuclear size (area), and marker expression level (intensity) — all biologically interpretable.

---

## 6. Multi-scale Summary Feature Extraction

In addition to segmentation features, multi-scale summary features were also computed to capture image texture:

```python
sq.im.calculate_image_features(
    adata, img,
    features='summary',
    scale=1.0,
    key_added='summary_features_1.0',
)
sq.im.calculate_image_features(
    adata, img,
    features='summary',
    scale=0.5,
    key_added='summary_features_0.5',
)
```

---

## 7. Image-based Clustering

Spots were clustered using only the image/segmentation features:

```python
import numpy as np
import scanpy as sc

# Combine segmentation and summary features
adata.obsm['X_img'] = np.concatenate([
    adata.obsm['segmentation_features'],
    adata.obsm['summary_features_1.0'],
], axis=1)

sc.pp.neighbors(adata, use_rep='X_img')
sc.tl.leiden(adata, key_added='image_leiden')
sq.pl.spatial_scatter(adata, color='image_leiden')
```

---

## 8. Correlation with Gene Expression Clusters

The agreement between image-feature clusters (`image_leiden`) and gene expression clusters (`cluster`) was assessed using a confusion matrix:

```python
import pandas as pd

ct = pd.crosstab(
    adata.obs['cluster'],
    adata.obs['image_leiden'],
    normalize='index'
)
```

Partial but imperfect agreement is expected — fluorescence intensity features capture some of the same biology as gene expression (cell density, nuclear morphology) but miss transcriptomic-level distinctions.

---

## Key Parameters Summary

| Step | Parameter | Value | Rationale |
|------|-----------|-------|-----------|
| Smoothing | `sigma` | 4 | Noise removal preserving nuclear boundaries |
| Segmentation | `thresh` | 0.36 | Foreground/background intensity cutoff |
| Segmentation | `method` | `watershed` | Handles touching/overlapping nuclei |
| Features | `props` | label, area, mean_intensity | Cell count, size, intensity per spot |

---

## References

- Palla, G. et al. (2022). Squidpy: a scalable framework for spatial omics analysis. *Nature Methods*, 19, 171–178.
- Vincent, L. & Soille, P. (1991). Watersheds in digital spaces. *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 13, 583–598.
- 10x Genomics Visium documentation: https://www.10xgenomics.com/spatial-transcriptomics
