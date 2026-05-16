# Discussion

## Overview

This repository covers four spatial transcriptomics tutorials spanning three platforms (Xenium, Visium H&E, Visium Fluorescence) and one foundational Scanpy spatial workflow. Together, they demonstrate how spatial context fundamentally changes the interpretation of single-cell gene expression data — clusters that appear similar in UMAP space can occupy completely different anatomical regions, and cells that appear spatially adjacent can show strong co-localization signals that reflect known biology.

---

## Tutorial 01 — Xenium (Human Lung Cancer)

The Xenium platform represents the highest-resolution spatial transcriptomics technology covered in this repository, capturing individual transcript locations within cells at subcellular resolution. The dataset (161,000 cells × 480 genes) is orders of magnitude larger than typical Visium datasets, and the SpatialData/Zarr storage format is essential for handling data at this scale efficiently.

The QC step for Xenium differs from standard scRNA-seq in that the "gene panel" is targeted (480 curated genes) rather than transcriptome-wide. This means the number of genes per cell is bounded by the panel size, and quality is better assessed through transcript count and cell area metrics than through gene count thresholds.

The spatial statistics (neighborhood enrichment, co-occurrence) revealed the tissue architecture of the lung cancer sample — tumor cells clustered together and showed distinct co-localization patterns with immune cell populations in the tumor microenvironment. Moran's I identified genes whose expression is spatially non-random, highlighting potential spatial communication signals between adjacent cell populations.

---

## Tutorial 02 — Visium H&E (Mouse Brain)

The most analytically rich of the four tutorials. A key finding was that **image features extracted from the H&E tissue image alone partially recapitulate gene expression-based cluster assignments**. This is biologically meaningful — different brain regions have distinct cellular morphologies that are visible in H&E staining, and the image captures some of the same biological signal as the gene expression matrix.

The spatial graph analysis confirmed known neuroanatomical relationships:

- **Neighborhood enrichment** showed that Hippocampus spots preferentially neighbor other Hippocampus spots rather than distant cortical regions, consistent with the compact, well-defined anatomy of the hippocampus
- **Ripley's L statistic** confirmed spatial clustering of specific cell populations beyond what would be expected from random distribution
- **Moran's I** identified the most spatially variable genes — genes with the highest spatial autocorrelation — which represent candidates for spatially regulated expression programs

The combination of gene expression and image features is a powerful analytical direction: morphological features are cheap to compute from existing tissue images, while gene expression is more expensive. Using both together can increase the biological signal available for downstream analysis.

---

## Tutorial 03 — Visium Fluorescence (Mouse Brain)

This tutorial demonstrated Squidpy's image processing pipeline for fluorescence microscopy data, which differs fundamentally from H&E in that it carries quantitative intensity information rather than morphological staining.

The segmentation pipeline (Gaussian smoothing → thresholding → watershed) successfully separated individual cells within each Visium spot, enabling cell-level features to be extracted and aggregated per spot. The cell count per spot varied substantially across brain regions — dense cellular regions (cortex, hippocampus) showed higher cell counts per spot than cell-sparse regions (white matter tracts), and this signal was captured by the segmentation features.

The comparison between image-feature-based clustering and gene expression-based clustering showed partial but imperfect agreement, consistent with the results in Tutorial 02. The fluorescence intensity features capture different information than H&E morphology features, and the degree of overlap with gene expression clusters depends on how much the fluorescence signal correlates with cell type identity.

---

## Tutorial 04 — Scanpy Spatial (Visium + MERFISH)

This tutorial established the foundational workflow for spatial transcriptomics in Scanpy. The key conceptual addition over standard scRNA-seq is the use of `sc.pl.spatial()` / `sq.pl.spatial_scatter()` to overlay expression values and cluster annotations directly on the tissue image — this immediately reveals spatial patterns that are invisible in UMAP.

The **MERFISH mouse cortex** example illustrated how subcellular-resolution spatial data differs from spot-based Visium:
- Individual cells rather than spots are the unit of observation
- Cell type boundaries are sharper in spatial maps
- Spatial statistics have higher resolution and can detect finer-scale organization

The cortical layer organization was clearly visible in the MERFISH data — excitatory neuron subtypes occupying distinct cortical layers, inhibitory neurons interspersed throughout, and non-neuronal cells (astrocytes, oligodendrocytes) following their own spatial distributions.

---

## Cross-Tutorial Comparison

| Aspect | Xenium | Visium H&E | Visium Fluo | Scanpy Spatial |
|--------|--------|------------|-------------|----------------|
| Resolution | Subcellular | ~55 µm spots | ~55 µm spots | Spot / subcellular |
| Gene panel | Targeted (480) | Whole transcriptome | Whole transcriptome | Whole transcriptome |
| Image data | Morphology image | H&E image | Fluorescence image | H&E image |
| Scale | 161,000 cells | 2,688 spots | Cropped region | 2,688 spots |
| Key strength | Cell resolution, large scale | Image + expression integration | Segmentation-based features | Foundational workflow |

---

## Key Biological Findings

1. **Spatial organization is not random.** In all four datasets, spatial statistics confirmed that cell types / clusters are non-randomly distributed — they are organized according to anatomical structure or functional relationships.

2. **Tissue image features carry biological signal.** In both Visium tutorials, image features computed from the tissue image partially recapitulated gene expression-based cluster assignments, demonstrating that morphological information is complementary to transcriptomic data.

3. **Co-localization reflects biology.** Neighborhood enrichment consistently identified cell type pairs that are known to interact biologically — tumor-immune co-localization in lung cancer, region-specific neuron types in the mouse brain.

4. **Platform resolution affects analytical resolution.** Xenium and MERFISH data, with subcellular resolution, revealed cell-level spatial organization patterns that are blurred in spot-based Visium data. Both levels of resolution are informative and complementary.

---

## Limitations

- **Xenium dataset size:** At 161,000 cells, the Xenium analysis is computationally demanding. The full analysis including all spatial statistics may require significant memory (>64 GB RAM) and compute time.
- **Targeted gene panels:** Xenium and MERFISH use targeted gene panels, which limits discovery of novel biology to genes included in the panel.
- **Visium spot size:** At ~55 µm diameter, each Visium spot contains multiple cells (typically 1–10 cells depending on tissue type). Gene expression per spot therefore reflects a mixture of cell types rather than a single cell.
- **Pre-annotated clusters:** Tutorials 02, 03, and 04 use pre-annotated cluster labels. In a real analysis, cluster annotation would require careful marker gene review and potentially comparison against reference atlases.
