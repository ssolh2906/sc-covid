# Data Report: COVID-19 vs Healthy Blood

## Summary

We downloaded a balanced subset of human peripheral blood single-cell RNA-seq data from CELLxGENE Census (LTS 2025-11-08) for two conditions: healthy donors (`normal`) and COVID-19 patients.

| Metric | Value |
|--------|-------|
| Total cells | 100,000 |
| COVID-19 cells | 50,000 |
| Normal cells | 50,000 |
| Unique cell types | 131 |
| Unique donors | 2,680 (528 COVID, 2153 normal) |
| Genes stored | 3 (marker genes only) |
| Embedding | scVI, 50 dimensions |

## AnnData Structure

```
AnnData: 100,000 cells x 3 genes
├── obs (cell metadata)
│   ├── cell_type    — 131 unique annotated types
│   ├── disease      — "COVID-19" or "normal"
│   ├── assay        — 18 different sequencing assays
│   └── donor_id     — 2,680 unique donors
├── var (gene metadata)
│   ├── feature_id   — Ensembl ID
│   ├── feature_name — CD14, MKI67, IGHG1
│   └── feature_length, nnz, n_measured_obs
├── X (expression matrix)
│   └── sparse CSR, float32, raw counts
└── obsm
    └── scvi — (100000, 50) float32 embedding
```

## Expression Matrix (X) — Sanity Check

The expression matrix contains raw counts for 3 marker genes only. This is intentional — we fetched these for optional visualization, not for computing the UMAP (that uses the scVI embedding).

| Check | Result | Status |
|-------|--------|--------|
| Matrix type | Sparse CSR (float32) | OK |
| Min value | 0.0 | OK (no negatives) |
| Max value | 2,982 (IGHG1) | OK (high-expressing plasma cells) |
| NaN values | None | OK |
| Sparsity | 91.6% zeros | Expected for scRNA-seq |

### Per-gene stats

| Gene | Non-zero cells | % detected | Mean (non-zero) | Max | Interpretation |
|------|---------------|-----------|-----------------|-----|----------------|
| CD14 | 19,367 | 19.4% | 5.19 | 139 | Monocyte marker — detected in ~20% as expected |
| MKI67 | 1,585 | 1.6% | 3.55 | 97 | Proliferation — rare, only in dividing cells |
| IGHG1 | 4,287 | 4.3% | 20.68 | 2,982 | IgG antibody — high in plasmablasts, highly variable |

All three genes behave as expected biologically. IGHG1's high max (2,982) is typical — antibody-secreting cells pump out immunoglobulin transcripts at extreme levels.

## scVI Embedding — Sanity Check

| Check | Result | Status |
|-------|--------|--------|
| Shape | (100000, 50) | OK |
| NaN count | 0 | OK (no missing embeddings) |
| Range | [-6.66, 5.12] | OK (reasonable for scVI latent space) |
| Mean | -0.014 | OK (roughly centered) |
| Std | 0.37 | OK |

The embedding looks healthy — all 100K cells have complete scVI representations. No filtering needed.

## Assay Distribution

Dominated by 10x Genomics assays (as expected for modern blood scRNA-seq):

| Assay | Cells | % |
|-------|-------|---|
| 10x 3' v3 | 35,334 | 35.3% |
| 10x 5' v2 | 21,511 | 21.5% |
| 10x 5' v1 | 19,214 | 19.2% |
| 10x 3' transcription profiling | 7,653 | 7.7% |
| 10x 3' v2 | 6,532 | 6.5% |
| 10x 5' transcription profiling | 6,379 | 6.4% |
| Others (12 assays) | 3,377 | 3.4% |

Multiple assays are present — the scVI embedding was trained to handle batch/assay effects, so this should not dominate the UMAP structure. We'll verify by coloring by assay in the visualization step.

## Cell Type Composition — Key Observations

131 unique cell types is a lot. Most are subtypes of major immune populations. The top 15 types cover 80%+ of cells.

### Notable disease-associated patterns visible in raw counts:

| Cell type | COVID-19 | Normal | Signal |
|-----------|----------|--------|--------|
| B cell | 6,718 | 1,047 | **COVID-enriched** (6.4x) |
| Classical monocyte | 5,560 | 922 | **COVID-enriched** (6x) |
| CD8+ T cell | 6,351 | 1,015 | **COVID-enriched** (6.3x) |
| Mature alpha-beta T cell | 2,900 | 178 | **COVID-enriched** (16x) |
| Naive CD4+ T cell | 1,742 | 8,101 | **Normal-enriched** (4.7x) |
| Central memory CD4+ T cell | 675 | 5,161 | **Normal-enriched** (7.6x) |
| Effector memory CD4+ T cell | 32 | 2,372 | **Normal-enriched** (74x) |
| Effector memory CD8+ T cell | 251 | 2,392 | **Normal-enriched** (9.5x) |

**Interpretation:** COVID-19 samples show expansion of activated/effector immune cells (B cells, monocytes, CD8+ T cells) and depletion of naive/memory T cell compartments. This is consistent with published literature on COVID immune responses — acute infection triggers differentiation of naive cells into effectors, depleting the resting pools.

**Caveat:** Some of these differences may reflect annotation granularity across datasets rather than pure biology. Different studies annotate at different resolutions (e.g., "B cell" vs "naive B cell" vs "memory B cell"). The UMAP will help distinguish true biological shifts from annotation artifacts.

## Data Quality Verdict

| Criterion | Assessment |
|-----------|-----------|
| Balanced conditions | 50K/50K — perfect |
| Embedding completeness | 100% — no NaN |
| Expression data | Raw counts, no negatives, expected sparsity |
| Cell type diversity | Rich (131 types) — may need grouping for plots |
| Donor diversity | High (2,680) — not dominated by single donors |
| Assay mix | Multiple 10x flavors — scVI should handle |

**Verdict: Data is clean and ready for UMAP computation.**

## Files

| File | Description |
|------|-------------|
| `data/covid_vs_healthy_blood.h5ad` | Downloaded AnnData (100K cells) |
| `results/01_download_data.py` | Download script |
| `results/02_data_sanity_check.py` | Sanity check script |
| `results/02_sanity_check_output.txt` | Full sanity check output |
| `results/data_report.md` | This report |

## Next Steps

1. Compute UMAP from scVI embeddings
2. Generate visualizations (cell type, disease, split, proportions, markers)
3. Interpret results
