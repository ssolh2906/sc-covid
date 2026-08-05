# CELLxGENE Census — Research Notes

## What Is It?

CELLxGENE Census is the largest publicly available aggregation of standardized single-cell RNA-seq data, hosted on AWS S3 by the Chan Zuckerberg Initiative. It provides a query API (Python and R) built on TileDB-SOMA that lets you slice data by cell metadata without downloading the entire corpus.

- **License:** CC-BY 4.0
- **Current stable release:** 2025-11-08 (LTS, available for 5+ years)
- **Updates:** Weekly builds (latest) + LTS every 6 months
- **Source:** https://chanzuckerberg.github.io/cellxgene-census/

## Scale

| Species | Total cells | Unique cells | Datasets |
|---------|-------------|--------------|----------|
| Homo sapiens | 162,025,130 | 99,633,637 | 1845 |
| Mus musculus | 46,299,127 | 21,029,771 | — |
| Macaca mulatta | 7,010,229 | 2,929,014 | — |
| Callithrix jacchus | 2,275,451 | 1,712,738 | — |
| Pan troglodytes | 158,099 | 158,099 | — |

## Data Structure (SOMA Schema)

```
census
├── census_info/
│   ├── summary          (build date, total cells)
│   ├── datasets         (table of all source datasets)
│   └── summary_cell_counts
└── census_data/
    └── homo_sapiens/
        ├── obs          (cell metadata DataFrame)
        └── ms["RNA"]
            ├── X["raw"]        (count matrix, cells × genes)
            ├── X["normalized"] (library-size normalized)
            └── var             (gene metadata DataFrame)
```

## Cell Metadata (obs columns)

| Column | Description | Example values |
|--------|-------------|----------------|
| cell_type | Annotated cell type | "B cell", "T cell", "neuron" |
| tissue | Specific tissue | "lung", "peripheral blood" |
| tissue_general | Broad tissue grouping | "blood", "brain", "lung" |
| disease | Disease state | "normal", "COVID-19" |
| assay | Sequencing technology | "10x 3' v3", "Smart-seq2" |
| donor_id | Donor identifier | — |
| sex | Donor sex | "male", "female", "unknown" |
| development_stage | Developmental stage | "adult", "newborn" |
| is_primary_data | Deduplication flag | True/False |
| dataset_id | Source dataset UUID | — |
| suspension_type | Cell or nucleus | "cell", "nucleus" |

**Important:** Always filter `is_primary_data == True` to avoid counting duplicate cells across datasets.

## Gene Metadata (var columns)

- `feature_id` — Ensembl gene ID (unique)
- `feature_name` — Gene symbol (not necessarily unique in schema v2.4.0)
- `feature_length` — Gene length

## Pre-computed Embeddings (2025-11-08 LTS)

| Method | Human | Mouse |
|--------|-------|-------|
| scVI | ✓ | ✓ |
| TranscriptFormer (tf-sapiens) | ✓ | — |
| TranscriptFormer (tf-exemplar) | ✓ | ✓ |

Embeddings can be fetched directly via `obs_embeddings` parameter in `get_anndata()`.

## Python API — Key Functions

```python
import cellxgene_census

# Open the census
census = cellxgene_census.open_soma(census_version="stable")

# Fetch AnnData slice with metadata filters
adata = cellxgene_census.get_anndata(
    census=census,
    organism="Homo sapiens",
    obs_value_filter="tissue_general == 'blood' and is_primary_data == True",
    obs_column_names=["cell_type", "disease", "assay", "donor_id"],
    obs_embeddings=["scvi"],  # fetch pre-computed embeddings
)

# Fetch cell metadata only
obs_df = cellxgene_census.get_obs(census, "homo_sapiens",
    value_filter="tissue_general == 'blood' and is_primary_data == True",
    column_names=["cell_type", "soma_joinid"]
)

census.close()
```

## Two Paths to UMAP

### Path A: From raw counts (traditional)
1. Fetch raw count matrix via `get_anndata()`
2. Normalize + log-transform
3. Select highly variable genes
4. PCA (50 components)
5. Compute neighbor graph (from PCA)
6. UMAP

**Pros:** Full control, can try different normalization/HVG strategies.
**Cons:** Slower, memory-intensive for large slices. Need to subset to ~50-150K cells for reasonable compute time.

### Path B: From pre-computed embeddings (fast)
1. Fetch embeddings (scVI or TranscriptFormer) via `obs_embeddings` parameter
2. Compute neighbor graph directly from embedding
3. UMAP

**Pros:** Much faster, no normalization/HVG/PCA needed. Embeddings already handle batch correction (especially scVI).
**Cons:** Less control over upstream processing. Black-box representation.

## Plan for Our PBMC UMAP Project

### Goal
Produce a UMAP visualization of human blood cells (PBMCs) colored by cell type, within ~1 hour.

### Approach: Path B (embeddings)

1. **Query Census** for blood cells:
   - `tissue_general == 'blood'`
   - `is_primary_data == True`
   - `disease == 'normal'` (healthy donors only, cleaner visualization)
   - Subset to ~50K–100K cells (random sample if total is too large)

2. **Fetch scVI embeddings** — these already integrate across batches/datasets

3. **Compute UMAP** with Scanpy:
   - `sc.pp.neighbors(adata, use_rep="scvi")` — build kNN graph from embedding
   - `sc.tl.umap(adata)` — compute 2D projection

4. **Visualize**:
   - Color by `cell_type` — see immune cell populations
   - Optionally color by `assay` or `donor_id` to check batch mixing

### Expected Cell Types in Blood
- T cells (CD4+, CD8+, regulatory, gamma-delta)
- B cells (naive, memory, plasma)
- NK cells
- Monocytes (classical, non-classical)
- Dendritic cells
- Platelets
- Hematopoietic stem cells
- Erythrocytes / erythroid progenitors

### Estimated Timeline
- Fetch data from Census: ~5–10 min (network dependent)
- Compute neighbors + UMAP: ~2–5 min for 50K cells
- Plotting: seconds
- Total: well under 1 hour

### Possible Extensions (if time allows)
- Leiden clustering and comparison with annotated cell types
- Differential expression between cell types
- Compare scVI vs TranscriptFormer embeddings
- Subset to a specific cell lineage and re-run UMAP for finer resolution

## References

- CELLxGENE Census docs: https://chanzuckerberg.github.io/cellxgene-census/
- AWS Registry: https://registry.opendata.aws/biohub-cellxgene-census/
- Embedding exploration tutorial: https://chanzuckerberg.github.io/cellxgene-census/notebooks/analysis_demo/comp_bio_embedding_exploration.html
- Query tutorial: https://chanzuckerberg.github.io/cellxgene-census/notebooks/api_demo/census_query_extract.html
