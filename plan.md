# Plan: COVID-19 vs Healthy Blood — UMAP Analysis

## Objective

Visualize how COVID-19 reshapes the immune cell landscape in peripheral blood compared to healthy donors, using pre-computed scVI embeddings from CELLxGENE Census.

**Success criteria:** A UMAP where you can clearly see immune populations, and visually identify which populations shift between healthy and COVID-19.

## Data Source

- CELLxGENE Census (stable LTS 2025-11-08)
- Organism: Homo sapiens
- Tissue: `tissue_general == 'blood'`
- Conditions: `disease == 'normal'` vs `disease == 'COVID-19'`
- Deduplication: `is_primary_data == True`
- Embeddings: `scvi`

**Schema note (v2.4.0):** The `disease` field can now contain multiple values separated by `' || '`. A filter like `disease == 'COVID-19'` will match exact single-value entries. Cells with compound disease labels (e.g., `'COVID-19 || diabetes mellitus'`) will NOT match. This is acceptable for a first pass — we get a cleaner comparison with unambiguous disease states.

## File Structure

```
scrnaseq/
├── research.md          (background research — done)
├── plan.md              (this file)
├── covid_vs_healthy.py  (analysis script)
└── figures/
    ├── umap_celltype.png
    ├── umap_disease.png
    ├── umap_split.png
    ├── celltype_proportions.png
    └── umap_markers.png (optional)
```

## Steps

### Step 1: Explore metadata (sanity check)

Query cell metadata only (no expression data) to check:
- Total cell count per condition (normal vs COVID-19)
- Cell type breakdown per condition
- Assay distribution (are both conditions measured with similar technologies?)
- Number of unique donors per condition

**Decision gate:** If COVID-19 blood cells < 5,000 → consider broadening to `tissue_general in ['blood', 'immune system']` or accept smaller sample.

### Step 2: Fetch data with embeddings

Two-phase fetch for reliability:

**Phase 2a:** Get soma_joinids matching our filter.

**Phase 2b:** If total > 100K cells, subsample:
- Take ALL cells from the smaller condition (likely COVID)
- Random-sample the larger condition to match that count (balanced)
- Cap at 50K per condition max (100K total) for UMAP clarity
- Keep it simple — random sampling is fine for a first analysis. Donor stratification is a refinement for later if one donor appears to dominate.

**Phase 2c:** Fetch AnnData with:
- `obs_embeddings=["scvi"]` — pre-computed embeddings
- `obs_column_names=["cell_type", "disease", "assay", "donor_id"]`
- `var_value_filter` for 3 marker genes: `feature_name in ['MKI67', 'IGHG1', 'CD14']` (cheap to include upfront)

**Post-fetch:** Remove cells where scVI embedding is all NaN (some cells may lack embeddings).

### Step 3: Compute UMAP

```python
sc.pp.neighbors(adata, use_rep="scvi", n_neighbors=15, metric="euclidean")
sc.tl.umap(adata, min_dist=0.3)
```

No PCA needed — scVI embeddings are already low-dimensional (~128 dims).

### Step 4: Visualize

**Plot 1 — Cell type landscape**
Single UMAP, colored by `cell_type`. If >15 unique types, group rare ones (<1% of cells) as "Other" so the legend is readable.

**Plot 2 — Disease overlay**
Same UMAP, colored by `disease`. Shows where COVID cells concentrate.

**Plot 3 — Split view**
Two panels sharing the same UMAP coordinates. Left = healthy only, Right = COVID only. Makes density differences obvious (e.g., plasmablast cluster appears only in COVID panel).

**Plot 4 — Cell type proportions**
Grouped bar chart: x-axis = cell type, y-axis = proportion within condition, grouped by disease. Quantifies what the eye sees in the UMAP.

**Plot 5 (stretch) — Marker genes**
UMAP colored by expression of MKI67, IGHG1, CD14. Since we only fetch 3 genes, standard library-size normalization doesn't apply. Just use `log1p(raw counts)` — relative differences between cells are what matter for visualization.

### Step 5: Save and summarize

- Save all figures to `figures/` directory
- Print summary statistics to console (cell counts, top shifted cell types)

## Expected Biological Signal

| Cell type | Expected in COVID |
|-----------|-------------------|
| Plasmablasts | Expanded (antibody production) |
| Proliferating T cells | Expanded (immune activation) |
| Classical monocytes | Shifted toward inflammatory state |
| NK cells | May be depleted in severe COVID |
| Naive B cells | May decrease (differentiating into plasmablasts) |

If we see these patterns, the analysis worked. If everything overlaps perfectly with no differences — something is wrong (likely a data/filter issue).

## Estimated Time

| Step | Time |
|------|------|
| Metadata exploration | 2–3 min |
| Data fetch + subsample | 5–10 min |
| Neighbors + UMAP | 2–5 min |
| Plotting | <1 min |
| **Total** | **~15–20 min** |

## Risks & Mitigations

| Risk | Likelihood | Mitigation |
|------|-----------|-----------|
| COVID blood cells too few | Low (COVID is well-represented in Census) | Check in Step 1; broaden tissue filter if needed |
| scVI embeddings missing for some cells | Medium | Filter NaN rows post-fetch; warn if >10% dropped |
| Batch/assay dominates UMAP structure | Low (scVI is trained for batch integration) | Add a diagnostic plot coloring by `assay`; if clustering by assay, note as limitation |
| Too many cell types for readable legend | Medium | Group rare types as "Other" |
| Memory issues | Low at 100K cells | Subsample before fetch, not after |
| Network timeout during Census query | Low | Use soma_joinid pre-fetch approach; retry with smaller batch |
| `disease` filter misses compound labels | Accepted | We want clean single-disease cells anyway |

## Fallback: Path A (from raw counts)

If scVI embeddings are unavailable or mostly NaN for our subset:
1. Fetch raw counts (all genes)
2. `sc.pp.normalize_total()` + `sc.pp.log1p()`
3. `sc.pp.highly_variable_genes(n_top_genes=2000)`
4. `sc.tl.pca(n_comps=50)`
5. `sc.pp.neighbors()` + `sc.tl.umap()`

This adds ~5–10 min of compute but always works.

## Critique Log

**v1 issues identified and fixed in v2:**
1. Disease filter edge case with `' || '` delimiters — documented as accepted limitation
2. Subsampling strategy was vague — now simplified to "match smaller group"
3. Missing NaN embedding handling — added post-fetch filter step
4. Marker gene fetch was an afterthought — now included in initial query
5. No file structure defined — added
6. "Publication-quality" was overambitious — reframed as clear/interpretable
7. No fallback path — added Path A

**v2 issues identified and fixed in v3:**
8. Marker gene normalization with 3 genes doesn't make sense — use log1p(raw) instead
9. var_value_filter syntax not specified — clarified as `feature_name in [...]`
10. Donor stratification over-complicated for a 1-hour exercise — simplified to random match
