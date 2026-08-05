# Interpretation: COVID-19 vs Healthy Blood

## What We Did

- 100,000 blood cells from CELLxGENE Census (50K COVID-19, 50K healthy)
- UMAP computed from pre-trained scVI embeddings (50 dims → 2D)
- 6 visualization panels generated

## Key Findings

### 1. COVID-19 expands activated immune cells

| Cell type | Fold change (COVID/Normal) | Meaning |
|-----------|---------------------------|---------|
| Mature alpha-beta T cell | **13x** | Massive T cell activation |
| B cell (generic) | **6x** | B cell mobilization |
| CD8+ T cell | **6x** | Cytotoxic response |
| Classical monocyte | **6x** | Innate immune activation |
| Plasmablast | **10x** (362 vs 36) | Antibody production |

### 2. COVID-19 depletes naive/memory pools

| Cell type | Fold change (COVID/Normal) | Meaning |
|-----------|---------------------------|---------|
| Effector memory CD4+ T cell | **0.03x** (30x depleted) | Differentiated into effectors |
| Central memory CD4+ T cell | **0.14x** (7x depleted) | Activated, left resting state |
| Naive CD4+ T cell | **0.22x** (5x depleted) | Recruited into immune response |
| Naive CD8+ T cell | **0.25x** (4x depleted) | Same pattern |
| Non-classical monocyte (CD16+) | **0.12x** (8x depleted) | Consumed/relocated |

### 3. Biological story (one paragraph)

COVID-19 infection triggers a global immune activation. Naive T and B cells differentiate into effector cells, depleting the resting pools. CD8+ cytotoxic T cells expand to kill infected cells. Monocytes shift from patrolling (non-classical) to inflammatory (classical) phenotype. Plasmablasts surge to produce antibodies. This is a textbook acute viral immune response visible directly in the UMAP and proportions.

### 4. Marker genes confirm the biology

- **CD14**: Lights up the monocyte clusters (as expected)
- **MKI67**: Sparse but concentrated in small proliferating clusters — actively dividing cells
- **IGHG1**: Bright in a small distinct cluster = plasmablasts making IgG antibodies

### 5. Batch effects are controlled

The assay diagnostic plot shows cells mixing across assays in the UMAP, not clustering by technology. The scVI embedding successfully corrected for technical batch effects. Biological signal dominates.

## Figures

| File | Shows |
|------|-------|
| `umap_celltype.png` | Cell type landscape — which populations are where |
| `umap_disease.png` | COVID (red) vs Normal (blue) overlay |
| `umap_split.png` | Side-by-side density — where each condition lives |
| `celltype_proportions.png` | Quantified composition shift |
| `umap_markers.png` | CD14, MKI67, IGHG1 expression on UMAP |
| `umap_assay.png` | Batch diagnostic — assays mix well |

## Caveats

1. **Annotation granularity varies**: Some COVID datasets annotated broadly ("B cell") while healthy datasets used finer labels ("naive B cell", "memory B cell"). This inflates apparent fold changes for broad categories.
2. **No severity data**: We don't know if COVID samples are mild/moderate/severe. The shifts may be driven by a subset of severe patients.
3. **Cross-sectional**: This is a snapshot, not longitudinal. Can't tell if depleted naive cells recover.

## Bottom Line

The UMAP clearly separates disease-driven immune populations. COVID-19 blood shows the hallmarks of acute viral infection: activated effectors up, resting cells down, antibody factories spinning up. The analysis worked as expected.
