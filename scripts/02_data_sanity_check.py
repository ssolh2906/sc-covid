"""
Step 2: Open downloaded data, inspect structure, run sanity checks.
No UMAP — just understanding what we have.
"""

import scanpy as sc
import numpy as np
import pandas as pd

DATA_PATH = "/home/ubuntu/projects/scrnaseq/data/covid_vs_healthy_blood.h5ad"

# --- Load ---
print("Loading data...")
adata = sc.read_h5ad(DATA_PATH)

# --- Basic structure ---
print("\n" + "="*60)
print("DATA STRUCTURE")
print("="*60)
print(f"Shape: {adata.shape[0]:,} cells x {adata.shape[1]} genes")
print(f"\nobs (cell metadata) columns: {list(adata.obs.columns)}")
print(f"var (gene metadata) columns: {list(adata.var.columns)}")
print(f"obsm keys (embeddings): {list(adata.obsm.keys())}")
print(f"scVI embedding shape: {adata.obsm['scvi'].shape}")

# --- obs metadata overview ---
print("\n" + "="*60)
print("CELL METADATA (obs)")
print("="*60)

print("\n--- Disease breakdown ---")
disease_counts = adata.obs["disease"].value_counts()
disease_counts = disease_counts[disease_counts > 0]
print(disease_counts.to_string())

print("\n--- Cell types (all) ---")
ct_counts = adata.obs["cell_type"].value_counts()
ct_counts = ct_counts[ct_counts > 0]
print(f"Total unique cell types: {len(ct_counts)}")
print(ct_counts.to_string())

print("\n--- Assay breakdown ---")
assay_counts = adata.obs["assay"].value_counts()
assay_counts = assay_counts[assay_counts > 0]
print(assay_counts.to_string())

print("\n--- Donors ---")
print(f"Total unique donors: {adata.obs['donor_id'].nunique()}")
donors_per_disease = adata.obs.groupby("disease", observed=True)["donor_id"].nunique()
print(donors_per_disease[donors_per_disease > 0].to_string())

# --- var (genes) ---
print("\n" + "="*60)
print("GENE METADATA (var)")
print("="*60)
print(adata.var.to_string())

# --- Expression matrix sanity ---
print("\n" + "="*60)
print("EXPRESSION MATRIX (X) SANITY CHECK")
print("="*60)

X = adata.X
if hasattr(X, 'toarray'):
    X_dense = X.toarray()
else:
    X_dense = np.array(X)

print(f"Matrix type: {type(adata.X)}")
print(f"Dtype: {X_dense.dtype}")
print(f"Min value: {X_dense.min()}")
print(f"Max value: {X_dense.max()}")
print(f"Mean value: {X_dense.mean():.4f}")
print(f"Fraction zeros: {(X_dense == 0).sum() / X_dense.size:.3f}")
print(f"Contains negative values: {(X_dense < 0).any()}")
print(f"Contains NaN: {np.isnan(X_dense).any()}")

# Per-gene stats
print("\n--- Per-gene expression stats ---")
for i, gene in enumerate(adata.var["feature_name"]):
    col = X_dense[:, i]
    nonzero = col[col > 0]
    print(f"  {gene}:")
    print(f"    Non-zero cells: {len(nonzero):,} ({100*len(nonzero)/len(col):.1f}%)")
    print(f"    Mean (all): {col.mean():.3f}")
    print(f"    Mean (non-zero): {nonzero.mean():.3f}" if len(nonzero) > 0 else "    Mean (non-zero): N/A")
    print(f"    Max: {col.max():.0f}")

# --- Embedding sanity ---
print("\n" + "="*60)
print("scVI EMBEDDING SANITY CHECK")
print("="*60)
emb = adata.obsm["scvi"]
print(f"Shape: {emb.shape}")
print(f"Dtype: {emb.dtype}")
print(f"NaN count: {np.isnan(emb).sum()}")
print(f"Min: {np.nanmin(emb):.4f}")
print(f"Max: {np.nanmax(emb):.4f}")
print(f"Mean: {np.nanmean(emb):.4f}")
print(f"Std: {np.nanstd(emb):.4f}")

# --- Cell type by disease crosstab (top 15 types) ---
print("\n" + "="*60)
print("CELL TYPE x DISEASE CROSSTAB (top 15 cell types)")
print("="*60)
top_types = ct_counts.head(15).index.tolist()
subset = adata.obs[adata.obs["cell_type"].isin(top_types)]
crosstab = pd.crosstab(subset["cell_type"], subset["disease"], dropna=True)
# Only keep columns with data
crosstab = crosstab.loc[:, crosstab.sum() > 0]
crosstab["total"] = crosstab.sum(axis=1)
crosstab = crosstab.sort_values("total", ascending=False)
print(crosstab.to_string())

print("\n\nSanity check complete.")
