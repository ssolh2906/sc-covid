"""
Step 1: Download COVID-19 vs Healthy blood data from CELLxGENE Census.

Fetches a balanced subsample (50K per condition) with scVI embeddings
and 3 marker genes, then saves as an h5ad file to data/.
"""

from pathlib import Path

import cellxgene_census
import numpy as np

# Config
N_PER_CONDITION = 50_000
SEED = 42
# Resolve relative to the repo root so this runs on any machine
REPO_ROOT = Path(__file__).resolve().parent.parent
OUTPUT_PATH = str(REPO_ROOT / "data" / "covid_vs_healthy_blood.h5ad")
Path(OUTPUT_PATH).parent.mkdir(parents=True, exist_ok=True)

np.random.seed(SEED)

print("Opening Census (2025-11-08 LTS)...")
census = cellxgene_census.open_soma(census_version="2025-11-08")

# --- Phase 1: Get soma_joinids ---
print("Fetching cell metadata for blood (normal + COVID-19)...")
obs_df = cellxgene_census.get_obs(
    census,
    "homo_sapiens",
    value_filter="tissue_general == 'blood' and disease in ['normal', 'COVID-19'] and is_primary_data == True",
    column_names=["disease", "soma_joinid"],
)

obs_df["disease"] = obs_df["disease"].astype(str)
obs_df = obs_df[obs_df["disease"].isin(["normal", "COVID-19"])]

covid_ids = obs_df[obs_df["disease"] == "COVID-19"]["soma_joinid"].values
normal_ids = obs_df[obs_df["disease"] == "normal"]["soma_joinid"].values

print(f"  COVID-19: {len(covid_ids):,} cells")
print(f"  Normal:   {len(normal_ids):,} cells")

# --- Phase 2: Balanced subsample ---
covid_sample = np.random.choice(covid_ids, size=N_PER_CONDITION, replace=False)
normal_sample = np.random.choice(normal_ids, size=N_PER_CONDITION, replace=False)
all_ids = np.concatenate([covid_sample, normal_sample]).tolist()
print(f"\nSubsampled {len(all_ids):,} cells (50K per condition)")

# --- Phase 3: Fetch AnnData ---
print("Fetching AnnData with scVI embeddings + marker genes...")
print("  (This may take a few minutes depending on network...)")

adata = cellxgene_census.get_anndata(
    census=census,
    organism="Homo sapiens",
    obs_coords=all_ids,
    obs_column_names=["cell_type", "disease", "assay", "donor_id"],
    obs_embeddings=["scvi"],
    var_value_filter="feature_name in ['MKI67', 'IGHG1', 'CD14']",
)

census.close()

# --- Phase 4: Clean up ---
print(f"\nAnnData shape: {adata.shape}")
print(f"  obs columns: {list(adata.obs.columns)}")
print(f"  obsm keys: {list(adata.obsm.keys())}")
print(f"  var genes: {adata.var['feature_name'].tolist()}")

# Remove cells with all-NaN scVI embedding
nan_mask = np.isnan(adata.obsm["scvi"]).all(axis=1)
n_nan = nan_mask.sum()
print(f"\nCells with all-NaN scVI embedding: {n_nan} ({100*n_nan/len(adata):.1f}%)")

if n_nan > 0:
    adata = adata[~nan_mask].copy()
    print(f"After filtering: {adata.shape[0]:,} cells remain")

# --- Phase 5: Save ---
adata.write(OUTPUT_PATH)
print(f"\nSaved to: {OUTPUT_PATH}")
print(f"File contains {adata.shape[0]:,} cells x {adata.shape[1]} genes")
print("\nDisease breakdown:")
print(adata.obs["disease"].value_counts().to_string())
print("\nDone!")
