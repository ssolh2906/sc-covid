"""
Step 3: Compute UMAP from scVI embeddings and generate all visualizations.
"""

import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_PATH = "/home/ubuntu/projects/scrnaseq/data/covid_vs_healthy_blood.h5ad"
FIG_DIR = "/home/ubuntu/projects/scrnaseq/results/figures"

# --- Load ---
print("Loading data...")
adata = sc.read_h5ad(DATA_PATH)
print(f"Loaded: {adata.shape[0]:,} cells")

# --- Fix categorical dtypes (Census includes all levels) ---
adata.obs["disease"] = adata.obs["disease"].astype(str)
adata.obs["cell_type"] = adata.obs["cell_type"].astype(str)
adata.obs["assay"] = adata.obs["assay"].astype(str)

# --- Simplify cell types for readable plots ---
# Group rare types (<1% of cells) into "Other"
print("\nGrouping rare cell types...")
ct_counts = adata.obs["cell_type"].value_counts()
threshold = len(adata) * 0.01  # 1% = 1000 cells
major_types = ct_counts[ct_counts >= threshold].index.tolist()
adata.obs["cell_type_grouped"] = adata.obs["cell_type"].astype(str).copy()
adata.obs.loc[~adata.obs["cell_type_grouped"].isin(major_types), "cell_type_grouped"] = "Other"
print(f"  Major types (>=1%): {len(major_types)}")
print(f"  Grouped into 'Other': {(adata.obs['cell_type_grouped'] == 'Other').sum():,} cells")

# --- Compute UMAP ---
print("\nComputing neighbors from scVI embedding...")
sc.pp.neighbors(adata, use_rep="scvi", n_neighbors=15, metric="euclidean")

print("Computing UMAP...")
sc.tl.umap(adata, min_dist=0.3, random_state=42)
print("  Done.")

# --- Normalize marker genes for plotting ---
print("\nPreparing marker gene expression for plots...")
# Set var_names to gene symbols for easy plotting
adata.var_names = adata.var["feature_name"].values
adata.var_names_make_unique()
adata.layers["raw"] = adata.X.copy()
# log1p on raw counts (no library-size norm since only 3 genes)
adata.X = adata.X.copy()
sc.pp.log1p(adata)

# --- Plot 1: Cell type UMAP ---
print("\nGenerating Plot 1: Cell type UMAP...")
fig, ax = plt.subplots(1, 1, figsize=(12, 8))
sc.pl.umap(
    adata,
    color="cell_type_grouped",
    ax=ax,
    show=False,
    title="Blood cells colored by cell type\n(COVID-19 + Healthy, 100K cells)",
    legend_loc="right margin",
    frameon=False,
    size=3,
)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/umap_celltype.png", dpi=150, bbox_inches="tight")
plt.close()
print("  Saved umap_celltype.png")

# --- Plot 2: Disease overlay ---
print("Generating Plot 2: Disease overlay...")
fig, ax = plt.subplots(1, 1, figsize=(10, 8))
sc.pl.umap(
    adata,
    color="disease",
    ax=ax,
    show=False,
    title="Disease overlay (COVID-19 vs Normal)",
    frameon=False,
    size=3,
    palette={"COVID-19": "#E63946", "normal": "#457B9D"},
)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/umap_disease.png", dpi=150, bbox_inches="tight")
plt.close()
print("  Saved umap_disease.png")

# --- Plot 3: Split view ---
print("Generating Plot 3: Split by condition...")
fig, axes = plt.subplots(1, 2, figsize=(16, 7))

for ax, disease, color, title in zip(
    axes,
    ["normal", "COVID-19"],
    ["#457B9D", "#E63946"],
    ["Healthy (Normal)", "COVID-19"],
):
    mask = adata.obs["disease"].astype(str) == disease
    # Plot background (grey, all cells)
    ax.scatter(
        adata.obsm["X_umap"][:, 0],
        adata.obsm["X_umap"][:, 1],
        s=0.5, c="#EEEEEE", alpha=0.3, rasterized=True,
    )
    # Plot foreground (condition cells)
    ax.scatter(
        adata.obsm["X_umap"][mask, 0],
        adata.obsm["X_umap"][mask, 1],
        s=1.5, c=color, alpha=0.4, rasterized=True,
    )
    ax.set_title(f"{title} ({mask.sum():,} cells)", fontsize=14)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_aspect("equal")
    ax.axis("off")

plt.suptitle("Split view: same UMAP coordinates, density by condition", fontsize=14, y=1.02)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/umap_split.png", dpi=150, bbox_inches="tight")
plt.close()
print("  Saved umap_split.png")

# --- Plot 4: Cell type proportions ---
print("Generating Plot 4: Cell type proportions...")
prop_df = (
    adata.obs.groupby(["disease", "cell_type_grouped"], observed=True)
    .size()
    .reset_index(name="count")
)
# Keep only actual conditions
prop_df = prop_df[prop_df["disease"].isin(["COVID-19", "normal"])]
# Calculate proportion within each condition
prop_df["proportion"] = prop_df.groupby("disease")["count"].transform(lambda x: x / x.sum())

# Pivot for plotting
pivot = prop_df.pivot(index="cell_type_grouped", columns="disease", values="proportion").fillna(0)
pivot["max_prop"] = pivot.max(axis=1)
pivot = pivot.sort_values("max_prop", ascending=True).drop(columns="max_prop")

fig, ax = plt.subplots(1, 1, figsize=(10, 10))
x = np.arange(len(pivot))
width = 0.35

ax.barh(x - width/2, pivot["normal"], width, label="Normal", color="#457B9D")
ax.barh(x + width/2, pivot["COVID-19"], width, label="COVID-19", color="#E63946")
ax.set_yticks(x)
ax.set_yticklabels(pivot.index, fontsize=9)
ax.set_xlabel("Proportion of cells within condition")
ax.set_title("Cell type composition: COVID-19 vs Healthy")
ax.legend(fontsize=11)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/celltype_proportions.png", dpi=150, bbox_inches="tight")
plt.close()
print("  Saved celltype_proportions.png")

# --- Plot 5: Marker genes ---
print("Generating Plot 5: Marker gene UMAPs...")
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
genes = ["CD14", "MKI67", "IGHG1"]
titles = [
    "CD14 (monocyte marker)",
    "MKI67 (proliferation)",
    "IGHG1 (IgG antibody)",
]

for ax, gene, title in zip(axes, genes, titles):
    sc.pl.umap(
        adata,
        color=gene,
        ax=ax,
        show=False,
        title=title,
        frameon=False,
        size=3,
        vmax="p99",  # cap at 99th percentile for better contrast
    )

plt.tight_layout()
plt.savefig(f"{FIG_DIR}/umap_markers.png", dpi=150, bbox_inches="tight")
plt.close()
print("  Saved umap_markers.png")

# --- Plot 6 (bonus): Assay check ---
print("Generating Plot 6: Assay diagnostic...")
fig, ax = plt.subplots(1, 1, figsize=(10, 8))
sc.pl.umap(
    adata,
    color="assay",
    ax=ax,
    show=False,
    title="Colored by assay (batch diagnostic)",
    frameon=False,
    size=3,
)
plt.tight_layout()
plt.savefig(f"{FIG_DIR}/umap_assay.png", dpi=150, bbox_inches="tight")
plt.close()
print("  Saved umap_assay.png")

# --- Print summary stats for interpretation ---
print("\n" + "="*60)
print("SUMMARY STATISTICS FOR INTERPRETATION")
print("="*60)

print("\n--- Cell type proportions (COVID vs Normal) ---")
pivot_display = prop_df.pivot(index="cell_type_grouped", columns="disease", values="proportion").fillna(0)
pivot_display["fold_change"] = (pivot_display["COVID-19"] + 0.001) / (pivot_display["normal"] + 0.001)
pivot_display = pivot_display.sort_values("fold_change", ascending=False)
print(pivot_display.to_string(float_format="%.4f"))

print("\n--- Plasmablast count ---")
plasmas = adata.obs[adata.obs["cell_type"].astype(str).str.contains("plasmablast", case=False)]
print(f"  Total plasmablasts: {len(plasmas)}")
if len(plasmas) > 0:
    print(plasmas["disease"].value_counts().to_string())

print("\n\nAll figures saved to results/figures/")
print("Done!")
