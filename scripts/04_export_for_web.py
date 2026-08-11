"""
Step 4: Re-run the UMAP pipeline and export machine-readable data for the web frontend.

This is a reproduction + export step, NOT a new analysis. Every parameter
(rare-type threshold, neighbors, UMAP, log1p) matches 03_umap_visualization.py.

Outputs to export/:
  - umap_points.json          downsampled per-cell scatter data
  - celltype_proportions.json full-cohort proportions + fold change
  - summary.json              metadata + p99 color-scale ceilings
  - figures/*.png             copies of the 6 static figures
"""

import json
import shutil
from pathlib import Path

import numpy as np
import scanpy as sc
from scipy import sparse

# --- Config (do not change: must match 03_umap_visualization.py) ---
REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = REPO_ROOT / "data" / "covid_vs_healthy_blood.h5ad"
FIG_SRC = REPO_ROOT / "results" / "figures"
EXPORT_DIR = REPO_ROOT / "export"
EXPORT_FIG_DIR = EXPORT_DIR / "figures"

SEED = 42
CENSUS_VERSION = "2025-11-08"
RARE_THRESHOLD_FRAC = 0.01  # cell types below 1% of all cells -> "Other"
TARGET_TOTAL = 24_000       # downsample target for the scatter export
FALLBACK_TOTAL = 20_000     # used if umap_points.json exceeds MAX_POINTS_MB
MAX_POINTS_MB = 5.0

MARKERS = {
    "CD14": "monocyte marker",
    "MKI67": "proliferation",
    "IGHG1": "IgG antibody / plasmablast",
}
FIGURES = [
    "umap_celltype.png",
    "umap_disease.png",
    "umap_split.png",
    "celltype_proportions.png",
    "umap_markers.png",
    "umap_assay.png",
]


def to_dense_1d(matrix, col_idx):
    """Pull one gene column out of X as a flat float64 array."""
    col = matrix[:, col_idx]
    if sparse.issparse(col):
        col = col.toarray()
    return np.asarray(col, dtype=np.float64).ravel()


def write_json(path, obj):
    # Compact separators: this is machine-read, not hand-edited.
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"), ensure_ascii=False)
    return path.stat().st_size


def mb(n_bytes):
    return n_bytes / 1024 / 1024


# --- Load ---
if not DATA_PATH.exists():
    raise SystemExit(
        f"Missing {DATA_PATH}\n"
        "Run scripts/01_download_data.py first (needs cellxgene-census, ~10 min)."
    )

print(f"Loading {DATA_PATH.name}...")
adata = sc.read_h5ad(DATA_PATH)
print(f"Loaded: {adata.shape[0]:,} cells x {adata.shape[1]} genes")

# Census ships categoricals carrying every level; collapse to plain strings.
adata.obs["disease"] = adata.obs["disease"].astype(str)
adata.obs["cell_type"] = adata.obs["cell_type"].astype(str)
adata.obs["assay"] = adata.obs["assay"].astype(str)
adata.obs["donor_id"] = adata.obs["donor_id"].astype(str)

n_cell_types_raw = adata.obs["cell_type"].nunique()

# --- Group rare cell types (identical to step 03) ---
print("\nGrouping rare cell types...")
ct_counts = adata.obs["cell_type"].value_counts()
threshold = len(adata) * RARE_THRESHOLD_FRAC
major_types = ct_counts[ct_counts >= threshold].index.tolist()
adata.obs["cell_type_grouped"] = adata.obs["cell_type"].copy()
adata.obs.loc[
    ~adata.obs["cell_type_grouped"].isin(major_types), "cell_type_grouped"
] = "Other"
n_other = (adata.obs["cell_type_grouped"] == "Other").sum()
print(f"  Major types (>=1%): {len(major_types)}")
print(f"  Grouped into 'Other': {n_other:,} cells")

# --- UMAP (identical parameters to step 03) ---
print("\nComputing neighbors from scVI embedding...")
sc.pp.neighbors(adata, use_rep="scvi", n_neighbors=15, metric="euclidean")

print("Computing UMAP...")
sc.tl.umap(adata, min_dist=0.3, random_state=42)
print("  Done.")

# --- Marker expression: log1p on raw counts, no library-size norm ---
print("\nComputing log1p marker expression...")
adata.var_names = adata.var["feature_name"].values
adata.var_names_make_unique()
raw_X = adata.X.copy()  # keep raw counts for pct_detected
sc.pp.log1p(adata)

marker_idx = {g: adata.var_names.get_loc(g) for g in MARKERS}
marker_log1p = {g: to_dense_1d(adata.X, i) for g, i in marker_idx.items()}
marker_raw = {g: to_dense_1d(raw_X, i) for g, i in marker_idx.items()}

EXPORT_DIR.mkdir(parents=True, exist_ok=True)
EXPORT_FIG_DIR.mkdir(parents=True, exist_ok=True)

# --- 1. umap_points.json (downsampled) ---
umap_xy = adata.obsm["X_umap"]
disease = adata.obs["disease"].to_numpy()
ct_grouped = adata.obs["cell_type_grouped"].to_numpy()
conditions = ["COVID-19", "normal"]


def build_points(target_total):
    """Downsample each condition at the SAME fraction, so relative density
    between COVID and normal (the core finding) is preserved."""
    rng = np.random.default_rng(SEED)
    frac = target_total / len(adata)
    picked = []
    for cond in conditions:
        cond_idx = np.flatnonzero(disease == cond)
        n_take = min(len(cond_idx), int(round(len(cond_idx) * frac)))
        picked.append(rng.choice(cond_idx, size=n_take, replace=False))
    idx = np.concatenate(picked)
    rng.shuffle(idx)  # avoid one condition being painted entirely on top

    return [
        {
            "x": round(float(umap_xy[i, 0]), 3),
            "y": round(float(umap_xy[i, 1]), 3),
            "ct": str(ct_grouped[i]),
            "d": str(disease[i]),
            "cd14": round(float(marker_log1p["CD14"][i]), 2),
            "mki67": round(float(marker_log1p["MKI67"][i]), 2),
            "ighg1": round(float(marker_log1p["IGHG1"][i]), 2),
        }
        for i in idx
    ]


print(f"\nDownsampling to ~{TARGET_TOTAL:,} points...")
points = build_points(TARGET_TOTAL)
points_path = EXPORT_DIR / "umap_points.json"
points_bytes = write_json(points_path, points)

if mb(points_bytes) > MAX_POINTS_MB:
    print(f"  {mb(points_bytes):.2f} MB exceeds {MAX_POINTS_MB} MB, "
          f"retrying at {FALLBACK_TOTAL:,}...")
    points = build_points(FALLBACK_TOTAL)
    points_bytes = write_json(points_path, points)

downsample_n = len(points)

# --- 2. celltype_proportions.json (FULL cohort, not the downsample) ---
print("Computing cell type proportions on all 100K cells...")
obs = adata.obs
covid_mask = obs["disease"] == "COVID-19"
normal_mask = obs["disease"] == "normal"

covid_prop = obs.loc[covid_mask, "cell_type_grouped"].value_counts(normalize=True)
normal_prop = obs.loc[normal_mask, "cell_type_grouped"].value_counts(normalize=True)
all_types = sorted(set(covid_prop.index) | set(normal_prop.index))

rows = []
for ct in all_types:
    c = float(covid_prop.get(ct, 0.0))
    n = float(normal_prop.get(ct, 0.0))
    fc = (c + 0.001) / (n + 0.001)
    if fc > 1.2:
        direction = "COVID"
    elif fc < 0.83:
        direction = "normal"
    else:
        direction = "neutral"
    rows.append({
        "cell_type": ct,
        "covid": round(c, 4),
        "normal": round(n, 4),
        "fold_change": round(fc, 2),
        "direction": direction,
    })
rows.sort(key=lambda r: r["fold_change"], reverse=True)

# Plasmablasts fall under the 1% threshold, so surface them separately.
plasma_mask = obs["cell_type"].str.contains("plasmablast", case=False, na=False)
plasma_by_disease = obs.loc[plasma_mask, "disease"].value_counts()
plasma_covid = int(plasma_by_disease.get("COVID-19", 0))
plasma_normal = int(plasma_by_disease.get("normal", 0))
plasma_fold = (plasma_covid / plasma_normal) if plasma_normal else float("inf")

proportions = {
    "rows": rows,
    "plasmablast": {
        "covid": plasma_covid,
        "normal": plasma_normal,
        "note": f"rare, grouped into Other; ~{plasma_fold:.0f}x expansion",
    },
}
prop_bytes = write_json(EXPORT_DIR / "celltype_proportions.json", proportions)

# --- 3. summary.json ---
print("Computing marker percentiles...")
n_cells = len(adata)
markers_meta = {}
for gene, meaning in MARKERS.items():
    # p99 over ALL cells (zeros included) — matches scanpy's vmax="p99"
    vmax_p99 = float(np.percentile(marker_log1p[gene], 99))
    pct_detected = float((marker_raw[gene] > 0).sum() / n_cells * 100)
    markers_meta[gene] = {
        "meaning": meaning,
        "vmax_p99": round(vmax_p99, 3),
        "pct_detected": round(pct_detected, 1),
    }

donors_by_disease = obs.groupby("disease", observed=True)["donor_id"].nunique()
summary = {
    "n_cells_total": int(n_cells),
    "n_covid": int(covid_mask.sum()),
    "n_normal": int(normal_mask.sum()),
    "n_cell_types_raw": int(n_cell_types_raw),
    "n_major_types": len(major_types),
    "n_donors": int(obs["donor_id"].nunique()),
    "n_donors_covid": int(donors_by_disease.get("COVID-19", 0)),
    "n_donors_normal": int(donors_by_disease.get("normal", 0)),
    "census_version": CENSUS_VERSION,
    "downsample_n": downsample_n,
    "markers": markers_meta,
    "note": (
        "markers were pre-selected from known biology (hardcoded), "
        "NOT data-driven / differential expression"
    ),
}
summary_bytes = write_json(EXPORT_DIR / "summary.json", summary)

# --- 4. Copy static figures ---
print("Copying figures...")
copied = []
for name in FIGURES:
    src = FIG_SRC / name
    if src.exists():
        shutil.copy2(src, EXPORT_FIG_DIR / name)
        copied.append(name)
    else:
        print(f"  WARNING: missing {src}")

# --- Report ---
print("\n" + "=" * 60)
print("EXPORT SUMMARY")
print("=" * 60)
print(f"umap_points.json           {len(points):>7,} rows   {mb(points_bytes):>6.2f} MB")
print(f"celltype_proportions.json  {len(rows):>7,} rows   {mb(prop_bytes):>6.2f} MB")
print(f"summary.json               {'-':>7}        {mb(summary_bytes):>6.2f} MB")
print(f"figures/                   {len(copied):>7} files")

fig_bytes = sum((EXPORT_FIG_DIR / n).stat().st_size for n in copied)
json_bytes = points_bytes + prop_bytes + summary_bytes
print(f"\nJSON total: {mb(json_bytes):.2f} MB")
print(f"PNG total:  {mb(fig_bytes):.2f} MB")
print(f"export/ total: {mb(json_bytes + fig_bytes):.2f} MB")

# --- Self-checks ---
print("\n" + "=" * 60)
print("SELF-CHECKS")
print("=" * 60)
d_values = sorted({p["d"] for p in points})
ct_values = {p["ct"] for p in points}
print(f"disease values in points: {d_values}")
print(f"unique cell types in points: {len(ct_values)} (expect <= {len(major_types) + 1})")
print(f"covid proportions sum: {sum(r['covid'] for r in rows):.4f}")
print(f"normal proportions sum: {sum(r['normal'] for r in rows):.4f}")
print(f"vmax_p99: " + ", ".join(f"{g}={m['vmax_p99']}" for g, m in markers_meta.items()))
print("\nTop 5 fold change (COVID-enriched):")
for r in rows[:5]:
    print(f"  {r['fold_change']:>6.2f}x  {r['cell_type']}")
print("\nBottom 5 fold change (normal-enriched):")
for r in rows[-5:]:
    print(f"  {r['fold_change']:>6.2f}x  {r['cell_type']}")

print(f"\nAll exports written to {EXPORT_DIR}")
print("Done!")
