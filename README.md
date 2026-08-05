# COVID-19 vs Healthy Blood — Single-Cell UMAP

Comparing immune cell landscapes between COVID-19 patients and healthy donors using 100K blood cells from [CELLxGENE Census](https://cellxgene.cziscience.com/).

![UMAP split view](results/figures/umap_split.png)

![Marker genes](results/figures/umap_markers.png)

## What This Shows

COVID-19 triggers visible shifts in blood immune composition:
- **Expanded**: B cells (6x), CD8+ T cells (6x), classical monocytes (6x), plasmablasts (10x)
- **Depleted**: naive T cells (5x), memory T cells (7-30x)

## Project Structure

```
├── scripts/               Analysis code (run in order)
│   ├── 01_download_data.py
│   ├── 02_data_sanity_check.py
│   └── 03_umap_visualization.py
├── results/
│   ├── figures/           UMAP and bar chart PNGs
│   ├── data_report.md     Data structure + sanity checks
│   └── interpretation.md  Biological interpretation
├── data/                  Downloaded h5ad (gitignored)
├── research.md            Background on CELLxGENE Census
└── plan.md                Analysis plan + design decisions
```

## Reproduce

```bash
pip install scanpy cellxgene-census matplotlib
python scripts/01_download_data.py        # ~10 min, downloads 100K cells
python scripts/02_data_sanity_check.py    # sanity check
python scripts/03_umap_visualization.py   # UMAP + all plots
```

## Data

- Source: CELLxGENE Census LTS 2025-11-08
- 50K COVID-19 + 50K healthy blood cells (balanced random sample)
- UMAP computed from pre-trained scVI embeddings (batch-corrected)
- 2,680 donors across 531 COVID + 2,153 healthy

## License

Data: CC-BY 4.0 (CELLxGENE Census)
