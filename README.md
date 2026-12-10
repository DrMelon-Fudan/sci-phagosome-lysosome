# Shared phagosome- and lysosome-related transcriptional signatures in two rodent models of spinal cord injury

**A cross-species analysis with single-cell and spatial profiling.**

This repository contains the analysis code, result tables, and figures for the manuscript submitted to *BMC Genomics*. It is organized so that the core results (Figure 2 and Figure S7) can be regenerated from the shipped inputs with a single command.

---

## Repository structure

```
.
├── reproduce_fig2_figS7.sh      # One-command rerun entry point (Figure 2 + Figure S7)
├── scripts/                     # All analysis scripts (R and Python), in execution order
│   ├── step4_gsea.R
│   ├── step5_fig05_ranking.R
│   ├── step5_mouse_gsea.R
│   ├── step8_supplementary_figures.R
│   ├── step11_compose_main_figures.R
│   ├── step14_leading_edge.R
│   ├── step14b_leading_edge_plots.R
│   ├── step14c_compose_figS7.R
│   ├── step16_ranking_sig_alignment.py
│   ├── step16b_ranking_full_sensitivity.py
│   ├── step17_animal_module_score.R
│   ├── step18_shared_gene_upgrade.R
│   ├── step19_main_fig1_fig2_panels.R
│   ├── step19b_compose_fig1_fig2.R
│   ├── step19b_compose_fig2_only.R
│   ├── step19b_compose_fig345_only.R
│   ├── step19b_compose_fig7_only.R
│   ├── step21_unified_shared_gene_analysis.R
│   ├── step21b_redraw_fig2_figS7.R
│   ├── step22_cross_species_concordance_v2.R
│   └── theme_spec.R              # Shared plotting theme / colour palettes
├── metadata/                    # Frozen inputs (gene sets, ortholog maps)
│   ├── gene_sets.tsv
│   ├── rat_mouse_ensembl_ortholog_map_final.tsv
│   ├── rat_mouse_symbol_map.tsv
│   └── rat_mouse_symbol_map_v2.tsv
├── results/
│   ├── tables/                  # Analysis result tables (all shipped)
│   └── <supplementary tables>   # candidate_ranking.csv, cross_species_concordance.csv, ...
├── figures/
│   ├── main/                    # Main figures 1–7 (PDF + PNG)
│   └── supplementary/           # Supplementary figures S1–S7D (PDF + PNG)
├── environment.lock             # Locked R/Python environment (package versions)
├── input_hashes.md5             # MD5 checksums of shipped/derived inputs
├── reproducibility_manifest.md  # Full provenance of every result (see below)
├── ortholog_mapping_transparency.md
└── LICENSE
```

---

## Dependencies

The analysis was run with **R 4.5.3**. The locked package versions are listed in `environment.lock`. Key packages:

- `affy 1.88.0`, `limma 3.66.0` — microarray normalization and differential expression
- `fgsea 1.36.2`, `clusterProfiler 4.18.4` — gene-set enrichment
- `DESeq2 1.50.2`, `edgeR 4.8.2` — bulk/pseudobulk differential expression
- `Seurat 6.0.1` — single-cell analysis
- `ggplot2 4.0.5`, `patchwork`, `cowplot`, `ggrepel` — plotting

To reproduce the locked environment:

```bash
# R (recommended: restore with renv or install exact versions from CRAN/Bioconductor)
# Python scripts use standard packages (pandas, numpy, scipy, statsmodels)
```

---

## Reproducing Figure 2 and Figure S7

From the repository root:

```bash
bash reproduce_fig2_figS7.sh             # rerun step21 + redraw step21b panels
bash reproduce_fig2_figS7.sh --compose   # additionally compose full Figure 2 (A–D) and Figure S7 (A/B/C)
```

The script will:

1. **Check the 5 derived inputs that are not redistributed** (see below) and print their exact source and MD5.
2. **Build an isolated run directory** (`.repro_run/`) that maps the shipped files to the paths the scripts expect. Read-only inputs are symlinked; result tables that would be overwritten by `write.csv()` are **physically copied** so re-execution never writes back into the shipped files.
3. **Run `step21`** (recompute shared genes / Jaccard / re-enrichment after removing shared members) **and `step21b`** (redraw Fig. 2A–C and Fig. S7A–D, including the full 96-gene heatmap in Fig. S7D).
4. With `--compose`, **compose** the full Figure 2 (A–D) and Figure S7 (A/B/C).

### The 5 derived inputs (not redistributed)

These are derived from public data or are large intermediate objects; they are regenerable via the scripts, and available from the corresponding author on request:

| File | Source / how to regenerate | MD5 (if applicable) |
|------|---------------------------|---------------------|
| `results/limma_fit.rds` | GSE45006 CEL files → RMA + limma (`step3a`/`step4`) | `f9a26206684fc436e2b47390e98452cf` |
| `results/lineage_pseudobulk_data.rds` | GSE159638 → single-cell annotation + pseudobulk (`step8`/`step13`) | `31adb7db83573fcd2d0eaa0e0763affa` |
| `data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv` | figshare DOI 10.6084/m9.figshare.17702045.v2 | — |
| `data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv` | figshare DOI 10.6084/m9.figshare.17702045.v2 | — |
| `results/figures/fig04d_gsea_quad.png` | `step8_gsea_three_panel.R` (needed only for `--compose`) | `1e965fe2e3e0f10a3c65a38b439329d8` |

---

## Supplementary table (Table S1)

The leave-one-animal-out sensitivity analysis of the animal-level module scores is provided as **`results/tables/leave_one_out_animal_module_scores.csv`**. This table is cited in the manuscript as **Table S1 / Additional file 1** and reports, for the rat cohort, the module-score difference and Welch P value after omitting each animal in turn (columns: `module`, `omitted_animal`, `omitted_group`, `difference`, `welch_p`).

---

## Data availability

All source datasets are publicly available:

- Rat microarray: **GSE45006** — Chamankhah M, et al. *BMC Genomics*. 2013;14:583.
- Mouse bulk RNA-seq: **figshare DOI 10.6084/m9.figshare.17702045.v2** — Li C, et al. *Signal Transduct Target Ther*. 2022;7:65.
- Single-cell (Cx3cr1 fate-mapping): **GSE159638** — Hamel R, et al. *Heliyon*. 2023;9(8):e18339.
- Spatial transcriptomics (Tabulae Paralytica): **GSE234774** — Skinnider MA, et al. *Nature*. 2024;631:150–163.

---

## Provenance

`reproducibility_manifest.md` documents the complete result-generation chain: sample inventories, input-file versions, FACS gating tables, the locked analysis environment, and all processing decisions. `ortholog_mapping_transparency.md` details the versioned Ensembl ortholog mapping and the definition of the "curated bidirectional one-to-one" mapping (532 pairs) used for cross-species projection.

---

## License

See `LICENSE`.
