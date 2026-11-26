# NFATC1, NR3C1, IRF1 and TFDP1 functional comparison

Step 13 adds a comparison of these four regulons while preserving its existing outputs. It uses the existing step-12 AUCell loom and final annotated Seurat object; rerunning GRN inference is unnecessary when these inputs already contain the requested regulons.

Run from the downstream run directory, using the same input arguments as the existing visualization step:

```bash
Rscript /path/to/tcr_new/code/downstream/13_pySCENIC_visualization.R --overwrite-plots
```

The Rmd equivalent is `rmd_structure/13_pySCENIC_visualization.Rmd`. Editable settings are in that file's parameter chunk or at the top of the Rscript. Step-specific functions live in each structure's `lib/steps/13_pySCENIC_visualization/` directory.

## Methods and defaults

- Select one regulon per TF, preferring positive, non-extended regulons. Missing regulons remain missing and are listed in the status table.
- Summarize regulon AUCell activity by **sample × annotated cell type**, requiring at least 20 aligned cells per stratum. Display within-TF z-scores; compare patterns within a TF rather than absolute strengths between different regulons. Only cells present in both the loom and Seurat object enter this analysis, so a subsampled pySCENIC run describes that subset.
- Read motif-pruned target membership from `/row_attrs/Regulons` in the loom. If unavailable, accept explicit `TargetGenes` fields from the motif-enrichment CSV, with an exact regulon name or a matching signed context. Raw co-expression adjacency edges are never substituted.
- Test target overrepresentation in pathway gene sets using an upper-tail hypergeometric test. The background is the loom gene universe intersected with expression features; duplicate genes, absent genes and each regulon's own TF are removed from the target list. Require at least 5 targets and 10–1,000 assayed pathway genes. Apply BH correction across all eligible TF–pathway tests, including zero-overlap tests.
- Score pathways using SeuratExtend's AUCell calculation on raw RNA counts, ranked within each cell over the same gene universe. Default ranking window: top 5% of genes. Build rankings in bounded 250-cell chunks using the existing random seed; ties are randomized reproducibly. No separate AUCell installation or interactive package installation is needed. Changing chunk size can change random tie resolution; keep it fixed for identical numerical results.
- Calculate Spearman associations between sample-mean regulon and pathway activities **within each cell type**, requiring at least 4 eligible sample summaries. Low sample count or constant scores produce NA rather than a zero association. BH correction covers all estimable full and target-excluded association tests.
- Repeat each TF's pathway scoring after removing that TF's motif-pruned targets from the pathway gene set, keeping the ranking universe unchanged. This sensitivity analysis reduces direct gene overlap; it does not establish a regulatory effect. Sets with fewer than 10 remaining genes, or TFs without known targets, are marked unavailable.
- When at least 6 sample summaries have finite `S.Score` and `G2M.Score` values and a full-rank adjustment design, also correlate rank residuals after adjustment for these mean cell-cycle scores. This is a descriptive sensitivity analysis, with no partial-correlation significance test.

Sample summaries receive equal weight. These samples do not automatically constitute independent donors. Cell-type/culture confounding, shared donors, small sample counts and regulon inference uncertainty limit interpretation; enrichment and correlation do not demonstrate causality. A cell type found in only one culture cannot support a between-culture comparison.

## Gene sets and adjustable parameters

`tf_function_gene_sets <- NULL` loads all 50 human Hallmark sets bundled with SeuratExtend. Replace it with a uniquely named list of gene-symbol vectors to use custom functional sets. `tf_function_gmt_files <- character()` optionally appends local GO biological-process or Reactome GMT files; duplicate pathway identifiers fail explicitly. No GO/Reactome downloads occur automatically. Use compatible human gene symbols and choose the gene-set release explicitly when preparing GMT files.

Other editable parameters are `tf_function_enabled`, `tf_function_tfs`, `tf_function_min_cells`, `tf_function_min_genes`, `tf_function_min_samples`, `tf_function_chunk_cells`, `tf_function_auc_fraction` and `tf_function_max_pathways`. The figure pathway cap affects presentation only; CSVs retain all tests. The existing `downstream_seed` controls randomized ranking ties. Set `tf_function_enabled <- FALSE` to skip this addition.

## Outputs

Figures are under `figures/13_pySCENIC_visualization/`, with the existing PNG/PDF/SVG export policy, Arial and a minimum 12-point font. Each is one complete figure:

| Basename | Interpretation |
| --- | --- |
| `pyscenic_four_tf_sample_activity` | Relative four-regulon activity by sample, faceted by cell type. |
| `pyscenic_four_tf_target_pathway_enrichment` | Pathway enrichment of motif-pruned targets; faint points have FDR > 0.05. |
| `pyscenic_four_tf_pathway_association_full` | Within-cell-type sample-level TF–pathway correlations. |
| `pyscenic_four_tf_pathway_association_target_excluded` | Correlations after excluding overlapping regulon targets from each pathway. |
| `pyscenic_four_tf_pathway_association_cycle_adjusted` | Target-excluded rank correlations adjusted for cell cycle; generated only when estimable. |

Eight CSVs under `table/pyscenic/` have prefix `pyscenic_four_tf_`: `regulon_status`, `targets`, `sample_activity`, `target_enrichment`, `pathway_scores`, `pathway_gene_status`, `associations`, and `gene_universe`. They expose targets, denominators, counts, exclusions, unadjusted p-values and FDRs. Missing/insufficient results are explicitly flagged. The returned tables are also included as `tf_function_result` when the step's result RDS is written; use `--overwrite` to refresh an existing result RDS. The CSVs are recomputed on each execution, following the existing step's table behavior.
