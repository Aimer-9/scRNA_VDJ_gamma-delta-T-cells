# Downstream figure inventory

This is an inventory of the figures *defined by* `code/downstream/`. It is a
review aid for pruning the workflow: figure files are written as `.png`,
`.pdf`, and `.svg` under `figures/<step>/` (unless a plot is skipped because
required data are unavailable). Single-panel exports fit within an A4 content
area with one-inch margins and use 12 pt text and 14 pt titles. Multi-panel or
dense figures stay in one PNG, PDF, and SVG per figure; their canvas may exceed
A4 to keep labels readable. No rendered `figures/` directory is currently
tracked in this checkout.

Global UMAP style: do not draw cell, cluster or group labels inside panels. Keep legends and panel titles. Facet-title backgrounds and borders are blank.

## How to use this list

- **Yes**: retain in the default, compact figure set.
- **No**: safe first candidate to remove from the default set.
- **Review**: retain only when it supports the specific biological claim.
- Names containing `<comparison>`, `<set>`, or `<group>` represent one output
  for each configured item. Removing a family means removing/guarding the
  corresponding `save_plot()` or `save_heatmap()` call in the named script.

The natural pruning order is: diagnostic filtering panels, duplicate views of
the same result, then specialised/optional analyses (steps 9--13). Do not
delete intermediate RDS/CSV outputs merely because a plot is removed.

## Core processing, QC, and annotation

| Step and output directory | Figure basename(s) | What it shows | Keep? | Suggested role |
| --- | --- | --- | --- | --- |
| 2 `2_DataClean` | `pan_ab3_TRGC1_TRGC2_expression_violin` | Normalized TRGC1/TRGC2 expression in AB3 versus PAN after mitochondrial QC and requiring TRD or TRG | Yes | Uses all_seurat_1; retains zero TRGC expression; before maximum-chain filtering. |
| 1 `1_ReadData` | `group_productive` | Contig and GEX-cell counts by group, with percentage labels | Yes | Two facets: productive contigs / all contigs and productive cells / all GEX cells; group percentages use pooled counts. |
| 1 `1_ReadData` | `sample_productive` | Per-sample contig and GEX-cell counts, with percentage labels | Yes | Two facets: productive contigs / all contigs and productive cells / all GEX cells; x axis shows counts. |
| 1 `1_ReadData` | `VDJ_contig_percentage_per_sample_barplot` | Productive TRD, TRG, either, and both among all included GEX cells before receptor filtering | Yes | Includes cells without VDJ annotations or productive contigs in the denominator. Each cell counted once per category; counts and denominators in `1_ReadData_productive_recovery_by_sample.csv`. |
| 2 `2_DataClean` | `QC_metrics_violin_plot_before_TRD_TRG_filter`; `QC_metrics_violin_plot_after_filter1`; `noise_cdr3_marked_plot`; `boxplot_umi_cdr3_top`; `annotation_plot_nTRDG`; `qc_violin_plot_filtered`; `umap_doublet` | Sequential QC, suspected contaminant CDR3, chain-count, and doublet checks | Review | Keep one pre/post QC panel and `umap_doublet`; the remaining noise-CDR3 plots and `annotation_plot_nTRDG` are diagnostic candidates to remove |
| 2 `2_DataClean` | `QC_metrics_violin_plot_after_percent_mt_filter` | RNA QC after retaining finite percent.mt ≤20%, before both receptor filters | Yes | Threshold/removal counts are recorded in the step-2 filter CSV; removed barcodes have a separate audit. |
| 2 `2_DataClean` | `doublet_score_by_TRD_TRG_count` | Per-sample doublet-score boxplots by productive TRD/TRG contig count before receptor filtering | Yes | QC evidence for the chain-count thresholds; 3+ pooled for display |
| 2 `2_DataClean` | `TRD_TRG_doublet_score_heatmap` | Median doublet score for each observed TRD/TRG count combination, faceted by sample | Yes | Joint chain-count/doublet association; exact counts and group sizes are in CSVs |
| 2 `2_DataClean` | `doublet_receptor_filter_outcomes` | Sample-level receptor-filter outcomes split by predicted doublet class | Yes | Denominator is all cells scored in that sample; predictions do not themselves remove cells |
| 3 `3_ClusterFiltering` | `<all_seurat_2/3>_umap_group_sample`; `<all_seurat_2/3>_umap_cluster_res_0_[1,2,3]`; removal-highlights; `*_diagnostic` marker UMAPs | Intermediate clustering and B/plasma/myeloid contamination-removal evidence | No | Diagnostic: remove after the filtering decision is documented |
| 4 `4_cellAnnotation` | `all_seurat_4_umap_cellcycle`; `all_seurat_4_umap_celltype`; `all_seurat_4_cd4_cd8_t_cell_marker_umap`; `celltype_distr`; `qc_violin_plot_celltype`; `dotplot_celltype` | Final annotation, marker support, abundance, and per-type QC | Yes | Keep cell-type UMAP, marker dotplot, and distribution; cell-cycle, V-gene, CD4/CD8, and QC panels are optional |
| 5 `5_VDJgene` | `VDJ_vln_GC`; `VDJ_nTRDG_percell`; `VDJ_TRD_VDJ_gene_distribution`; `VDJ_TRG_VDJ_gene_distribution`; `VDJ_TRG_JC_gene_distribution`; `VDJ_combined_plots` | VDJ gene and chain usage | Review | Prefer `VDJ_combined_plots`; the four panels embedded in it are duplicate candidates |

## CDR3 repertoire and clone analyses

| Step and output directory | Figure basename(s) | What it shows | Keep? | Suggested role |
| --- | --- | --- | --- | --- |
| 6 `6_CDR3stat` | `top200_cdr3_samples`; `umap_mark`; `cluster_distr_mark`; `top200_cdr3_cell_type` | Dominant clones with the MSH2-associated marker sequence retained | Review | Sample/cell-type frequency views include the marker; highlighting panels are diagnostic |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_boxplot`; `TCR_diversity_clonality_boxplot_with_stats`; `TCR_clone_size_class_stacked_bar` | Diversity/clonality and clone-size classes by condition | Yes | Keep the stats version *or* the clean version, not both; clone-size bar optional |
| 6 `6_CDR3stat` | `VDJ_CDR3_length_TRG_lineplot`; `VDJ_CDR3_length_TRD_lineplot`; `<cdr3_logo_set prefix>` | CDR3 lengths and sequence logos at selected peaks | No | Optional/supplementary |
| 6 `6_CDR3stat` | `VDJ_CDR3_length_TRG_lineplot_celltype` | Productive TRG CDR3 lengths by annotated cell type | Yes | Matching Vd1/Vd2 cell-type names and productive VDJ calls; one line per cell type; full/zoomed ranges; count CSV |
| 6 `6_CDR3stat` | `VDJ_CDR3_length_TRD_lineplot_celltype` | Productive TRD CDR3 lengths by annotated cell type | Yes | Matching Vd1/Vd2 cell-type names and productive TRDV1/TRDV2 contigs; full/zoomed ranges; shared count CSV |
| 7 `7_CDR3betweenSamples` | `shared_cdr3_between_cell_type`; `shared_cdr3_between_samples` | Pair of triangular heatmaps: shared top-100 TRD and TRG CDR3s | Review | Keep only the comparison level relevant to the story |
| 8 `8_CDR3pairedSankey` | `sankey_TRDG_within_group`; `sankey_TRDG_among_group` | TRD--TRG pairing within/across conditions | No | Optional; Sankey panels can be visually dense |
| 10 `10_CDR3paired` | `trdg_clone_dispersion_score`; `trdg_clone_dispersion_components`; `plot_rank_top10_proportion`; `plot_rank_top10_celltype_proportion`; `toprank_umap_TRDG_pair_clone` | Exact paired-clone dispersion, burden, cell-type composition, and location | Review | Keep a burden/composition panel and UMAP if paired clones are a key result; the two dispersion plots are optional |
| 10 `10_CDR3paired` | `toprank_umap_celltype`; `toprank_subset_umap_TRDG_pair_clone`; `hallmark_heatmap_top_vd2_pairs`; `hallmark_heatmap_toprank_TRDG_pair_clones`; `hallmark_heatmap_all_vd2`; `hallmark_heatmap_all_vd1` | Selected top-pair Vd2 subset and Hallmark activity | Review | Several overlapping heatmaps: retain the clone-split heatmap plus at most one broad Vd1/Vd2 view |
| 10 `10_CDR3paired` | `plot_umap_pseudotime`; `plot_umap_cellcycle`; `pseudotime_heatmap`; `hallmark_enrichment_cluster_3`; `all_seurat_celltype_toprank_heatmap_hallmark` | Top-pair Vd2 trajectory and functional programs | No | Optional specialised analysis; keep only if pseudotime is a result |

## State and condition comparisons

| Step and output directory | Figure basename(s) | What it shows | Keep? | Suggested role |
| --- | --- | --- | --- | --- |
| 9 `9_Vd1vs2` | `waterfall_<comparison>`; `waterfall_vd1_vd2_hallmark_comparisons`; `vd1_vd2_hallmark_celltype_heatmap`; `selected_hallmark_pathways_all_celltypes_heatmap`; `vd1_vd2_pairwise_marker_dotplot`; `vd1_vd2_curated_marker_dotplot`; `vd1_vd2_TRDV1_TRDV2_expression_violin`; `vd1_vd2_module_score_violin`; `zol_pan_effector_vd2_module_score_violin` | Hallmark, marker, TRDV expression, and module-score views of Vd1/Vd2 states | Yes | Consolidated Vd1/Vd2 step; each figure remains a single output |
| 9 `9_Vd1vs2` | `vd1_vd2_module_score_violin_celltype` | Functional module scores grouped by annotated cell type | Yes | Same cells and precomputed scores as the sample plot; shared cell-type factor order and colors; x labels at 60° |
| 11 `11_MSH2` | `msh2_marker_cdr3g_to_caldttfpigdrgytdklif_top10_sankey`; `msh2_marker_top_cdr3g_to_cdr3d_top10_sankey`; `msh2_marker_cdr3g_cdr3d_pairing_combined_sankey` | MSH2-associated CDR3/TRD--TRG pairing | No | Optional specialised repertoire evidence; combined Sankey supersedes its two components |
| 11 `11_MSH2` | `msh2_marker_cdr3_umap`; `msh2_marker_celltype_composition`; `msh2_marker_group_vd1_umap`; `msh2_marker_effector_activation_score`; `msh2_marker_umap_centroid_distance` | Location, composition, activation, and spatial separation of marker Vd1 cells | Review | Keep group UMAP and activation score if MSH2 is central; centroid distance is optional |
| 11 `11_MSH2` | `msh2_marker_hallmark_heatmap`; `msh2_marker_hallmark_heatmap_selected`; `msh2_marker_vs_nonmarker_hallmark_delta`; `msh2_marker_vs_effector_hallmark_delta`; `msh2_marker_vd1_gene_dotplot`; `msh2_marker_effector_gene_heatmap` | MSH2 marker-group pathways and genes | Review | Retain one pathway view and one gene view; full and selected heatmaps are redundant |
| 11 `11_MSH2` | `msh2_marker_same_sample_effector_activation_score` | MSH2_3 marker CDR3δ versus non-marker Vδ1 cells | Yes | Both require productive TRD recovery; single-sample descriptive comparison; pooled controls retained |
| 11 `11_MSH2` | `msh2_marker_vs_control_hallmark_delta` | Marker versus eligible Vδ1 Control cells from Blank/MSH2 | Yes | Non-Marker is reserved for marker-negative MSH2_3 Vδ1 cells; Naive/Effector references remain separate |
| 11 `11_MSH2` | `msh2_marker_same_sample_gene_dotplot` | MSH2_3 marker CDR3δ versus non-marker Vδ1 cells | Yes | Both require productive TRD recovery; single-sample descriptive comparison; pooled controls retained |
| 11 `11_MSH2` | `msh2_marker_same_sample_effector_gene_heatmap` | MSH2_3 marker CDR3δ versus non-marker Vδ1 cells | Yes | Both require productive TRD recovery; single-sample descriptive comparison; pooled controls retained |
| 11 `11_MSH2` | `msh2_marker_same_sample_hallmark_heatmap` | MSH2_3 marker CDR3δ versus non-marker Vδ1 cells | Yes | Both require productive TRD recovery; single-sample descriptive comparison; pooled controls retained |
| 11 `11_MSH2` | `msh2_marker_same_sample_hallmark_heatmap_selected` | MSH2_3 marker CDR3δ versus non-marker Vδ1 cells | Yes | Both require productive TRD recovery; single-sample descriptive comparison; pooled controls retained |
| 13 `13_pySCENIC_visualization` | `pyscenic_regulon_activity_heatmap_by_<group>`; `pyscenic_regulon_activity_dotplot_by_<group>`; `pyscenic_curated_tf_heatmap` | Global and curated transcription-factor regulon activity | No | Optional regulatory analysis; global regulon panels use a taller single canvas |
| 13 `13_pySCENIC_visualization` | `pyscenic_vd2_effector_regulon_dotplot`; `pyscenic_zol_foxp3_vd2_function_gene_heatmap`; `pyscenic_zol_foxp3_vd2_function_gene_dotplot`; `pyscenic_sox4_target_expression_heatmap` | Effector-Vd2 and ZOL FOXP3+/SOX4 regulatory interpretation | No | Optional specialised analysis; function-gene heatmap/dotplot are alternate views |

## Fast, low-risk pruning set

If the goal is a tighter main figure set without changing any analysis, first
hide or remove the plotting calls for these groups:

### Exact removal map (one figure per row)

Each row below is an individual figure currently marked **No**. To stop making
it, comment out or delete the matching `save_plot(...)` / `save_heatmap(...)`
call in the listed script. This leaves the analysis data and tables intact.

| Figure basename | Source code to remove/comment | Keep? |
| --- | --- | --- |
| `noise_cdr3_marked_plot` | `code/downstream/2_DataClean.R`: `save_plot(noise_marked_plot, "noise_cdr3_marked_plot", ...)` | No |
| `boxplot_umi_cdr3_top` | `code/downstream/2_DataClean.R`: `save_plot(boxplot_umi_cdr3_top, "boxplot_umi_cdr3_top", ...)` | No |
| `annotation_plot_nTRDG` | `code/downstream/2_DataClean.R`: `save_plot(annotation_plot_nTRDG, "annotation_plot_nTRDG", ...)` | No |
| `<all_seurat_2/3>_umap_group_sample` | `code/downstream/3_ClusterFiltering.R`: call to `save_group_sample_umaps(...)` | No |
| `<all_seurat_2/3>_umap_cluster_res_0_[1,2,3]` | `code/downstream/3_ClusterFiltering.R`: call to `save_cluster_umaps(...)` | No |
| `<all_seurat_2/3>_removed_cluster_highlight` | `code/downstream/3_ClusterFiltering.R`: `save_cluster_removal_plot(...)` calls | No |
| `all_seurat_2_b_cell_marker_diagnostic` | `code/downstream/3_ClusterFiltering.R`: `save_marker_feature_plot(..., "all_seurat_2_b_cell_marker_diagnostic", ...)` | No |
| `all_seurat_2_plasma_marker_diagnostic` | `code/downstream/3_ClusterFiltering.R`: `save_marker_feature_plot(..., "all_seurat_2_plasma_marker_diagnostic", ...)` | No |
| `all_seurat_3_*_diagnostic` | `code/downstream/3_ClusterFiltering.R`: both `purrr::iwalk(...)` diagnostic blocks | No |
| `VDJ_CDR3_length_TRG_lineplot` | `code/downstream/6_CDR3stat.R`: `save_plot(..., "VDJ_CDR3_length_TRG_lineplot", ...)` | No |
| `VDJ_CDR3_length_TRD_lineplot` | `code/downstream/6_CDR3stat.R`: `save_plot(..., "VDJ_CDR3_length_TRD_lineplot", ...)` | No |
| each `<cdr3_logo_set prefix>` | `code/downstream/6_CDR3stat.R`: the `for (logo_set in cdr3_logo_sets)` block | No |
| `sankey_TRDG_within_group` | `code/downstream/8_CDR3pairedSankey.R`: `save_plot(..., "sankey_TRDG_within_group", ...)` | No |
| `sankey_TRDG_among_group` | `code/downstream/8_CDR3pairedSankey.R`: `save_plot(..., "sankey_TRDG_among_group", ...)` | No |
| `plot_umap_pseudotime` | `code/downstream/10_CDR3paired.R`: `save_plot(..., "plot_umap_pseudotime", ...)` | No |
| `plot_umap_cellcycle` | `code/downstream/10_CDR3paired.R`: `save_plot(..., "plot_umap_cellcycle", ...)` | No |
| `pseudotime_heatmap` | `code/downstream/10_CDR3paired.R`: `save_heatmap(..., "pseudotime_heatmap", ...)` | No |
| `hallmark_enrichment_cluster_3` | `code/downstream/10_CDR3paired.R`: `save_plot(..., "hallmark_enrichment_cluster_3", ...)` | No |
| `all_seurat_celltype_toprank_heatmap_hallmark` | `code/downstream/10_CDR3paired.R`: `save_plot(..., "all_seurat_celltype_toprank_heatmap_hallmark", ...)` | No |
| `msh2_marker_cdr3g_to_caldttfpigdrgytdklif_top10_sankey` | `code/downstream/11_MSH2.R`: matching `save_plot(...)` call | No |
| `msh2_marker_top_cdr3g_to_cdr3d_top10_sankey` | `code/downstream/11_MSH2.R`: matching `save_plot(...)` call | No |
| `msh2_marker_cdr3g_cdr3d_pairing_combined_sankey` | `code/downstream/11_MSH2.R`: matching `save_plot(...)` call | No |
| `pyscenic_regulon_activity_heatmap_by_<group>` | `code/downstream/13_pySCENIC_visualization.R`: `save_heatmap(...)` near the global regulon section | No |
| `pyscenic_regulon_activity_dotplot_by_<group>` | `code/downstream/13_pySCENIC_visualization.R`: `save_ggplot(...)` near the global regulon section | No |
| `pyscenic_curated_tf_heatmap` | `code/downstream/13_pySCENIC_visualization.R`: matching `save_heatmap(...)` call | No |
| `pyscenic_vd2_effector_regulon_dotplot` | `code/downstream/13_pySCENIC_visualization.R`: matching `save_ggplot(...)` call | No |
| `pyscenic_zol_foxp3_vd2_function_gene_heatmap` | `code/downstream/13_pySCENIC_visualization.R`: matching `save_heatmap(...)` call | No |
| `pyscenic_zol_foxp3_vd2_function_gene_dotplot` | `code/downstream/13_pySCENIC_visualization.R`: matching `save_ggplot(...)` call | No |
| `pyscenic_sox4_target_expression_heatmap` | `code/downstream/13_pySCENIC_visualization.R`: matching `save_heatmap(...)` call | No |

1. Step 2 noise-CDR3 diagnostics and step 3 intermediate contamination-removal
   diagnostics.
2. Duplicate component panels already contained in `VDJ_combined_plots`, the
   combined Vd1/Vd2 waterfall, or a combined Sankey.
3. One of each alternate visual encoding: full vs selected Hallmark heatmap,
   heatmap vs dotplot, and clean vs statistics-labelled diversity boxplot.
4. Entire optional modules: pySCENIC (12--13), and repertoire panels if they are not part of the biological claim.

Steps 0 and 12 do not define figures; step 12 runs pySCENIC and step 13 renders
its figures.

## Additional sample-level Hallmark views

Original heatmaps are retained. These single-file companions show mean AUCell
per sample × population, followed by pathway-wise z-scoring. They are descriptive
sample-level summaries, not RNA-count pseudobulk DE tests. The configurable
minimum is 20 cells; excluded small aggregates remain in the audit CSVs.

| Step and output directory | Figure basename | What it shows | Keep? | Suggested role |
| --- | --- | --- | --- | --- |
| 9 `9_Vd1vs2` | `vd1_vd2_hallmark_celltype_heatmap_pseudobulk` | All Hallmark pathways per sample × cell type | Yes | Sample-resolved companion |
| 9 `9_Vd1vs2` | `selected_hallmark_pathways_all_celltypes_heatmap_pseudobulk` | Selected pathways per sample × cell type | Yes | Compact pathway selection |
| 10 `10_CDR3paired` | `hallmark_heatmap_top_vd2_pairs_pseudobulk` | Top-pair subset per sample × cell type | Yes | Original selected cells retained |
| 10 `10_CDR3paired` | `hallmark_heatmap_toprank_TRDG_pair_clones_pseudobulk` | Top paired clones per sample × clone × cell type | Yes | Missing combinations are not zero-filled |
| 10 `10_CDR3paired` | `hallmark_heatmap_all_vd2_pseudobulk` | Vδ2 cells per sample × cell type | Yes | Sample-resolved Vδ2 activity |
| 10 `10_CDR3paired` | `hallmark_heatmap_all_vd1_pseudobulk` | Vδ1 cells per sample × cell type | Yes | Sample-resolved Vδ1 activity |
| 10 `10_CDR3paired` | `all_seurat_celltype_toprank_heatmap_hallmark_pseudobulk` | Final top-ranked subset per sample × cell type | Yes | Companion to final compact overview |
| 11 `11_MSH2` | `msh2_marker_hallmark_heatmap_pseudobulk` | All pathways per sample × original marker group, plus MSH2_3 non-marker | Yes | Additional control overlaps existing groups; no independent-replicate inference |
| 11 `11_MSH2` | `msh2_marker_hallmark_heatmap_selected_pseudobulk` | Selected pathways with the same additional control | Yes | Includes MSH2_3 Vδ1 cells with other productive TRD sequences regardless of Naive/Effector labels |

## Additional depth-standardized repertoire results

Existing step-6 outputs are retained. These new figures sample unique cells,
retain all associated distinct CDR3 memberships, and keep the marker CDR3δ.
The minimum cell count and common depths are editable in the step parameters.
Subsampling repeats represent sampling variation, not biological replicates.

| Step and output directory | Figure basename | What it shows | Keep? | Suggested role |
| --- | --- | --- | --- | --- |
| 6 `6_CDR3stat` | `TCR_diversity_eligible_cell_counts` | Unique eligible cells by sample and receptor type, with common sampling depths | Yes | Audit sampling effort and paired-receptor recovery |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_full_vs_rarefied` | Full versus standardized richness, Shannon, Gini, and maximum clone fraction | Yes | Each point is one sample; intervals summarize cell-subsampling variation |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_rarefied_boxplot` | All cells: sampling-only richness, Shannon, and Gini | Yes | Boxes summarize biological sample medians at common depth; one point per sample |
| 6 `6_CDR3stat` | `all_seurat_4_umap_vd12_vg49` | Final-cell Vδ1/Vδ2/Vγ9/Vγ4 presence UMAPs | Yes | Moved from step 4; grey negatives, bright positives drawn last; fixed coordinates |
| 6 `6_CDR3stat` | `Unexpanded_Vd1_Vd2_CDR3_diversity` | VDJ-defined Unexpanded Vδ1 versus Vδ2 richness, Shannon, and Gini | Yes | Productive TRDV1-only versus TRDV2-only; dual-call cells excluded; matched samples, common depths, 200-cell minimum; membership/depth CSVs |
| 6 `6_CDR3stat` | `TCR_sample_Vd1_Vd2_proportions` | Sample-specific Vδ1/Vδ2 cell proportions | Yes | Productive TRDV1/TRDV2 contigs classify unique final cells; both-call and neither-call cells reported separately; CSV also gives proportions among single-lineage cells |
| 6 `6_CDR3stat` | `Unexpanded_AB3_Vd1_shared_CDR3_heatmap` | Shared productive TRDV1 CDR3δ sequences across Unexpanded and AB3 | Yes | Exact contig counts printed; color shows cell frequency; top 30 by maximum sample frequency, all shared sequences in CSV |
| 7 `7_CDR3betweenSamples` | `shared_cdr3_between_samples_percent` | Directional top-N CDR3 overlap percentages for TRD/TRG | Yes | TRD lower matrix half / TRG upper matrix half; square cells split upper-left shared/row A, lower-right shared/column B; full counts/denominators in CSV |
| 7 `7_CDR3betweenSamples` | `Unexpanded_culture_shared_TRD_TRG_pair_dodge_barplot` | Two directional paired-clone sharing percentages for Unexpanded versus Blank/AB3/ZOL/PAN/MSH2 | Yes | Vδ1/Vδ2 panels; pooled distinct pairs; shared/Unexpanded and shared/culture denominators; exact counts in CSV |
| 7 `7_CDR3betweenSamples` | `Unexpanded_culture_shared_TRD_TRG_pair_dodge_barplot_selected` | Selected baseline-sharing comparisons: Vδ1 AB3/PAN; Vδ2 ZOL/PAN | Yes | Same observed paired-clone percentages as full plot; lineage-specific culture axes and exact counts CSV |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_samples_heatmap` | Shared paired CDR3δ–CDR3γ clones across samples | Yes | Top 20 shared pairs; color = paired-cell frequency, text = cells; full observed-pair CSV |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_samples_upset` | Exact paired-clone intersections across samples | Yes | Top 40 intersections including unique clones; all intersections in CSV |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_groups_heatmap` | Shared paired CDR3δ–CDR3γ clones across groups | Yes | Top 20 shared pairs; color = paired-cell frequency, text = cells; full observed-pair CSV |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_groups_upset` | Exact paired-clone intersections across groups | Yes | Top 40 intersections including unique clones; all intersections in CSV |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_samples_heatmap_Vd1` | Vd1 productive VDJ-defined paired-clone sharing across samples | Yes | Same pair eligibility and display limits as combined analysis; both-call cells excluded; full lineage CSVs |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_samples_upset_Vd1` | Vd1 productive VDJ-defined paired-clone sharing across samples | Yes | Same pair eligibility and display limits as combined analysis; both-call cells excluded; full lineage CSVs |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_groups_heatmap_Vd1` | Vd1 productive VDJ-defined paired-clone sharing across groups | Yes | Same pair eligibility and display limits as combined analysis; both-call cells excluded; full lineage CSVs |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_groups_upset_Vd1` | Vd1 productive VDJ-defined paired-clone sharing across groups | Yes | Same pair eligibility and display limits as combined analysis; both-call cells excluded; full lineage CSVs |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_samples_heatmap_Vd2` | Vd2 productive VDJ-defined paired-clone sharing across samples | Yes | Same pair eligibility and display limits as combined analysis; both-call cells excluded; full lineage CSVs |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_samples_upset_Vd2` | Vd2 productive VDJ-defined paired-clone sharing across samples | Yes | Same pair eligibility and display limits as combined analysis; both-call cells excluded; full lineage CSVs |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_groups_heatmap_Vd2` | Vd2 productive VDJ-defined paired-clone sharing across groups | Yes | Same pair eligibility and display limits as combined analysis; both-call cells excluded; full lineage CSVs |
| 7 `7_CDR3betweenSamples` | `paired_clonotype_groups_upset_Vd2` | Vd2 productive VDJ-defined paired-clone sharing across groups | Yes | Same pair eligibility and display limits as combined analysis; both-call cells excluded; full lineage CSVs |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_rarefied_boxplot_Vd1` | Vδ1 cells: sampling-only richness, Shannon, and Gini | Yes | Boxes summarize biological sample medians at common depth; one point per sample |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_rarefied_boxplot_Vd2` | Vδ2 cells: sampling-only richness, Shannon, and Gini | Yes | Boxes summarize biological sample medians at common depth; one point per sample |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_rarefied_ratio_to_unexpanded` | All cells: richness, Shannon, and Gini ratios to Unexpanded | Yes | One point per culture sample; denominator is the mean of eligible Unexpanded sample medians for the same receptor and metric |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_rarefied_ratio_to_unexpanded_Vd1` | Vδ1: richness, Shannon, and Gini ratios to Unexpanded | Yes | One point per culture sample; denominator is the mean of eligible Unexpanded sample medians for the same receptor and metric |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_rarefied_ratio_to_unexpanded_Vd2` | Vδ2: richness, Shannon, and Gini ratios to Unexpanded | Yes | One point per culture sample; denominator is the mean of eligible Unexpanded sample medians for the same receptor and metric |
| 6 `6_CDR3stat` | `TCR_diversity_rarefaction_curves` | Sample-level metric curves across sampled cell numbers | Yes | Assess depth sensitivity; exact single-TRD/single-TRG pairs shown separately |

## Lineage-specific depth-standardized repertoire results

Pooled results remain available. Vδ1/Vδ2 assignments use annotated cell types,
independently of treatment. Samples and conditions with inadequate cells are
omitted only from the relevant standardized lineage comparison and recorded
in the lineage eligibility tables. Full-data results and curves remain.

| Step and output directory | Figure basename | What it shows | Keep? | Suggested role |
| --- | --- | --- | --- | --- |
| 6 `6_CDR3stat` | `TCR_diversity_eligible_cell_counts_Vd1` | Per-sample Vδ1 receptor-bearing cells and common depths | Yes | Identifies insufficient Vδ1 samples |
| 6 `6_CDR3stat` | `TCR_diversity_eligible_cell_counts_Vd2` | Per-sample Vδ2 receptor-bearing cells and common depths | Yes | Identifies insufficient Vδ2 samples |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_full_vs_rarefied_Vd1` | Vδ1 full versus equal-cell-depth metrics | Yes | Includes only qualifying samples/conditions in the standardized comparison |
| 6 `6_CDR3stat` | `TCR_diversity_clonality_full_vs_rarefied_Vd2` | Vδ2 full versus equal-cell-depth metrics | Yes | Uses separate Vδ2 depths |
| 6 `6_CDR3stat` | `TCR_diversity_rarefaction_curves_Vd1` | Vδ1 sample-level depth-sensitivity curves | Yes | Retains descriptive curves for low-count samples |
| 6 `6_CDR3stat` | `TCR_diversity_rarefaction_curves_Vd2` | Vδ2 sample-level depth-sensitivity curves | Yes | Retains descriptive curves for low-count samples |

| Step | Figure | Keep? | Description |
| --- | --- | --- | --- |
| 2 | `TCR_PCA_comparison_group` | Keep | Matched UMAPs with TCR variable genes excluded/included, colored by group. |
| 2 | `TCR_PCA_comparison_sample_name` | Keep | Matched UMAPs with TCR variable genes excluded/included, colored by sample. |
| 2 | `umap_doublet_before_TRD_TRG_filter` | Keep | Doublet class and score after mitochondrial QC, before both receptor rules. |
| 2 | `umap_doublet_after_TRD_TRG_filter` | Keep | Doublet class and score after both receptor rules; also exported as `umap_doublet`. |
| 3 | `all_seurat_2_contamination_marker_dotplot` | Keep | All clusters at the first filtering resolution; T-cell, B-cell and plasma markers; removal IDs labeled. |
| 3 | `all_seurat_3_contamination_marker_dotplot` | Keep | All reclustered clusters at the second filtering resolution; T-cell and contaminant marker panels; removal IDs labeled. |
| 4 | `all_seurat_4_marker_dotplot_res_0_1` | Keep | Cell-type marker panels across resolution 0.1 clusters; dot size is percent expressing and color is scaled mean expression. |
| 4 | `all_seurat_4_marker_dotplot_res_0_2` | Keep | Cell-type marker panels across resolution 0.2 clusters; dot size is percent expressing and color is scaled mean expression. |
| 4 | `all_seurat_4_marker_dotplot_res_0_3` | Keep | Cell-type marker panels across resolution 0.3 clusters; dot size is percent expressing and color is scaled mean expression. |
| 4 | `all_seurat_4_marker_dotplot_res_0_4` | Keep | Cell-type marker panels across resolution 0.4 clusters; dot size is percent expressing and color is scaled mean expression. |
| 4 | `all_seurat_4_marker_dotplot_res_0_5` | Keep | Cell-type marker panels across resolution 0.5 clusters; dot size is percent expressing and color is scaled mean expression. |
| 1 | `filter_stage_01_initial_sample_exclusion_removed_by_sample` | Keep | Sample origins of excluded cells, with counts and percentages. |
| 2 | `filter_stage_02_sample_inclusion_recheck_step2_removed_by_sample` | Keep | Sample origins of removals at the inclusion recheck; explicitly shows zero removals when appropriate. |
| 2 | `filter_stage_03_percent_mt_cutoff_removed_by_sample` | Keep | Sample origins of mitochondrial-QC removals. |
| 2 | `filter_stage_04_require_TRD_or_TRG_removed_by_sample` | Keep | Sample origins of removals with neither productive chain. |
| 2 | `filter_stage_05_limit_TRD_TRG_chains_removed_by_sample` | Keep | Sample origins of excessive-chain-count removals. |
| 3 | `filter_stage_06_sample_inclusion_recheck_step3_removed_by_sample` | Keep | Sample origins of inclusion-recheck removals. |
| 3 | `filter_stage_07_remove_clusters_10_11_removed_by_sample` | Keep | Sample origins of first-round cluster removals; basename follows configured IDs. |
| 3 | `filter_stage_08_remove_cluster_10_removed_by_sample` | Keep | Sample origins of second-round cluster removals. |
| 4 | `all_seurat_4_TRDV1_TRDV2_expression_violin_celltype` | Keep | Normalized TRDV1/TRDV2 expression by final cell type, including zero-expression cells. |
| 4 | `all_seurat_4_TRDV1_TRDV2_expression_violin_cluster_res_0_1` | Keep | TRDV1/TRDV2 expression by resolution 0.1 clusters. |
| 4 | `all_seurat_4_TRDV1_TRDV2_expression_violin_cluster_res_0_2` | Keep | TRDV1/TRDV2 expression by resolution 0.2 clusters. |
| 4 | `all_seurat_4_TRDV1_TRDV2_expression_violin_cluster_res_0_3` | Keep | TRDV1/TRDV2 expression by resolution 0.3 clusters. |
| 4 | `all_seurat_4_TRDV1_TRDV2_expression_violin_cluster_res_0_4` | Keep | TRDV1/TRDV2 expression by resolution 0.4 clusters used for annotation. |
| 4 | `all_seurat_4_TRDV1_TRDV2_expression_violin_cluster_res_0_5` | Keep | TRDV1/TRDV2 expression by resolution 0.5 clusters. |

| Step | Figure | Keep? | Description |
| --- | --- | --- | --- |
| 13 | `pyscenic_four_tf_sample_activity` | Keep | NFATC1/NR3C1/IRF1/TFDP1 sample × cell-type regulon activity, standardized within TF. |
| 13 | `pyscenic_four_tf_target_pathway_enrichment` | Keep | Motif-pruned target enrichment in Hallmark/custom pathways with global BH correction. |
| 13 | `pyscenic_four_tf_pathway_association_full` | Keep | Within-cell-type correlations of sample-mean regulon and pathway AUCell scores. |
| 13 | `pyscenic_four_tf_pathway_association_target_excluded` | Keep | Same associations after excluding that TF's targets from each pathway score. |
| 13 | `pyscenic_four_tf_pathway_association_cycle_adjusted` | Keep | Conditional sensitivity figure: target-excluded associations adjusted for S/G2M scores. |

| Step | Figure | Keep? | Description |
| --- | --- | --- | --- |
| 9 | `cellcycle_phase_percent_by_celltype` | Keep | G1/S/G2M percentages within each final cell type; denominator is all cells of that type. |
| 9 | `cellcycle_celltype_percent_by_phase` | Keep | Cell-type composition within each cell-cycle phase; denominator is all cells in that phase. |

Cell-cycle count tables: `table/cellcycle_celltype_phase_counts.csv` and `table/cellcycle_celltype_phase_counts_by_sample.csv` (under the configured step-9 table directory). Both include counts, phase and cell-type denominators, and percentages for both directions. Missing phase/type labels are explicit. Figures pool final annotated cells across samples; per-sample tables retain sample-level proportions.

| Step | Figure | Keep? | Description |
| --- | --- | --- | --- |
| 9 | `energy_metabolism_gene_dotplot_celltype` | Keep | SeuratExtend DotPlot2 of 40 gene entries for oxidative phosphorylation, fatty-acid metabolism, glycolysis and mTORC1 response across all final cell types. Size: percent expressing; color: expression z-score. |

Edit `energy_metabolism_gene_sets` and `energy_metabolism_assay` in step 9's Rscript or Rmd. One complete figure contains four pathway panels, with gene names on rows and cell-type labels rotated 60 degrees. `table/energy_metabolism_gene_availability.csv` records requested pathway/gene membership and presence in the selected assay. This gene panel complements the existing Hallmark pathway-score heatmaps.

| Step | Figure | Keep? | Description |
| --- | --- | --- | --- |
| 9 | `zol_pan_effector_vd2_module_gene_dotplot` | Keep | SeuratExtend dotplot of every available gene in `zol_pan_module_gene_sets`, grouped by the configured ZOL/PAN Vd2 cell types and faceted by the seven functional modules. |

This expression dotplot complements `zol_pan_effector_vd2_module_score_violin`. Dot size shows percent expressing and color shows expression z-score. Edit `zol_pan_module_gene_sets`, `zol_pan_module_cell_types` and `zol_pan_module_assay` in the step-9 Rscript/Rmd. Requested/missing genes are recorded in `table/zol_pan_module_gene_availability.csv`.

MSH2 comparison controls include eligible Vδ1 cells from Blank/MSH2 outside the marker sample, with Naive/Effector reference states kept separate. Pre-activated Vδ1 cells from other groups are labeled `Other pre-activated Vδ1`, with their own color and summary group; they are excluded from the Control contrast. In `msh2_marker_group_vd1_umap`, marker-sample cells without recovered productive TRD are displayed as `No TRD MSH2_3`; they retain unknown analysis-group membership and are not relabeled as Non-Marker controls.

| Step | Figure | Keep? | Description |
| --- | --- | --- | --- |
| 11 | `msh2_marker_cdr3_detection_by_sample_barplot` | Keep | Two panels for marker CDR3δ and its most frequent paired CDR3γ, restricted to Blank_3, AB3_3, PAN_3 and MSH2_3. Labels show positive cells / productive-TRD or productive-TRG cells and percent; zeros remain explicit. |

`table/msh2_marker_cdr3_detection_by_sample.csv` preserves complete per-sample delta counts. `msh2_marker_cdr3_detection_selected_samples.csv` stores both chains for the four displayed samples; each uses its own productive-chain cell denominator. `msh2_marker_dominant_cdr3g_selection.csv` records the selected gamma, pair-cell count, tie count and selection rule. The dominant gamma is chosen by the number of final cells with one productive marker TRD sequence and one productive TRG sequence, pooled before the display-sample restriction; ties use lexical sequence order. The gamma panel counts that sequence regardless of its delta partner. All final cell types are included, and cells are counted once per sequence regardless of contig multiplicity. Zero means not detected at observed depth; unavailable samples or a missing unambiguous gamma partner are explicitly marked rather than reported as zero. Edit `msh2_marker_detection_samples`, `msh2_marker_cdr3`, `msh2_same_sample_name` and `msh2_marker_pbmc_reference_sample` in the step-11 Rscript/Rmd.

| Step | Figure | Keep? | Description |
| --- | --- | --- | --- |
| 11 | `msh2_marker_pairing_counts_barplot` | Keep | Marker-only CDR3δ summary: number of distinct γ–δ pairs, cells carrying the marker δ, cells with an unambiguous pair, and cell counts for every CDR3γ partner in one complete figure. |

`table/msh2_marker_pairing_counts_{summary,pairs,pair_cells,membership}.csv` records marker-positive cell totals, distinct amino-acid sequence pairs, partner counts/percentages, cell membership, missing-γ cells and ambiguous multi-chain cells. All final annotated samples/cell types are pooled. Cell abundance includes every productive-TRD marker-positive cell, counted once. Pairing requires exactly one distinct productive TRD CDR3 and one distinct productive TRG CDR3 per cell; repeated contig rows do not inflate counts, and ambiguous cells do not generate Cartesian-product pairs. Partner percentages use all marker-positive cells as the denominator, so they can sum to less than 100%. All partners remain in one figure, with no top-N truncation or chunked exports. Existing Sankey figures are retained.

| Step | Figure | Keep? | Description |
| --- | --- | --- | --- |
| 11 | `msh2_marker_nonmarker_vd1_umap` | Keep | Marker cells in red and same-sample Non-Marker cells in purple; every remaining Vδ1 cell is grey and drawn first. Fixed UMAP coordinates, legend retained, no on-plot labels. |

The highlight view uses the existing Marker/Non-Marker comparison assignments without modifying them. Grey includes Naive/Effector references, Control, other pre-activated Vδ1 cells, and cells with unresolved TRD recovery. Non-Marker remains restricted to MSH2_3 Vδ1 cells with recovered productive TRD lacking the marker sequence. Vδ2 cells are excluded from this view; the existing full comparison-group UMAP is retained.

`msh2_marker_vd1_gene_dotplot` uses the shared SeuratExtend `DotPlot2` style (dot area for percent expressing, fill for expression z-score), with genes on rows and MSH2 comparison groups on columns. The added Naive/memory panel contains CCR7, SELL, IL7R, TCF7, LEF1, LTB, BACH2 and MAL. These are dotplot genes only and are excluded from the effector activation score. Group labels rotate 60 degrees, facet backgrounds/borders remain blank, and the complete figure height grows with the configured marker list. The shared implementation is `lib/utils/plot_grouped_gene_dotplot.R` in both workflows; step-9 dotplots use the same helper.
