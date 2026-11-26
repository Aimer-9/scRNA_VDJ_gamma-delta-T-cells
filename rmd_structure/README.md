# R Markdown downstream workflow

This is a parallel implementation of analysis steps 1–13. The existing
`code/downstream/` scripts remain available. The new Rmds call functions from
this directory's `lib/`; they do not execute the old numbered scripts.

## Edit a step

Every Rmd has a **parameters** chunk near the top. Edit its `step_params`
settings before knitting:

- Input/output paths, seed, sample exclusions, group/sample labels, and palettes.
- Receptor cutoffs, PCA dimensions, clustering resolutions, and removal IDs.
- The cluster-to-cell-type map in step 4.
- Marker/module gene lists, pathways, comparisons, and candidate receptor settings.
- Optional `hallmark_gene_sets` and `cell_cycle_features` replacements. Leave
  them `NULL` to use package-supplied gene sets, or provide named gene lists.
- `figure_overrides`: width and height in inches for named figure basenames.
  A `NULL` dimension retains that figure's automatic sizing. Additional named
  overrides can be added for figures whose names are generated dynamically.
- `publication_font_size`, `publication_title_size`, and optional font family.

For example, change `max_trd_chains <- 1` in step 2's parameter chunk, or edit
`annotation_cluster_map` in step 4. Data-affecting edits require
`rebuild_data <- TRUE` for that step and the dependent downstream steps.
Marker tables have their own `rebuild_markers` switch, defaulting to `FALSE`.

Step 1 has a separate `force_soupx` switch. To repair a checkpoint whose cell
counts disagree with the pre-exclusion table, set `rebuild_data <- TRUE` in
step 1 and leave `force_soupx <- FALSE`. Existing SoupX matrices are restricted
to the current sample's filtered GEX barcodes, without repeating correction.
If a cache lacks current cells, step 1 stops and requests `force_soupx <- TRUE`.
Then rebuild step 2 and dependent steps so their checkpoints use these cells.

Step 2 can also recover an existing pre-filter checkpoint containing extra
cells. It verifies the current per-sample filtered GEX barcode files against
the original-count table and requires every expected cell to be present.
Only verified extra cells are removed, before doublet scoring and stage 2
statistics. The input RDS is preserved; corrected step-2 results are saved.
The `2_DataClean_checkpoint_alignment_samples.csv` and
`2_DataClean_checkpoint_alignment_removed_cells.csv` files record the counts
and exact removed barcodes. Set `cellranger_dir` in step 2 to the same input
directory used in step 1. Missing cells or changed original counts still stop
the workflow and require rebuilding step 1.

Step 2 retains cells with finite `percent.mt <= max_percent_mt` (default 20%).
Exactly 20% passes; missing/nonfinite values are removed and explicitly audited.
Doublet scoring and the first QC violin use all included pre-QC cells. The
mitochondrial cutoff then runs before either receptor filter, with a new
post-mitochondrial QC violin. Per-cell removals are saved in
`2_DataClean_percent_mt_removed_cells.csv`; the filtering CSV records stage 3,
the numerical cutoff, before/after counts, stage removal percentages, and
cumulative retention. Receptor filters are stages 4–5; cluster filtering uses
stages 6–8. Older step-2 checkpoints without this completed policy are rebuilt
when step 2 runs. Downstream checkpoints must be rebuilt to propagate removals.

All relative input and run-directory paths are interpreted from
`rmd_structure/`. The default input metadata is `../code/config/samples.csv`.
The default Cell Ranger directory is `../output/cellranger_output`; edit it
in step 1 if your inputs live elsewhere.

Step 6 retains its original repertoire results and adds cell-based rarefaction.
The parameters `rarefaction_repeats` (100), `rarefaction_min_cells` (100),
`rarefaction_curve_points` (10), and optional named `rarefaction_depths` are
editable in `06_CDR3stat.Rmd`. Automatic common depths are chosen separately
for TRD, TRG, and exact unambiguous TRD–TRG pairs. Sampling is without replacement
at the barcode level, keeps all distinct same-chain memberships, retains the
marker CDR3δ sequence, and restores the original RNG state. New
audit/full/replicate/summary/standardized tables use the
`tcr_diversity_rarefaction_` prefix. They distinguish unique cells from
cell–CDR3 memberships; the original `total_cells` column is left unchanged.

New figures show eligible-cell counts, full versus rarefied metrics, and
rarefaction curves. Subsampling bands are not biological confidence intervals;
the new figures do not test repeated draws as replicates. Gini retains the
legacy boundary of zero for a single observed clone, so Shannon and maximum
clone fraction are also displayed. Optional `rarefaction_coverage` uses `iNEXT`
to compare Hill diversity at a common observed coverage, using cells with one
unambiguous clone per receptor type. q=1 is exp(Shannon) and q=2 is inverse
Simpson. Missing optional dependencies or estimation failures are recorded in
`tcr_diversity_rarefaction_coverage_status.csv` and do not stop core rarefaction.
Install `iNEXT` in the analysis R library to enable that branch.

Step 6 also adds separate Vδ1/Vδ2 analyses by sample. Lineage identity comes
from the existing cell-type annotations, using the editable `vd1_cell_types`
and `vd2_cell_types` lists. Original pooled analyses remain available. Each
lineage has independent common depths; optional overrides are provided in
`rarefaction_lineage_depths`, for example
`list(Vd1=c(TRD=500L), Vd2=c(TRD=1000L))`. All conditions are evaluated by default;
use `rarefaction_lineage_groups` to focus on selected conditions. A low-count
sample is excluded only from the relevant lineage/receptor comparison. Groups
with no eligible samples are omitted from standardized plots. The editable
`rarefaction_lineage_min_samples_per_group` defaults to 1 for descriptive views;
raising it to 2 or 3 excludes conditions with fewer qualifying samples before
choosing common depths. No repeated subsampling draw becomes a biological
replicate. Zero-cell strata are explicitly audited, with undefined diversity.

New tables use `tcr_diversity_rarefaction_Vd1_` / `_Vd2_` prefixes and new figures
use `_Vd1` / `_Vd2` suffixes. Cell assignments are recorded in
`tcr_diversity_rarefaction_lineage_cell_membership.csv`; the combined condition
audit is `tcr_diversity_rarefaction_lineage_group_eligibility.csv`. The sample
eligibility tables record unique cells, membership counts, chosen depths,
qualifying sample counts per condition, and exclusion reasons.

## Render

Hallmark heatmaps in steps 9, 10, and 11 retain their original outputs and add
a `_pseudobulk` companion. These companions average per-cell AUCell scores
within each sample × population (cell type, clone × cell type, or marker group),
then z-score pathways across the displayed columns. They are descriptive
sample-level summaries, not summed RNA-count differential-expression tests.
Absent combinations remain absent. Each Rmd exposes
`hallmark_pseudobulk_min_cells` (default 20); smaller aggregates are retained in
the audit tables but excluded from the companion figure. Output tables include
`_columns.csv` (sample, condition, population, cell count, and inclusion),
`_mean_auc.csv`, and `_zscore.csv`. Original figures retain their names; new
figures remain single files in PNG/PDF/SVG with square tiles and rotated labels.

Step 11 adds an independent `MSH2_3 non-marker` population to both new Hallmark
companions. Its members are Vδ1 cells from `msh2_same_sample_name` with another
productive TRD sequence and no `msh2_marker_cdr3`. Cells without productive TRD
are recorded as unknown, rather than negative. Naive/Effector membership does
not prevent inclusion in this additional control; existing groups and pooled
controls remain unchanged, so memberships can overlap. Edit the sample and
label in the step-11 Rmd. Additional tables record exact control membership,
within-sample gene-expression fold changes, and mean AUCell differences. These
single-sample comparisons do not produce biological-replicate p-values.

```bash
# Full core workflow: steps 1–11, using one run directory.
Rscript rmd_structure/render.R --all --run-dir runs/my_analysis

# One step, reading its prerequisites from that run.
Rscript rmd_structure/render.R --step 3 --run-dir runs/my_analysis

# Optional regulon inference and visualization after the core steps.
Rscript rmd_structure/render.R --all --include-pyscenic --run-dir runs/my_analysis
Rscript rmd_structure/render.R --step 12 --run-dir runs/my_analysis
Rscript rmd_structure/render.R --step 13 --run-dir runs/my_analysis

# Parse chunks and inspect inputs/packages before an actual run.
Rscript rmd_structure/render.R --all --check --run-dir runs/my_analysis
```

The renderer overrides only `run_dir`; scientific choices come from each Rmd.
Without `--run-dir`, batch rendering uses a timestamped directory under `runs/`.
Direct **Knit** rendering defaults to `runs/default`, so individually knitted
steps share their inputs and outputs. Use the same run directory and default
seed `1234` in related steps.

Each step runs in a separate R process. Missing upstream files produce an
explicit error; selecting a step does not automatically run its predecessors.
The runner stops at a failed step and records its log and status.
HTML reports contain foldable code, effective parameters, table previews,
figure previews, and links to complete CSV/PDF/SVG outputs.

## Checkpoints and figures

Default settings are `execute_analysis = TRUE`, `rebuild_data = FALSE`, and
`redraw_figures = TRUE`. Existing nonempty data files are reused where that
stage has checkpoints. SoupX, doublet scores, retained-cell PCA/UMAP,
cluster-filtered objects, annotations, paired receptors, and Hallmark scores
have reusable checkpoints. Plotting can still require reading large inputs
and calculating plot-specific summaries.

Set `redraw_figures = FALSE` to reuse a completed step's outputs as a report.
Set `execute_analysis = FALSE` to display available outputs without requiring
upstream data or analysis packages. No provenance, hash validation, or knitr
computation cache is used. File-existence checks cannot detect changed
parameters: rebuild affected steps explicitly after edits.

Each logical figure stays in one PNG, PDF, and SVG. Dense figures may exceed
A4 dimensions to keep labels readable; the HTML report shows scaled previews
and links to full vector exports. Figures are not divided into numbered parts.

## Steps and handoffs

| Step | Analysis | Main dependency |
| --- | --- | --- |
| 1 | Cell Ranger reading, pre-exclusion audit, SoupX | Cell Ranger outputs and sample CSV |
| 2 | Doublet scoring, receptor filtering, PCA/UMAP | Step 1 |
| 3 | Cluster diagnostics and filtering | Step 2 |
| 4 | Cell annotation | Step 3 and step-1 VDJ statistics |
| 5 | VDJ gene usage and annotated contigs | Steps 1 and 4 |
| 6 | CDR3 statistics, retaining marker CDR3δ | Steps 4 and 5 |
| 7 | CDR3 sharing | Steps 4 and 5 |
| 8 | Paired CDR3/Sankey | Step 5 |
| 9 | Vd1/Vd2 Hallmark and module comparisons | Step 4 |
| 10 | Paired clone and trajectory analysis | Steps 4 and 8 |
| 11 | MSH2 candidate analysis | Steps 4 and 5 |
| 12 | Optional pySCENIC inference | Step 4 and external references |
| 13 | Optional regulon visualization | Steps 4 and 12 |

Artifacts retain the existing RDS/table filenames and figure basenames, under:

```text
runs/my_analysis/
  rds/           # Step handoffs and analysis checkpoints
  table/         # Full CSVs, filtering statistics, TCR exclusion lists
  figures/       # One subdirectory per step
  reports/       # HTML reports and their assets
  logs/          # One log per rendered step
  soupx/         # Per-sample SoupX matrices and diagnostics
  pyscenic_10k/  # Optional Python workflow products
  run_summary.tsv
```

Step 3 also saves `all_seurat_2_clustered.rds` for redraws of pre-removal
diagnostics. Review its removal IDs and the step-4 annotation map after
changing clustering settings or TCR-exclusion policy. Absent removal IDs and
unmapped annotation clusters are errors rather than silent selections.

## Libraries and dependencies

`lib/bootstrap.R` handles paths, isolated parameter scopes, execution, and
report display. `lib/utils/` contains reusable I/O, metadata, filtering and
plotting helpers, each in its own function-named file. `lib/settings/` holds
the versioned TCR feature policy. `lib/steps/<step>/` contains that step's
individual helper files, `run_analysis.R`, and (where supported)
`redraw_saved_outputs.R`. The top-level `lib/steps/NN_Name.R` files are thin
runners; their settings stay in the Rmd parameters chunks. Each step scope
loads shared utilities and only that step's functions. Sourcing these R libraries
does not start an analysis, attach packages, clear the workspace, or change
the working directory. Analysis packages are loaded when a step executes. Update the complete `lib/`
tree together with the Rmds and thin runners when transferring this workflow;
the former `lib/shared/` bundle directory has been replaced by `utils/`,
`settings/` and the per-step function directories.

Rendering requires R packages `rmarkdown`, `knitr`, `htmltools`, and Pandoc.
Install/configure Pandoc before running expensive steps. RStudio supplies
Pandoc in many installations; otherwise install a system/portable Pandoc and
set `RSTUDIO_PANDOC` to the directory containing its executable.
Use the existing project R environment for Seurat and other analysis packages;
`--check` reports missing packages by step.

Step 12 needs a separate pySCENIC Python environment. Its environment
definition and helpers are under `lib/pyscenic/`. Edit the TF-list, ranking
database, motif annotation, and Python executable paths in `12_pySCENIC.Rmd`.

## Verification

```bash
Rscript rmd_structure/tests/run.R
```

Tests cover parameter propagation, source-only library loading, filtering and
repertoire calculations, TCR feature retention, and small HTML rendering with
checkpoint reuse. Seurat and HTML tests require Seurat and Pandoc respectively.
The HTML fixture uses synthetic data, not the full single-cell dataset.
Run full-data analyses on a machine with sufficient memory.

Step 2 also runs a matched TCR sensitivity analysis by default (`compare_tcr_pca <- TRUE`
in `02_DataClean.Rmd`). Both branches use the same retained cells, normalized RNA,
initial variable-feature selection, PCA dimension count, UMAP dimensions, and random
seed. The included branch allows TCR genes selected as variable features; the excluded
branch removes the versioned TCR set. Paired UMAP figures are colored by group and
sample. The primary `all_seurat_2.rds` and subsequent steps keep using TCR-excluded PCA.
Both sets of PCA/UMAP reductions, metadata, settings and feature lists are saved in
`rds/2_DataClean_TCR_PCA_comparison.rds`, without duplicating the RNA matrix.
The `2_DataClean_*embeddings.csv`, `2_DataClean_*PCA_loadings.csv`, and
`2_DataClean_TCR_PCA_feature_comparison.csv` tables support later comparison.
This comparison describes sensitivity of the step-2 embedding; it does not rerun
later clustering or cell annotation under the included-gene branch.

Step 2 exports `umap_doublet_before_TRD_TRG_filter` after mitochondrial QC and
before either receptor rule, and `umap_doublet_after_TRD_TRG_filter` after both
receptor rules. Each figure contains predicted class and doublet-score panels.
The existing `umap_doublet` basename remains an alias of the after-filter view.
Both views use the original pre-filter doublet predictions and shared score
color limits. PCA/UMAP are fitted separately using the same seed, dimensions,
and TCR variable-feature exclusion policy; coordinates across views are not
aligned. Before-filter reductions and metadata are saved without RNA matrices in
`rds/2_DataClean_before_TRD_TRG_filter_reductions.rds`.

Step-3 filtering diagnostics include `all_seurat_2_contamination_marker_dotplot`
(round 1, default resolution 0.3) and `all_seurat_3_contamination_marker_dotplot`
(round 2, default resolution 0.2). Rows show all clusters, with configured removal
IDs labeled `[remove]`. Columns combine the editable marker panels with T-cell
reference genes (`t_cell_reference_markers`). Dot size shows percent expressing;
color shows scaled mean normalized RNA expression. Each round produces one
complete figure and a matching CSV in `table/`. Missing genes are skipped and
repeated genes appear once, under their first panel. These summaries support
review of the removal rules; they do not automatically classify contamination
or establish that individual cells coexpress both lineages. Cached redraws in
`03_ClusterFiltering.Rmd` also generate these plots without repeating clustering.

Step 4 diagnoses clustering at resolutions 0.1, 0.2, 0.3, 0.4 and 0.5
(`cluster_resolutions` in `04_cellAnnotation.Rmd`). Missing clusterings are added
using the retained-cell RNA neighbor graph, or TCR-excluded PCA dimensions 1:20
if that graph is missing. Existing resolution labels, cell-type identities and
UMAP coordinates are preserved. Each resolution gets an
`all_seurat_4_umap_cluster_res_0_*` figure; the annotated RDS stores the added
columns, including when an older checkpoint is upgraded during a cached redraw.
Cell-type annotation uses `RNA_snn_res.0.4` and the editable 14-cluster map.
Cluster 0 is named `Memory Vd2`; cluster 13 is `ZOL FOXP3+ Vd2`.
Cached step-4 redraws refresh and save labels when the configured map changes.
Marker tables are resolution-specific (`all_seurat_4_seurat_markers_res_0_4.csv`),
so the former 0.3 marker CSV is preserved and not reused for 0.4.

Step 4 also exports `all_seurat_4_marker_dotplot_res_0_1` through
`all_seurat_4_marker_dotplot_res_0_5` and their plotted-value CSVs. The same
`grouped_features` panels used by `dotplot_celltype` are applied to each
configured cluster resolution. Gene labels rotate 60 degrees; dot size is percent
expressing and color is scaled mean normalized expression. These are generated
during full runs and cached redraws. Edit `cluster_dotplot_columns` (default:
all `diagnostic_cluster_columns`) and `grouped_features` in
`04_cellAnnotation.Rmd` to select resolutions or marker panels.

Every recorded cell-filter stage in steps 1–3 now has its own sample-level CSV
and removal-origin pie chart: `filter_stage_NN_RULE_removed_by_sample`. The table
retains the original rule/thresholds, before/after counts, sample removal rate and
cumulative retention, and adds each sample's percentage of all cells removed at
that particular stage. This last percentage supplies the pie slices; it is not
that sample's removal rate. Sample counts and percentages appear in the legend;
large slices are also labeled directly. Labels now show both the sample share
of all removed cells and the cells removed at this stage as a percentage of
that sample's original step-1 GEX cells. These are separate denominators.
`percent_removed_of_sample_total` and `sample_total_cells` record that rate
in each stage table; `percent_removed_from_stage_input` retains the current-stage
rate. If an older CSV lacks `original_cells`, sample totals use the stage input
and the figure explicitly labels this fallback. Sample colors match `color_sample_name`
from shared plotting (the per-step palette in Rmd runs), using display sample
names to map raw IDs. Excluded `Blank_2` and unconfigured names use stable grey.
Zero-removal stages produce a clearly
labeled empty diagnostic instead of a fabricated slice. Charts are complete
single figures in the step's figure directory, exported as PNG/PDF/SVG. Tables
are in `table/`; `filtering_stage_summary.csv` pools stage totals across samples.
Stages cover: sample exclusion (1), sample inclusion recheck (2), mitochondrial
QC (3), any productive TRD/TRG (4), maximum chain counts (5), inclusion recheck
before cluster filtering (6), first cluster removal (7), second cluster removal (8).
Predicted doublets and SoupX correction are not additional cell-removal stages.

To create these outputs from an existing run without loading expression data or
repeating filtering, run from the repository:

```sh
Rscript scripts/plot_filtering_audits.R /path/to/downstream_run
```

The utility reads the three step-specific filter-stat CSVs. Rmd cached redraws
for steps 1 and 3 also regenerate these audits from their saved CSVs.

Step 4 exports TRDV1/TRDV2 RNA-expression violins by the final cell type and by
every configured cluster resolution (default 0.1–0.5). Edit
`trdv_violin_features` and `trdv_violin_group_columns` in `04_cellAnnotation.Rmd`
to select features or groupings. Both genes stay together in each complete
figure, with SeuratExtend violin styling, shared cell-type colors and 60-degree
x labels. The data come from normalized RNA, so TCR genes excluded from PCA
remain available and zero-expression cells remain included. Outputs use
`all_seurat_4_TRDV1_TRDV2_expression_violin_celltype` and
`all_seurat_4_TRDV1_TRDV2_expression_violin_cluster_res_0_*`. Full runs and cached
redraws generate them after refreshing the cell-type annotations.

Step 5 uses compact display labels for VDJ segments (for example, `TRDV1` →
`Vδ1`, `TRGJ1` → `Jγ1`, and `TRGC1` → `Cγ1`) on gene-usage axes and TRGC violin
facets. The full gene symbols remain in annotations and percentage calculations.
The distribution plots use larger bubbles and closer group offsets on compact
canvases. Edit `vdj_gene_point_size_range`, `vdj_gene_dodge_width`,
`vdj_gene_axis_padding`, and the `vdj_vj_plot_*` / `vdj_jc_plot_*` dimensions in
`05_VDJgene.Rmd` to adjust the layout. The same settings are exposed in the
numbered Rscript. Chain-count bubbles retain their previous size scale.

The `TCR_diversity_clonality_full_vs_rarefied` figures (including Vδ1/Vδ2
companions) order conditions as Unexpanded, Blank, AB3, ZOL, PAN, MSH2.
Point/error-bar colors distinguish full data (blue) from sampling (orange),
using the editable `rarefaction_method_colors`. Circles show full data and
triangles show sampling; point sizes are fixed. Sampling points remain
the median across repeated draws with the same percentile intervals. Text is
14 pt (16 pt title), preserved by the publication exporter, and facet spacing is
1.5 mm on a compact 16 × 12 inch complete figure. Edit
`rarefaction_comparison_font_size` (>12) and `rarefaction_facet_spacing_mm` in
step 6 to adjust these settings. Conditions without eligible samples stay omitted
from the standardized comparison. Statistical outputs and eligibility rules
are unchanged.
