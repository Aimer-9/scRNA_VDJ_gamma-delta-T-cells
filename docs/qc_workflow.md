Draw a publication-style workflow of cell filtering, showing retained and removed
cells at each stage:

```bash
Rscript scripts/plot_qc_workflow.R --run-dir downstream_runs/YOUR_RUN
```

Alternatively, supply the combined stage-summary or sample-by-stage CSV directly:

```bash
Rscript scripts/plot_qc_workflow.R \
  --stats-csv /path/to/filtering_stage_summary.csv \
  --output-dir figures/qc_workflow
```

The script exports one A4 portrait PDF, SVG, PNG, and CSV. It requests Arial with
all text at least 12 pt. Arial must be installed on the rendering machine to
prevent font substitution. No Seurat object or external R package is required.

Only cell-removal stages appear. Sample-inclusion rechecks appear only if they
remove cells. Diagnostic plots, doublet scoring, normalization, PCA, and cell-type
annotation are omitted. Retained percentages use the original pre-exclusion GEX
cell total; removal percentages use each filter's input cell total.

The CSV must contain complete, consistent stages 1, 3, 4, 5, 7, and 8. Counts are
validated for continuity and arithmetic. Sample-by-stage counts are summed across
samples. `--run-dir` reads `table/filtering_stage_summary.csv`, falling back to
`table/filtering_stats_by_sample.csv`, and saves under the run's
`figures/qc_workflow/` directory.

Filter thresholds and cluster IDs are read from the current step 1–3 scripts,
without executing them. Supply counts from a run using these same settings.
Running without count input draws a clearly marked template with unavailable
counts; it never estimates or invents cell counts.

View every option and its default:

```bash
Rscript scripts/plot_qc_workflow.R --help
```

For repeated use, edit `default_run_dir`, `default_stats_csv`, and
`default_output_dir` near the top of the script. They default to `NULL`. Set only
one count source; command-line count-source arguments override either configured
count source. `--output-dir` overrides the configured output directory. Without
an output override, files go to the run's `figures/qc_workflow/`, or the
repository's `figures/qc_workflow/` when no run directory is used.
