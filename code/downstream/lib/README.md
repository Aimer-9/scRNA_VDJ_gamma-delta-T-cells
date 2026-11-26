# Downstream function layout

Edit analysis settings in the numbered `code/downstream/*.R` entrypoints.
Each entrypoint loads its helpers, declares editable parameters, defines its
`run_NN_Name()` workflow function, and executes that workflow through
`run_downstream_step()`. The parameters remain above the workflow definition.

```text
code/downstream/
  2_DataClean.R                       # editable settings + run_02_DataClean()
  3_ClusterFiltering.R                # resolutions and both removal-ID lists
  4_cellAnnotation.R                  # diagnostic resolutions and annotation map
  lib/
    load_step.R                      # bootstrap for the library loaders
    settings/
      plotting.R                     # shared palettes, labels and default seed
      tcr_feature_policy_v1.R         # versioned TCR feature membership rules
    utils/
      save_plot.R                    # one shared function per file
      filter_stats_by_sample.R
      save_filter_stage_audits.R
      load_downstream_step.R
      run_downstream_step.R
      ...
    steps/
      01_ReadData/
        run_soupx.R
        ...
      02_DataClean/
        plot_qc_violin.R
        percent_mt_filter_plan.R
        ...
      03_ClusterFiltering/
        save_cluster_umaps.R
        ...
      04_cellAnnotation/
        annotate_cell_types.R
        save_cluster_umaps.R
        ...
```

`utils/` contains reusable functions. `steps/<step>/` contains functions specific
to that step. The main workflow function stays in the numbered step script.
Every helper function file defines one
named top-level function. Local callbacks/closures stay inside their owning
function when they rely on that function's local data.

The loader sources shared utilities and only the selected step's helpers.
Functions are loaded into the same scope as the step's parameters; the workflow
is evaluated in that scope so existing helpers can access intermediate analysis
objects. Loading function definitions does not read RDS inputs or start analysis.

Parameter defaults, output filenames, filtering rules and seeds are retained.
The first/second cluster-removal settings and the cluster-to-cell-type map are
now editable in steps 3/4. Step 13 exposes pySCENIC CLI defaults in
`pyscenic_defaults`; command-line flags override those defaults.

Keep using the existing runner, for example:

```sh
bash scripts/run_downstream.sh --existing-run RUN_NAME --step 3
```

It patches paths in the numbered script and links the complete `lib/` tree into
the run directory. When transferring scripts to another machine, update the
numbered scripts **and the whole library tree together**, including `utils/`,
`steps/`, `settings/`, and `load_step.R`.

Tools that need only shared functions source `load_step.R` and call
`load_downstream_utils(lib_dir, envir = environment())`. Numbered analyses use
`load_downstream_step()` instead. The old root-level function bundles and their
registry have been removed; individual files in `utils/` and `steps/` are the
canonical implementations. Edit `settings/plotting.R` to change shared palettes.

The Rmd workflow uses the same layout in `rmd_structure/lib/utils/` and
`rmd_structure/lib/steps/<step>/`. Its editable settings remain in each Rmd's
parameters chunk; its functions use that workflow's isolated parameter scope.
