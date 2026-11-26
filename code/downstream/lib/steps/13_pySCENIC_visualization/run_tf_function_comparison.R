run_tf_function_comparison <- function(auc_matrix, seurat_obj, config, tfs, gene_sets=NULL, gmt_files=character(),
    min_cells=20L,min_genes=10L,min_samples=4L,chunk_cells=250L,auc_fraction=.05,max_pathways=20L,seed=1234L) {
  for(value in list(min_cells,min_genes,min_samples,chunk_cells,max_pathways))
    if(length(value)!=1 || !is.finite(value) || value<1 || value!=floor(value)) stop("TF function thresholds must be positive integers")
  if(min_samples<3 || !is.finite(auc_fraction) || auc_fraction<=0 || auc_fraction>1) stop("Require >=3 samples and an AUCell rank fraction in (0,1]")
  if(!length(tfs) || anyNA(tfs) || anyDuplicated(tfs)) stop("TF panel must have distinct nonmissing symbols")
  selection <- data.frame(tf=tfs,regulon=vapply(tfs,function(tf) choose_tf_regulon(auc_matrix,tf),character(1)),stringsAsFactors=FALSE)
  final <- read_tf_function_targets(config$auc_loom,config$regulons_csv,selection)
  sets <- load_tf_function_gene_sets(gene_sets,gmt_files)
  metadata <- seurat_obj@meta.data[colnames(auc_matrix),,drop=FALSE]
  summaries <- summarise_tf_function_activity(auc_matrix,metadata,selection,min_cells)
  # Reuse the exact gene universe exported to pySCENIC, not the whole genome.
  seurat_obj <- join_assay_layers_if_needed(seurat_obj,assay=config$assay)
  expression <- SeuratObject::LayerData(seurat_obj,assay=config$assay,layer="counts")
  universe <- intersect(final$universe,rownames(expression))
  if(!length(universe)) stop("No common gene universe for TF targets/pathway scoring")
  expression <- expression[universe,colnames(auc_matrix),drop=FALSE]
  enrichment <- enrich_tf_function_targets(final$targets,universe,sets,min_genes=min_genes)
  pathway <- score_tf_function_pathways(expression,sets,final$targets,summaries,
    min_genes=min_genes,chunk_cells=chunk_cells,auc_fraction=auc_fraction,seed=seed)
  associations <- correlate_tf_function_pathways(summaries$activity,pathway$scores,min_samples)
  targets <- do.call(rbind,lapply(tfs,function(tf) {
    genes <- final$targets[[tf]]
    data.frame(tf=rep(tf,length(genes)),target=genes,stringsAsFactors=FALSE)
  }))
  tables <- list(regulon_status=final$status,targets=targets,sample_activity=summaries$activity,
    target_enrichment=enrichment,pathway_scores=pathway$scores,pathway_gene_status=pathway$programs,associations=associations,
    gene_universe=data.frame(gene=universe))
  for(name in names(tables)) utils::write.csv(tables[[name]],file.path(config$table_dir,paste0("pyscenic_four_tf_",name,".csv")),row.names=FALSE)
  states <- length(unique(metadata$cell_type))
  save_plot(plot_tf_function_activity(summaries$activity,tfs),"pyscenic_four_tf_sample_activity",16,
    max(8,ceiling(states/2)*3.2+3),overwrite=config$overwrite_plots,fit=FALSE)
  save_plot(plot_tf_function_enrichment(enrichment,tfs,max_pathways),"pyscenic_four_tf_target_pathway_enrichment",14,
    max(8,min(max_pathways,length(sets))*.3+4),overwrite=config$overwrite_plots,fit=FALSE)
  for(mode in c("full","target_excluded")) save_plot(
    plot_tf_function_associations(associations,tfs,mode=mode,max_pathways=min(12L,max_pathways)),
    paste0("pyscenic_four_tf_pathway_association_",mode),18,max(8,ceiling(states/2)*4+3),overwrite=config$overwrite_plots,fit=FALSE)
  if(nrow(associations) && any(is.finite(associations$rho_cycle_adjusted))) save_plot(
    plot_tf_function_associations(associations,tfs,mode="target_excluded",value="rho_cycle_adjusted",max_pathways=min(12L,max_pathways)),
    "pyscenic_four_tf_pathway_association_cycle_adjusted",18,max(8,ceiling(states/2)*4+3),overwrite=config$overwrite_plots,fit=FALSE)
  tables
}
