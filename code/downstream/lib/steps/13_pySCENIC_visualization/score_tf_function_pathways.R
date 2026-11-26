# Score in bounded cell chunks using SeuratExtend's AUCell implementation.
score_tf_function_pathways <- function(expression, gene_sets, targets, summaries,
    min_genes = 10L, chunk_cells = 250L, auc_fraction = .05, seed = 1234L) {
  if (!requireNamespace("SeuratExtend", quietly = TRUE)) stop("SeuratExtend is required for pathway AUCell scoring")
  program_sets <- list(); index <- list()
  for (pathway in names(gene_sets)) for (tf in c(NA_character_, names(targets))) {
    genes <- intersect(gene_sets[[pathway]], rownames(expression))
    if (!is.na(tf)) genes <- setdiff(genes, targets[[tf]])
    mode <- if (is.na(tf)) "full" else "target_excluded"
    status <- if (!is.na(tf) && !length(targets[[tf]])) "No motif-pruned targets for exclusion" else
      if (length(genes) < min_genes) "Too few pathway genes" else "OK"
    id <- sprintf("P%05d", length(index)+1L)
    index[[length(index)+1L]] <- data.frame(program_id=id,pathway=pathway,tf=tf,mode=mode,n_genes=length(genes),status=status)
    if (status == "OK") program_sets[[id]] <- genes
  }
  index <- do.call(rbind,index)
  if (!length(program_sets)) return(list(scores=data.frame(),programs=index))
  had_seed <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if (had_seed) previous <- get(".Random.seed",.GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed",previous,.GlobalEnv) else if (exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  set.seed(seed)
  sums <- matrix(0,nrow=length(program_sets),ncol=nrow(summaries$columns),dimnames=list(names(program_sets),summaries$columns$column_id))
  cell_to_column <- integer(ncol(expression))
  for (i in seq_along(summaries$indices)) cell_to_column[summaries$indices[[i]]] <- i
  for (start in seq.int(1L,ncol(expression),by=chunk_cells)) {
    cells <- start:min(ncol(expression),start+chunk_cells-1L)
    object <- SeuratObject::CreateSeuratObject(counts=expression[,cells,drop=FALSE],min.cells=0,min.features=0)
    # AUCell ranks highest expression first and breaks ties randomly. Prepare the
    # bounded ranking matrix directly to avoid SeuratExtend's interactive import()
    # and any dependence on the user's BiocParallel worker/RNG configuration.
    rankings <- matrixStats::colRanks(-as.matrix(expression[,cells,drop=FALSE]),
      ties.method="random",useNames=FALSE,preserveShape=TRUE)
    dimnames(rankings) <- list(rownames(expression),colnames(expression)[cells])
    object@misc$AUCell <- list(cells_rankings=rankings)
    scores <- suppressMessages(suppressPackageStartupMessages(SeuratExtend::GeneSetAnalysis(object,
      genesets=program_sets,ratio=0,n.min=1,n.max=Inf,nCores=1,
      aucMaxRank=max(1L,ceiling(auc_fraction*nrow(expression))),export_to_matrix=TRUE,verbose=FALSE)))
    if (!all(names(program_sets) %in% rownames(scores))) stop("Pathway scoring omitted eligible gene sets")
    scores <- scores[names(program_sets),colnames(expression)[cells],drop=FALSE]
    for (column in unique(cell_to_column[cells])) {
      local <- which(cell_to_column[cells]==column)
      sums[,column] <- sums[,column]+rowSums(scores[,local,drop=FALSE])
    }
    rm(object,scores,rankings)
  }
  means <- sweep(sums,2,summaries$columns$n_cells,"/")
  long <- data.frame(program_id=rep(rownames(means),ncol(means)),column_id=rep(colnames(means),each=nrow(means)),mean_auc=as.vector(means))
  long <- merge(long,index,by="program_id",sort=FALSE)
  long <- merge(long,summaries$columns,by="column_id",sort=FALSE)
  list(scores=long,programs=index)
}
