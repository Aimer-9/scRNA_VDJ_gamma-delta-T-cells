# Within-cell-type sample associations; cells never count as independent replicates.
correlate_tf_function_pathways <- function(activity, pathways, min_samples = 4L) {
  if (!nrow(pathways)) return(data.frame())
  rows <- list()
  for (tf in unique(activity$tf)) for (state in unique(activity$cell_type)) {
    tf_data <- activity[activity$tf==tf & activity$cell_type==state & activity$included,]
    programs <- pathways[pathways$cell_type==state & pathways$included & (pathways$mode=="full" | pathways$tf %in% tf),]
    for (program in unique(programs$program_id)) {
      data <- programs[programs$program_id==program,]
      data$tf_auc <- tf_data$mean_auc[match(data$column_id,tf_data$column_id)]
      data <- data[is.finite(data$tf_auc) & is.finite(data$mean_auc),]
      n <- nrow(data);rho <- p <- adjusted <- NA_real_
      status <- if (n<min_samples) "Too few sample summaries" else if (sd(data$tf_auc)==0 || sd(data$mean_auc)==0) "Constant sample-level activity" else "OK"
      if (status=="OK") {
        test <- suppressWarnings(stats::cor.test(data$tf_auc,data$mean_auc,method="spearman",exact=FALSE))
        rho <- unname(test$estimate);p <- test$p.value
      }
      cycle_status <- "Cell-cycle scores unavailable or too few samples"
      if (n>=6 && all(is.finite(data$S.Score)) && all(is.finite(data$G2M.Score))) {
        design <- cbind(1,rank(data$S.Score),rank(data$G2M.Score))
        if (qr(design)$rank==3) {
          a <- stats::lm.fit(design,rank(data$tf_auc))$residuals
          b <- stats::lm.fit(design,rank(data$mean_auc))$residuals
          if (sd(a)>1e-10 && sd(b)>1e-10) {adjusted <- cor(a,b);cycle_status <- "OK"}
        }
      }
      first <- programs[match(program,programs$program_id),]
      rows[[length(rows)+1L]] <- data.frame(tf=tf,cell_type=state,pathway=first$pathway,mode=first$mode,
        n_samples=n,rho=rho,p_value=p,status=status,rho_cycle_adjusted=adjusted,cycle_status=cycle_status)
    }
  }
  if (!length(rows)) return(data.frame())
  data <- do.call(rbind,rows);data$fdr <- p.adjust(data$p_value,"BH");data
}
