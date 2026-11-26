plot_tf_function_associations <- function(data, tfs, mode="full", value="rho", max_pathways=12L) {
  if (!nrow(data) || !any(is.finite(data[[value]]))) return(ggplot2::ggplot()+ggplot2::theme_void()+
    ggplot2::labs(title=paste("No estimable sample-level pathway associations:",mode),
      subtitle="See association CSV for minimum-sample, missing-regulon and constant-score status"))
  data <- data[data$mode==mode,]
  if (!nrow(data) || !any(is.finite(data[[value]]))) return(ggplot2::ggplot()+ggplot2::theme_void()+ggplot2::labs(title=paste("No eligible",mode,"associations")))
  rank_data <- data[is.finite(data[[value]]),c("pathway",value)];rank_data$magnitude <- abs(rank_data[[value]])
  ranking <- aggregate(magnitude~pathway,rank_data,max);ranking <- ranking[order(-ranking$magnitude,ranking$pathway),]
  pathways <- head(ranking$pathway,max_pathways)
  data <- data[data$pathway %in% pathways,];data$tf <- factor(data$tf,levels=rev(tfs));data$pathway <- factor(data$pathway,levels=pathways)
  data$cell_type <- factor(data$cell_type,levels=c(intersect(cell_type_levels,unique(data$cell_type)),setdiff(unique(data$cell_type),cell_type_levels)))
  ggplot2::ggplot(data,ggplot2::aes(pathway,tf,fill=.data[[value]]))+
    ggplot2::geom_tile(color="white")+ggplot2::facet_wrap(~cell_type,ncol=2)+
    ggplot2::scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",limits=c(-1,1),na.value="grey85")+
    ggplot2::scale_x_discrete(labels=function(x) gsub("_"," ",format_hallmark_pathway_labels(x)))+
    ggplot2::theme_minimal(base_size=14)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=60,hjust=1),panel.grid=ggplot2::element_blank())+
    ggplot2::labs(x=NULL,y=NULL,fill=if(value=="rho") "Spearman ρ" else "Partial rank ρ",
      title=paste("Sample-level TF–pathway associations:",gsub("_"," ",mode)),
      subtitle=if(value=="rho") "Within cell type; one sample mean per point" else "Rank residuals adjusted for mean S and G2M scores",
      caption="Associations are descriptive, not causal TF effects. Grey = insufficient samples or undefined correlation.")
}
