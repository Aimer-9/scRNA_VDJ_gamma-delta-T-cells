plot_tf_function_activity <- function(data, tfs) {
  data <- data[data$included & is.finite(data$zscore),]
  if (!nrow(data)) return(ggplot2::ggplot()+ggplot2::theme_void()+ggplot2::labs(title="No eligible four-TF sample activity summaries"))
  data$tf <- factor(data$tf,levels=rev(tfs))
  data$sample_name <- factor(data$sample_name,levels=c(intersect(sample_name_levels,unique(data$sample_name)),setdiff(unique(data$sample_name),sample_name_levels)))
  data$cell_type <- factor(data$cell_type,levels=c(intersect(cell_type_levels,unique(data$cell_type)),setdiff(unique(data$cell_type),cell_type_levels)))
  ggplot2::ggplot(data,ggplot2::aes(sample_name,tf,fill=zscore))+
    ggplot2::geom_tile(color="white")+
    ggplot2::facet_wrap(~cell_type,ncol=2,scales="free_x")+
    ggplot2::scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0)+
    ggplot2::theme_minimal(base_size=14)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=60,hjust=1),
      strip.background=ggplot2::element_blank(),panel.grid=ggplot2::element_blank())+
    ggplot2::labs(x=NULL,y=NULL,fill="Within-TF\nz-score",title="NFATC1, NR3C1, IRF1 and TFDP1 regulon activity",
      subtitle="Mean AUCell per sample × cell type; z-scores compare relative patterns within each TF")
}
