plot_tf_function_enrichment <- function(data, tfs, max_pathways=20L) {
  data <- data[data$status=="OK" & is.finite(data$fdr),]
  if (!nrow(data)) return(ggplot2::ggplot()+ggplot2::theme_void()+ggplot2::labs(title="No eligible motif-pruned target enrichment tests"))
  ranking <- aggregate(fdr~pathway,data,min);ranking <- ranking[order(ranking$fdr,ranking$pathway),]
  pathways <- head(ranking$pathway,max_pathways)
  data <- data[data$pathway %in% pathways,]
  data$pathway <- factor(data$pathway,levels=rev(pathways));data$tf <- factor(data$tf,levels=tfs)
  data$significant <- data$fdr<=.05
  ggplot2::ggplot(data,ggplot2::aes(tf,pathway))+
    ggplot2::geom_point(ggplot2::aes(size=gene_ratio,color=-log10(pmax(fdr,1e-300)),alpha=significant))+
    ggplot2::scale_y_discrete(labels=function(x) gsub("_"," ",format_hallmark_pathway_labels(x)))+
    ggplot2::scale_color_viridis_c(option="plasma")+ggplot2::scale_size(range=c(1,7))+
    ggplot2::scale_alpha_manual(values=c(`FALSE`=.3,`TRUE`=1),guide="none")+
    ggplot2::theme_bw(base_size=14)+ggplot2::labs(x=NULL,y=NULL,size="Target fraction",color="−log10(FDR)",
      title="Functional enrichment of motif-pruned regulon targets",
      caption="Fisher/hypergeometric overrepresentation; BH correction across all tested TF–pathway combinations. Faint: FDR > 0.05.")
}
