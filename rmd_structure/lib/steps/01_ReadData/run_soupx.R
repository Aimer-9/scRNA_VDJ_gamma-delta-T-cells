# Reuse complete SoupX caches independently of rebuild_data. Verify that
# they cover the current sample's filtered GEX cells, dropping cached extras
# and rejecting missing expected cells. force_soupx requests recomputation.
run_soupx <- function(sample_id, raw_dir, filtered_dir, out_dir) {
    expected_barcodes <- read_filtered_gex_barcodes(filtered_dir)
    adjusted_prefix <- paste0(sample_id, "_soupx_adjusted_counts")
    adjusted_paths <- file.path(out_dir, paste0(adjusted_prefix, c(".mtx", "_genes.csv", "_barcodes.csv")))
    soupx_metadata_csv <- file.path(out_dir, paste0(sample_id, "_soupx_metadata.csv"))
    if (output_files_exist(c(adjusted_paths, soupx_metadata_csv)) && !force_soupx) {
        message("[SKIP] Reusing existing SoupX result for ", sample_id, ": ", paste(c(adjusted_paths,
            soupx_metadata_csv), collapse = ", "))
        adjusted_counts <- readMM(adjusted_paths[1])
        genes <- read.csv(adjusted_paths[2], stringsAsFactors = FALSE)$gene
        barcodes <- read.csv(adjusted_paths[3], stringsAsFactors = FALSE)$barcode
        if (nrow(adjusted_counts) != length(genes) || ncol(adjusted_counts) != length(barcodes)) {
            stop("SoupX cached matrix dimensions do not match gene/barcode files for sample ", sample_id,
                call. = FALSE)
        }
        dimnames(adjusted_counts) <- list(genes, barcodes)
        adjusted_counts <- align_soupx_gex_cells(adjusted_counts, expected_barcodes, sample_id)
        contamination <- read.csv(soupx_metadata_csv, row.names = 1, check.names = FALSE)
        make_soupx_plots(contamination, sample_id, out_dir)
        return(list(adjusted_counts = adjusted_counts, contamination_metadata = contamination, soup_channel = NULL))
    }
    # Raw droplets supply the ambient soup; filtered counts supply cells.
    # min_cells_per_gene applies only to genes in the temporary clustering.
    raw_counts <- read_10x_counts(raw_dir)
    filtered_counts <- read_10x_counts(filtered_dir)
    soup_channel <- SoupChannel(tod = raw_counts, toc = filtered_counts)
    clustering_obj <- CreateSeuratObject(counts = filtered_counts, project = sample_id, min.cells = min_cells_per_gene)
    clustering_obj[["percent.mt"]] <- PercentageFeatureSet(clustering_obj, pattern = "^MT-|^mt-")
    clustering_obj <- NormalizeData(clustering_obj, verbose = FALSE)
    clustering_obj <- FindVariableFeatures(clustering_obj, verbose = FALSE)
    # TCR expression is retained; only variable features/PCA exclude the
    # versioned TCR genes. PCA, clustering, and UMAP use downstream_seed.
    clustering_obj <- exclude_tcr_variable_features(clustering_obj, stage = paste0("step1_soupx_", sample_id),
        audit_dir = table_dir)
    clustering_obj <- ScaleData(clustering_obj, features = VariableFeatures(clustering_obj), verbose = FALSE)
    clustering_obj <- RunPCA(clustering_obj, features = VariableFeatures(clustering_obj), verbose = FALSE,
        seed.use = downstream_seed)
    clustering_obj <- FindNeighbors(clustering_obj, dims = soupx_cluster_dims, verbose = FALSE)
    clustering_obj <- FindClusters(clustering_obj, random.seed = downstream_seed, resolution = soupx_cluster_resolution,
        verbose = FALSE)
    clustering_obj <- RunUMAP(clustering_obj, dims = soupx_cluster_dims, verbose = FALSE, seed.use = downstream_seed)
    soup_channel <- setClusters(soup_channel, setNames(clustering_obj$seurat_clusters, colnames(clustering_obj)))
    soup_channel <- setDR(soup_channel, Embeddings(clustering_obj, "umap"))
    soup_channel <- autoEstCont(soup_channel, doPlot = FALSE)
    # The downstream checkpoint receives adjusted integer counts rather
    # than the temporary clustering object's normalized/scaled expression.
    adjusted_counts <- adjustCounts(soup_channel, roundToInt = TRUE)
    adjusted_counts <- align_soupx_gex_cells(adjusted_counts, expected_barcodes, sample_id)
    write_sparse_matrix_parts(adjusted_counts, paste0(sample_id, "_soupx_adjusted_counts"), out_dir,
        overwrite = force_soupx)
    if (output_files_exist(soupx_metadata_csv) && !force_soupx) {
        message("[SKIP] Existing SoupX metadata CSV: ", soupx_metadata_csv)
    }
    else if (output_files_exist(soupx_metadata_csv) && force_soupx) {
        message("[FORCE] Rebuilding SoupX metadata CSV: ", soupx_metadata_csv)
        write.csv(soup_channel$metaData, soupx_metadata_csv)
    }
    else {
        write.csv(soup_channel$metaData, soupx_metadata_csv)
    }
    contamination <- soup_channel$metaData
    make_soupx_plots(contamination, sample_id, out_dir)
    list(adjusted_counts = adjusted_counts, contamination_metadata = contamination, soup_channel = soup_channel)
}
