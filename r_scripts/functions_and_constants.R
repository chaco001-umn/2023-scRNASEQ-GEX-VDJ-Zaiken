
#' quick paste to ./output/plots/
#'
#' @param file_name 
#' @param output_dir 
#'
#' @return
#' @export
#'
#' @examples
outfile = function(file_name, output_dir = "./output/plots/"){
  paste0(output_dir, file_name)
}

# HTO names
controls = paste0("BMOnly-", c(1,2,3,4))
disease = paste0("cGVHD-", c(1,2,3,4))
ADTs = c("CD4","CD8a","CD8b","CD11b", "CD11c", "CD19",
         "CD44","CD62L","CD103","CCR6","Thy1.1", "CD45.2")
tissues = c("colon", "liver", "small_intestine", "spleen")
base_dirs = sapply(tissues,
                  FUN = function(tissue){
                    paste0("/home/blazpano/shared/RI_Analysis/Project_020_GVHD_By_Organ/output/cellranger_multi/",
                           tissue)
                  })
matrices_dirs = sapply(tissues,
                       FUN = function(tissue){
                         paste0(base_dirs[[tissue]],
                                "/outs/per_sample_outs/",
                                tissue,
                                "/count/sample_filtered_feature_bc_matrix/")
                       })

treatments_from_samples = function(sample_name){
  dplyr::case_when(
    sample_name == "TotalSeq-C0301" ~ "BMOnly-1",
    sample_name == "TotalSeq-C0302" ~ "BMOnly-2",
    sample_name == "TotalSeq-C0303" ~ "BMOnly-3",
    sample_name == "TotalSeq-C0304" ~ "BMOnly-4",
    sample_name == "TotalSeq-C0305" ~ "cGVHD-1",
    sample_name == "TotalSeq-C0306" ~ "cGVHD-2",
    sample_name == "TotalSeq-C0307" ~ "cGVHD-3",
    sample_name == "TotalSeq-C0308" ~ "cGVHD-4",
  )
}
trt_colors = list(treatment = c("BMOnly" = "blue", "aGVHD" = "green"))

category_colors <- c("TotalSeq-C0301" = "#E41A1C",  # Red
                     "TotalSeq-C0302" = "#377EB8",  # Blue
                     "TotalSeq-C0303" = "#4DAF4A",  # Green
                     "TotalSeq-C0304" = "#984EA3",  # Purple
                     "TotalSeq-C0305" = "#FF7F00",  # Orange
                     "TotalSeq-C0306" = "#FFFF33",  # Yellow
                     "TotalSeq-C0307" = "#A65628",  # Brown
                     "TotalSeq-C0308" = "#F781BF",  # Pink
                     "Doublet"        = "#999999",  # Grey
                     "Negative"       = "#8DD3C7",  # Cyan
                     "Discordant"     = "#FB8072")  # Salmon

qualitative_palette <- c(
  "#1f78b4",  # Blue
  "#33a02c",  # Green
  "#e31a1c",  # Red
  "#ff7f00",  # Orange
  "#6a3d9a",  # Purple
  "#b15928",  # Brown
  "#a6cee3",  # Light Blue
  "#b2df8a",  # Light Green
  "#fb9a99",  # Light Red
  "#fdbf6f",  # Light Orange
  "#cab2d6",  # Light Purple
  "#ffff99",  # Light Yellow
  "#8dd3c7",  # Cyan
  "#fdb462",  # Peach
  "#bc80bd",  # Pink
  "#ffed6f",  # Pale Yellow
  "#a65628",  # Dark Brown
  "#984ea3",  # Magenta
  "#4daf4a",  # Dark Green
  "#377eb8"   # Dark Blue
)

make_pheatmap = function(hto_calls, htos, thresh = 3000, discordant_only = FALSE){
  message("making barcode order...")
  barcode_order = hto_calls %>%
    left_join(t(htos) %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellbarcode")) %>%
    rowwise() %>%
    mutate(TotalSeq_Sum = sum(c_across(contains("TotalSeq")))) %>%
    ungroup() %>%
    mutate(consensuscall.global = factor(consensuscall.global,
                                         levels = c("Singlet",
                                                    "Doublet",
                                                    "Negative",
                                                    "Discordant"))) %>%
    arrange(consensuscall.global, consensuscall, TotalSeq_Sum) %>%
    pull(cellbarcode)
  if (discordant_only){
    barcode_order = barcode_order[barcode_order %in% 
      hto_calls$cellbarcode[hto_calls$consensuscall.global == "Discordant"]]
  }
  
  mat = t(htos)[barcode_order,]
  mat[mat > thresh] = thresh
  mat = log10(mat + 1)
  
  category_colors <- c("TotalSeq-C0301" = "#E41A1C",  # Red
                       "TotalSeq-C0302" = "#377EB8",  # Blue
                       "TotalSeq-C0303" = "#4DAF4A",  # Green
                       "TotalSeq-C0304" = "#984EA3",  # Purple
                       "TotalSeq-C0305" = "#FF7F00",  # Orange
                       "TotalSeq-C0306" = "#FFFF33",  # Yellow
                       "TotalSeq-C0307" = "#A65628",  # Brown
                       "TotalSeq-C0308" = "#F781BF",  # Pink
                       "Doublet"        = "#999999",  # Grey
                       "Negative"       = "#8DD3C7",  # Cyan
                       "Discordant"     = "#FB8072")  # Salmon
  
  # the next two bits make it so we don't need to know the columns in advance
  annotation_columns = hto_calls %>%
    select(-c(cellbarcode, consensuscall.global, MethodForConsensus)) %>%
    colnames()
  annotation_colors = setNames(
    rep(list(category_colors), length(annotation_columns)),
    annotation_columns
  )
  
  message("making pheatmap...")
  phm = pheatmap(mat,
                 show_rownames = FALSE,
                 treeheight_row = FALSE,
                 cluster_cols = FALSE,
                 cluster_rows = FALSE,
                 annotation_row = (
                   hto_calls %>%
                     tibble::column_to_rownames("cellbarcode") %>%
                     dplyr::select(-c(consensuscall.global,
                                      MethodForConsensus)) %>%
                     mutate(across(everything(), ~ factor(.,
                                                          levels = c(sample_barcodes, 
                                                                     "Doublet", "Negative", 
                                                                     "Discordant"))))
                 ),
                 annotation_colors =  annotation_colors,
                 fontsize = 6)
  return(phm)
}


####
# plots used in seurat_clustering
####



#' takes in a list of seurat objects which have had >0 FindCLusters,
#' and RunUMAP, and plots them 
#'
#' @param seurat_list a list of seurat objects 
#' @param tissue a string which is the name of one seurat object in the list 
#'
#' @return
#' @export
#'
#' @examples
make_umap_across_resolutions = function(seurats, tissue){
  seurats[[tissue]]@reductions$umap@cell.embeddings %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>%
    tidyr::pivot_longer(cols = starts_with("SCT_snn_res"),
                        names_to = "resolutions", values_to = "cluster") %>%
    mutate(cluster = factor(as.numeric(
                            as.character(cluster)
                            ))) %>%
    mutate(resolutions = stringr::str_remove(resolutions, "SCT_snn_res.")) %>%
    group_by(resolutions, cluster) %>%
    mutate(mean_umap_1 = mean(umap_1), mean_umap_2 = mean(umap_2)) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = cluster))+
    scale_color_manual(values = qualitative_palette)+
    geom_point(size =0.2)+
    ggrepel::geom_text_repel(data = . %>%
                select(resolutions, cluster, mean_umap_1, mean_umap_2) %>%
                distinct(),
              aes(x = mean_umap_1, y = mean_umap_2, label = cluster),
              color = "black",
              min.segment.length = 0,
              size = 3,
              nudge_x = 0.15)+
    facet_wrap(~resolutions, ncol = 4)+
    theme_minimal(12)+
    theme(panel.border = element_rect(fill = NA),
          legend.position = "none")+
    labs(x = "umap 1", y = "umap 2", title = tissue)
  
}

make_umap_across_QC_features = function(seurats, tissue){
  a = seurats[[tissue]]@reductions$umap@cell.embeddings %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = percent_mito))+
    scale_color_gradient(low = "purple", high = "yellow")+
    geom_point(size =0.1)+
    theme_minimal(8)+
    labs(x = "umap 1", y = "umap 2")+
    theme(panel.border = element_rect(fill = NA),
          legend.position = "top",
          legend.title = element_text(size = 6),
          legend.key.height = unit(0.1, "cm"),
          legend.key.width = unit(0.4, "cm"),
          legend.text = element_text(size = 5))
  b = seurats[[tissue]]@reductions$umap@cell.embeddings %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>%
    mutate(log10_nCount_RNA = log10(nCount_RNA)) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = log10_nCount_RNA))+
    scale_color_gradient(low = "purple", high = "yellow")+
    geom_point(size =0.1)+
    theme_minimal(8)+
    labs(x = "umap 1", y = "umap 2")+
    theme(panel.border = element_rect(fill = NA),
          legend.position = "top",
          legend.title = element_text(size = 6),
          legend.key.height = unit(0.1, "cm"),
          legend.key.width = unit(0.4, "cm"),
          legend.text = element_text(size = 5))
  c = seurats[[tissue]]@reductions$umap@cell.embeddings %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>%
    mutate(log10_nFeature_RNA = log10(nFeature_RNA)) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = log10_nFeature_RNA))+
    scale_color_gradient(low = "purple", high = "yellow")+
    geom_point(size =0.1)+
    theme_minimal(8)+
    labs(x = "umap 1", y = "umap 2")+
    theme(panel.border = element_rect(fill = NA),
          legend.position = "top",
          legend.title = element_text(size = 6),
          legend.key.height = unit(0.1, "cm"),
          legend.key.width = unit(0.4, "cm"),
          legend.text = element_text(size = 5))
  d= seurats[[tissue]]@reductions$umap@cell.embeddings %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = percent_ribo))+
    scale_color_gradient(low = "purple", high = "yellow")+
    geom_point(size =0.1)+
    theme_minimal(8)+
    labs(x = "umap 1", y = "umap 2")+
    theme(panel.border = element_rect(fill = NA),
          legend.position = "top",
          legend.title = element_text(size = 6),
          legend.key.height = unit(0.1, "cm"),
          legend.key.width = unit(0.4, "cm"),
          legend.text = element_text(size = 5))
  gridExtra::grid.arrange(a,d,b,c, nrow =1)
}


make_umap_across_samples = function(seurats, tissue, resolution = "0.6"){
  seurats[[tissue]]@reductions$umap@cell.embeddings %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>%
    tidyr::pivot_longer(cols = starts_with("SCT_snn_res"),
                        names_to = "resolutions", values_to = "cluster") %>%
    mutate(cluster = factor(as.numeric(
      as.character(cluster)
    ))) %>%
    mutate(resolutions = stringr::str_remove(resolutions, "SCT_snn_res.")) %>%
    group_by(resolutions, cluster) %>%
    mutate(mean_umap_1 = mean(umap_1), mean_umap_2 = mean(umap_2)) %>%
    dplyr::filter(resolutions == resolution) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = cluster))+
    scale_color_manual(values = qualitative_palette)+
    geom_point(size =0.5)+
    ggrepel::geom_text_repel(data = . %>%
                               select(resolutions, cluster, mean_umap_1, mean_umap_2) %>%
                               distinct(),
                             aes(x = mean_umap_1, y = mean_umap_2, label = cluster),
                             color = "black",
                             min.segment.length = 0,
                             size = 3,
                             nudge_x = 0.15)+
    facet_wrap(~consensuscall, nrow = 2)+
    theme_minimal(12)+
    theme(legend.position = "none")+
    labs(x = "umap 1", y = "umap 2", title = tissue)
  
}

#
#####
# Plots used in sctype_seurat_findmarkers_ADTs.R
#####

### FINDALLMARKERS related functions


#' returns a dataframe to replace the orig with
#' importantly, metadata_cluster_col is the column with the clustering
#' that you used for findAllMarkers
#' @param min_diff minimum pct.1 - pct.2 (focal - others) expression fraction difference
join_findmarkers_cluster_predictions = function(markers,
                                                seurats, tissue,
                                                metadata_cluster_col = "SCT_snn_res.0.5",
                                                n_markers = 15,
                                                min_diff = 0.4){
  tmp = markers[[tissue]] %>%
    filter(p_val_adj < 0.001) %>%
    mutate(pct_diff = pct.1 - pct.2) %>%
    filter(pct_diff >= min_diff) %>%
    group_by(cluster) %>%
    slice_max(pct_diff, n = n_markers) %>%
    mutate(top_markers = paste0(
      paste(
        gene[order(pct_diff, decreasing = TRUE)], collapse = "; "
      ))
    )%>%
    mutate(top_markers = factor(top_markers,
                                levels = unique(
                                  top_markers[order(cluster)]
                                ))) %>%
    select(cluster, top_markers) %>%
    distinct()
  
  tmp[metadata_cluster_col] = tmp$cluster
  tmp$findmarkers_cluster_resolution = metadata_cluster_col
  tmp$cluster = NULL
  seurats[[tissue]]@meta.data %>% 
    tibble::rownames_to_column("cellname") %>%
    left_join(tmp) %>%
    tibble::column_to_rownames("cellname") 
}

#' this function plots the results from findallmarkers in terms
#' of the percent expressing for the focal cluster and other clusters
#' for the top n most-different markers
plot_percent_expressing_from_findmarkers = function(markers, tissue,
                                                    n_markers = 10,
                                                    min_diff = .5){
  
  markers[[tissue]] %>%
    filter(p_val_adj < 0.001) %>%
    mutate(pct_diff = pct.1 - pct.2) %>%
    filter(pct_diff >= min_diff) %>%
    group_by(cluster) %>%
    slice_max(pct_diff, n = n_markers, with_ties = FALSE) %>%
    mutate(top_markers = paste0(
      cluster, ") ",
      paste(
        gene[order(pct_diff, decreasing = TRUE)], collapse = "; "
      ))
    )%>%
    mutate(top_markers = stringr::str_replace_all(
      top_markers, "([^;]+;){9}[^;]+;", "\\0\n")) %>% 
    mutate(top_markers = factor(top_markers,
                                levels = unique(
                                  top_markers[order(cluster)]
                                ))) %>%
    tidyr::pivot_longer(c(pct.1, pct.2), 
                        names_to = "group",
                        values_to = "expression_percent") %>%
    dplyr::mutate(group = case_when(
      group == "pct.1" ~ "focal",
      group == "pct.2" ~ "others"
    )) %>%
    ggplot(aes(x = cluster, y= expression_percent, 
               color = top_markers,
               shape = group))+
    guides(shape = "none",
           color = guide_legend(title = paste0("top ", n_markers, " markers ",
                                              "with >= ", 100*min_diff, "% diff. in express.")))+
    geom_point()+
    theme_minimal(8)+
    scale_color_manual(values = qualitative_palette)+
    labs(y = "percent cells expressing marker")+
    theme(panel.border = element_rect(fill = NA),
          legend.key.height = unit(5, "mm"),
          legend.text = element_text(size = 6))
  
}

#### SCTYPE RELATED FUNCTIONS


# returns a dataframe to replace the orig with
join_sctype_cell_and_cluster_predictions = function(celltype_predictions,
                                                    seurats, tissue,
                                                    resolution = "SCT_snn_res.0.5",
                                                    min_frac = 0.04){
  tmp = celltype_predictions[[tissue]] %>%
    t() %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    tidyr::pivot_longer(-cellname, names_to = "celltype", 
                        values_to = "weight") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>%
    left_join(  seurats[[tissue]]@reductions$umap@cell.embeddings %>%
                  as.data.frame() %>%
                  tibble::rownames_to_column("cellname")) %>%
    mutate(cluster = factor(
      as.numeric(as.character(!!sym(resolution)))
    )
    )%>% 
    group_by(cellname, cluster, umap_1, umap_2) %>%
    summarize(max_celltype = celltype[weight == max(weight)][1]) %>%
    group_by(cluster, max_celltype) %>%
    mutate(n_cells_of_type = n()) %>%
    ungroup() %>%
    group_by(cluster) %>%
    mutate(cell_type_percent = n_cells_of_type / n()) %>%
    mutate(type_perc = paste0(max_celltype, " (", round(100*cell_type_percent, 0),
                              "%)")) %>%
    group_by(cluster) %>%
    mutate(types = paste(names(sort(table(type_perc[cell_type_percent > min_frac]), 
                                    decreasing = TRUE)),
                         collapse = "\n") ) %>% 
    mutate(cluster_types = paste(cluster, types, sep = ":\n")) %>% 
    mutate(cell_label = factor(cluster_types, 
                               levels = cluster_types[order(cluster)] %>%
                                 unique)) %>%
    select(cellname, max_celltype, cell_label)
  
  # if this is run twice, must toss first
  if ("cell_label" %in% colnames(seurats[[tissue]]@meta.data)){
    seurats[[tissue]]@meta.data["cell_label"] = NULL
  }
  if ("max_celltype" %in% colnames(seurats[[tissue]]@meta.data)){
    seurats[[tissue]]@meta.data["max_celltype"] = NULL
  }
  
  tmp$sctype_cluster_resolution = resolution
  tmp[resolution] = tmp$cluster
  tmp$cluster = NULL
  
  seurats[[tissue]]@meta.data %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(tmp) %>%
    tibble::column_to_rownames("cellname") 
}


#' makes barplots showing each cells' max call from sctype, split by cluster
#' useful for guessing what a cluster is based on max cell calls
#' This assumes you have added max_celltype to metadata
#' It tosses cells when their max cell type is less than 1% of the cluster's population
make_sctype_maxcall_barplot_with_findmarkers_labels = function(seurats, tissue, 
                                       resolution = "SCT_snn_res.0.5",
                                       min_frac = 0.03){
    tmp = seurats[[tissue]]@meta.data %>%
      tibble::rownames_to_column("cellname")
    tmp$cluster = tmp[[resolution]] 
    tmp %>%
    group_by(cluster) %>%
    mutate(n_cells = n()) %>%
    group_by(cluster, max_celltype, top_markers) %>%
    summarize(frac_celltype = n() / first(n_cells)) %>%
    ungroup() %>% 
    mutate(top_markers = stringr::str_replace_all(
      top_markers, "([^;]+;){9}[^;]+;", "\\0\n")) %>% 
    mutate(top_markers = paste0(cluster, ") ", top_markers)) %>% 
    mutate(top_markers = factor(top_markers,
                                levels = unique(top_markers[order(cluster)]))) %>%
    filter(frac_celltype > min_frac) %>%
    ggplot(aes(x = max_celltype, y = frac_celltype, fill = top_markers))+
    scale_fill_manual(values = qualitative_palette)+
    geom_bar(stat = "identity")+
    facet_grid(cluster~., space = "free",
               scales = "free")+
    coord_flip()+
    theme_minimal(8)+
    theme(panel.border = element_rect(fill = NA),
          legend.title = element_text(size = 6),
          legend.text = element_text(size = 6),
          legend.key.height = unit(5, "mm"),
          legend.key.spacing.y = unit(3, "mm"),
          axis.text.y = element_text(size = 6))+
    labs(y = "cells", x = "top cell label")
  
}



#' makes a heatmap of the predictions from sctype, with the 
#' treatment and cluster as annotations
make_sctype_heatmap = function(celltype_preditions, seurats, tissue,
                               resolution = "SCT_snn_res.0.5"){
  
  # we normalize independently because some nans appear
  pred = celltype_predictions[[tissue]] %>%
    apply(2, FUN = scale) 
  rownames(pred) = rownames(celltype_predictions[[tissue]])
  pred[is.nan(pred)] = 0
  
  # grab the col annotations
  ann_data = seurats[[tissue]]@meta.data 
  ann_data$cluster = ann_data[[resolution]] 
  ann_data = ann_data %>%
    dplyr::select(treatment,cluster)

  # get the colors for the clusters
  n_clusters = ann_data$cluster %>% 
    unique %>%
    length
  cluster_cols = qualitative_palette[1:n_clusters]
  names(cluster_cols) = 1:n_clusters
  trt_colors[["cluster"]] = cluster_cols
  

  
  plt =  pred %>%
    pheatmap::pheatmap(show_colnames = FALSE,
                       #scale = "column", # scale per-cell to emphasize per-cell max
                       color = colorRampPalette(c("purple","black","yellow"))(50),
                       annotation_col = ann_data,
                       border_color = NA,
                       treeheight_row = 10,
                       treeheight_col = 20,
                       annotation_colors = trt_colors,fontsize = 6)
  plt
}


plot_maxcelltype_on_umap = function(celltype_predictions, seurats, 
                                    tissue){
  celltype_predictions[[tissue]] %>%
    t() %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    tidyr::pivot_longer(-cellname, names_to = "celltype", 
                        values_to = "weight") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>% 
    left_join(
      seurats[[tissue]]@reductions$umap@cell.embeddings %>%
        as.data.frame() %>%
        tibble::rownames_to_column("cellname")
    )%>%
    group_by(cellname,umap_1, umap_2) %>%
    summarize(max_celltype = celltype[weight == max(weight)][1]) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = max_celltype))+
    geom_point(size = 0.05)+
    theme_minimal(8)+
    guides(color = guide_legend(title = "max celltype",
                                ncol = 1, size = 3))+
    labs(x = "umap 1", y = "umap 2")+
    theme(panel.border = element_rect(fill = NA),
          legend.key.size = unit(3, "mm"),
          legend.text = element_text(size = 6))
}

# plot a umap with the clusters labeled by the top 10 markers from findmarkers
plot_sctype_on_umap = function(markers,
                               seurats, tissue,
                               resolution = "SCT_snn_res.0.5",
                               min_type_frac = 0.01,
                               pt_size = 0.05){

    tmp = seurats[[tissue]]@meta.data %>%
              as.data.frame() %>%
              tibble::rownames_to_column("cellname") %>%
      left_join(seurats[[tissue]]@reductions$umap@cell.embeddings %>%
                  as.data.frame() %>%
                  tibble::rownames_to_column("cellname")) 
    
    tmp$cluster = tmp[[resolution]]
    
    tmp %>%
    ggplot(aes(x = umap_1, y = umap_2, color = cell_label))+
    scale_color_manual(values = qualitative_palette,
                       guide = guide_legend("sctype top hits"))+
    geom_point(size = pt_size)+
    theme_minimal(8)+
    ggrepel::geom_text_repel(
      data = . %>%
        group_by(cluster, cell_label) %>%
        summarize(umap_1 = median(umap_1),
                  umap_2 = median(umap_2)),
      aes(label = cluster),
      min.segment.length = 0,
      color = "black", size = 6
    )+
    labs(x = "umap 1", y = "umap 2")+
    theme(panel.border = element_rect(fill = NA),
          legend.text = element_text(size = 5))
}



# plot a umap with the clusters labeled by the top n markers from findmarkers
plot_findmarkers_per_cluster_on_umap = function(
                               seurats, tissue,
                               resolution = "SCT_snn_res.0.5"){
  
  tmp = seurats[[tissue]]@meta.data %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@reductions$umap@cell.embeddings %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) 
  
  tmp$cluster = tmp[[resolution]]
  
  tmp %>%
    mutate(top_markers = paste0(cluster, ") ", top_markers)) %>%
    mutate(top_markers = stringr::str_replace_all(
      top_markers, "([^;]+;){4}[^;]+;", "\\0\n")) %>% 
    mutate(top_markers = factor(top_markers,
                                levels = unique(
                                  top_markers[order(cluster)]))
    ) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = top_markers))+
    scale_color_manual(values = qualitative_palette,
                       guide = guide_legend("findmarkers top hits"))+
    geom_point(size = 0.05)+
    theme_minimal(8)+
    ggrepel::geom_text_repel(data = . %>%
                group_by(cluster, top_markers) %>%
                summarize(umap_1 = median(umap_1),
                          umap_2 = median(umap_2)),
              aes(label = cluster),
              color = "black", size = 6, 
              min.segment.length = 0)+
    labs(x = "umap 1", y = "umap 2")+
    theme(panel.border = element_rect(fill = NA),
          legend.text = element_text(size = 5),
          legend.key.height = unit(1, "mm"))
}

#### GENERIC ADT TAG RELATED FUNCTIONS


plot_adt_tags_on_umap = function(seurats, tissue){
  seurats[[tissue]]@reductions$umap@cell.embeddings %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]][["HTO"]]$data %>%
                t() %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname")) %>%
    tidyr::pivot_longer(cols = all_of(ADTs),
                        names_to = "ADT", values_to = "norm_counts") %>%
    dplyr::mutate(ADT = factor(ADT, levels = ADTs)) %>%
    ggplot(aes(x = umap_1, y = umap_2, color = norm_counts))+
    scale_color_gradient(low = "purple", high = "yellow",
                         guide = guide_legend("norm counts"))+
    geom_point(size = 0.1)+
    facet_wrap(~ADT, ncol = 4)+
    theme_minimal(8)+
    labs(x = "umap 1", y = "umap 2")+
    theme(panel.border = element_rect(fill = NA),
          legend.position = "bottom")
}

#### used in do_pseudobulk


# takes in y (DGE_list)after subsetting it  
#y$samples must have cluster col 
generate_pseudobulk_pca = function(y, cluster){
  pcdata = cpm(y, log = TRUE) %>%
    as.data.frame() %>%
    select(ends_with(paste0("cluster",cluster))) %>%
    t() %>%
    {.[, colSds(.) > 0]}  %>%
    prcomp(scale = TRUE)
  
  pcdata %>%
    {.$x} %>%
    as.data.frame() %>%
    tibble::rownames_to_column("sample_cluster") %>%
    left_join(y$samples %>%
                tibble::rownames_to_column("sample_cluster") ) %>%
    ggplot(aes(x = PC1, y = PC2, color = treatment))+
    geom_point()+
    theme_minimal(8)+
    theme(panel.border = element_rect(fill = "transparent"),
          legend.position = "none")+
    scale_color_manual(values = trt_colors$treatment)+
    labs(x = paste0("PC1 (",round(pcdata$sdev[1],1), "%)"),
         y = paste0("PC2 (",round(pcdata$sdev[2],1), "%)"))
  
}
