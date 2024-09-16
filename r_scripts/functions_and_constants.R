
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
                     mutate(consensuscall = factor(consensuscall,
                                                   levels = c(sample_barcodes, 
                                                              "Doublet","Negative",
                                                              "Discordant"))) %>%
                     mutate(gmm_demux = factor(gmm_demux,
                                               levels = c(sample_barcodes, 
                                                          "Doublet","Negative",
                                                          "Discordant"))) %>% 
                     mutate(bff_raw = factor(bff_raw,
                                             levels = c(sample_barcodes, 
                                                        "Doublet","Negative",
                                                        "Discordant"))) %>% 
                     mutate(bff_cluster = factor(bff_cluster,
                                                 levels = c(sample_barcodes, 
                                                            "Doublet","Negative",
                                                            "Discordant"))) %>% 
                     mutate(multiseq = factor(multiseq,
                                                 levels = c(sample_barcodes, 
                                                            "Doublet","Negative",
                                                            "Discordant"))) %>% 
                     mutate(htodemux = factor(htodemux,
                                              levels = c(sample_barcodes, 
                                                         "Doublet","Negative",
                                                         "Discordant")))
                 ),
                 annotation_colors =  list(
                   consensuscall = category_colors,
                   gmm_demux = category_colors, 
                   bff_raw = category_colors,
                   bff_cluster = category_colors,
                   multiseq = category_colors,
                   htodemux =  category_colors
                 ),fontsize = 6)
  return(phm)
}

