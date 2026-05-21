##############
# This script was made after observing the epithelial cell contamination.
# The goals are two-fold: 1) leverage the ADT data to improve clustering, and 
# 2) make sure that important immune genes (and NOT clonotype) genes AND
# epithelial vs immune genes are in the variable gene list
#
# I'l follow https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis
###############



rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)
source("./r_scripts/functions_and_constants.R")
outfile = function(file_name, tissue, output_dir = "./output/plots_and_tables/clustering_using_both_GEX_and_ADT/"){
  dir.create(output_dir, showWarnings = FALSE)
  paste0(output_dir,  tissue, file_name)
}
new_palette <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00", "#FFFF33", 
  "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62", 
  "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", 
  "#B3B3B3", "#F4A582", "#C6DBEF", "#F1E2B3", "#BEBADA"
)

# this was generated in seurat_per_tissue_per_sample_QC.R
seurats = readRDS("./output/intermediate_objects/seurats_from_seurat_per_tissue_per_sample_QC.RDS")

# add back the per-cell annotations from re_annotation
re_annotations = readRDS("./output/intermediate_objects/seurats_from_re_annotation.RDS")
cols_to_move = c("singleR_immgen_prediction",
                 "singleR_immgen_maxscore",
                 "singleR_mousernaseq_prediction",
                 "singleR_mousernaseq_maxscore",
                 "sctype_combined_prediction" ,
                 "sctype_combined_maxscore")

# also make sure the row order is right
for (col_to_move in cols_to_move){
  for (tissue in tissues){
    seurats[[tissue]][[col_to_move]] = (
     re_annotations[[tissue]][[col_to_move]][row.names(seurats[[tissue]]@meta.data),1] 
    )
  }
  
}
# move the original chosen clustering as well
for (tissue in tissues){
  seurats[[tissue]]$clustering_original = (
    re_annotations[[tissue]][["SCT_snn_res.0.5"]][row.names(seurats[[tissue]]@meta.data),1] 
  )
}
# 

# first, lets understand which of the genes used in clustering are in the 
# list of immune genes from sctype. 

# grab the immune genes.
source("./r_scripts/sctype_expanded.R")
# combine all the genes from both positive and negative
immune_genes = c(immune_gs$gs_positive %>% do.call("c", .) %>% unname,
                 immune_gs$gs_negative %>% do.call("c", .) %>% unname) %>% 
  unique

# also get all of the tissue + immune genes as that is likely useful for clustering
tissue_and_immune_genes = lapply(sctype_genesets,
                       function(x){
                         c(x$gs_positive %>% do.call("c", .) %>% unname,
                           x$gs_negative %>% do.call("c", .) %>% unname) %>% 
                           unique
                       }) %>%
  do.call("c", .) %>% unname %>% unique

# Go through the normalization as per before, and determine the amount of 
# intersection
variable_gene_results = data.frame()
for (tissue in tissues){
  DefaultAssay(seurats[[tissue]]) <- 'RNA'
  
  seurats[[tissue]] = SCTransform(seurats[[tissue]], method = "glmGamPoi",
                     vars.to.regress = c("percent_mito","CC.Difference"),
                     vst.flavor="v2", verbose = FALSE) %>% 
    FindVariableFeatures() 
  
  tmp = seurats[[tissue]] %>%
    VariableFeatures()  
  variable_gene_results = rbind(variable_gene_results,
                    data.frame(tissue,
                               immune_genes = length(intersect(
                                 toupper(tmp), 
                                 immune_genes
                               )),
                               immune_or_tissue_genes = length(
                                 intersect(
                                  toupper(tmp), 
                                  tissue_and_immune_genes
                               )),
                               immune_genes_present = length(
                                 intersect(
                                   toupper(row.names(seurats[[tissue]])),
                                   immune_genes
                                 )
                               ),
                               immune_or_tissue_genes_present = length(
                                 intersect(
                                   toupper(row.names(seurats[[tissue]])),
                                   tissue_and_immune_genes
                                 )
                               )))
}
variable_gene_results$immune_gene_list_length = length(immune_genes)
variable_gene_results$immune_and_tissue_gene_list_length = length(tissue_and_immune_genes)
saveRDS(variable_gene_results,
        "./output/plots_and_tables/re_clustering/variable_gene_table.RDS")

# Examine clustering 2 new ways: 
# 1) using the immune or tissue gene list ONLY
# 2) concatenating the immune or tissue gene list with the variable genes

# we need to mouse-ify the gene names; we lose 62 immune genes
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(Orthology.eg.db)
mapIt <- function(humanids){
  humaneg <- mapIds(org.Hs.eg.db, humanids, "ENTREZID", "SYMBOL")
  mapped <- select(Orthology.eg.db, humaneg,"Mus_musculus", "Homo_sapiens")
  names(mapped) <- c("human_egid","mouse_egid")
  msymb <- select(org.Mm.eg.db, as.character(mapped[,2]), "SYMBOL","ENTREZID")
  return(data.frame(human_symbol = humanids,
                    mapped,
                    mouse_symbol = msymb[,2]))
}
mapped_genes = mapIt(tissue_and_immune_genes)
mouse_tissue_and_immune_genes = mapped_genes$mouse_symbol[!is.na(mapped_genes$mouse_symbol)] 
mouse_immune_genes = mapped_genes$mouse_symbol[!is.na(mapped_genes$mouse_symbol) & 
                                                 mapped_genes$human_symbol %in% immune_genes] 
saveRDS(mouse_tissue_and_immune_genes, "./output/intermediate_objects/mouse_tissue_and_immune_genes.RDS")
saveRDS(mouse_immune_genes, "./output/intermediate_objects/mouse_immune_genes.RDS")

missing_immune_genes = mapped_genes$human_symbol[is.na(mapped_genes$mouse_symbol)] %>%
  intersect(immune_genes)

variable_and_known = c(VariableFeatures(seurats[[tissue]]), 
                       mouse_tissue_and_immune_genes) %>%
  unique()

for (tissue in tissues){
  
  # first we let it choose the variable features
  seurats[[tissue]] = seurats[[tissue]] %>%
    FindVariableFeatures() %>%  
    RunPCA(verbose = FALSE,
           reduction.name = "pca_variable") %>%
    FindNeighbors(dims = 1:50,
                  reduction = "pca_variable") %>%
    RunUMAP(dims = 1:50,
            reduction = "pca_variable",
            reduction.name = "umap_variable")
  
  # then on the variable AND known important features
  VariableFeatures(seurats[[tissue]]) = c(VariableFeatures(seurats[[tissue]]),
                             mouse_tissue_and_immune_genes %>%
                               intersect(row.names(seurats[[tissue]]))) %>%
    unique
  
  seurats[[tissue]] = seurats[[tissue]] %>%
    RunPCA(verbose = FALSE,
           reduction.name = "pca_var_and_known") %>%
    FindNeighbors(dims = 1:50,
                  reduction = "pca_var_and_known") %>%
    RunUMAP(dims = 1:50,
            reduction = "pca_var_and_known",
            reduction.name = "umap_var_and_known")
  
  # Finally, just on known important features
  VariableFeatures(seurats[[tissue]]) = mouse_tissue_and_immune_genes %>%
    intersect(row.names(seurats[[tissue]]))
  seurats[[tissue]] = seurats[[tissue]] %>%
    RunPCA(verbose = FALSE,
           reduction.name = "pca_known_only") %>%
    FindNeighbors(dims = 1:50,
                  reduction = "pca_known_only") %>%
    RunUMAP(dims = 1:50,
            reduction = "pca_known_only",
            reduction.name = "umap_known_only")
}

#### Now, we integrate the ADT data

# first step is normalization and PCA of the ADT data
for (tissue in tissues){
  DefaultAssay(seurats[[tissue]]) = 'HTO'
  # we will use all ADT features for dimensional reduction
  # we set a dimensional reduction name to avoid overwriting the 
  VariableFeatures(seurats[[tissue]]) <- ADTs
  seurats[[tissue]] <- NormalizeData(seurats[[tissue]], 
                      normalization.method = 'CLR', margin = 2) %>% 
    ScaleData() %>% RunPCA(reduction.name = 'adt_pca',npcs = 11)
}

get_reduction_df(seurats, "colon", "adt_pca") %>%
  ggplot(aes(x = adtpca_1, y = adtpca_2, color = singleR_mousernaseq_prediction))+
  geom_point()

# second step is finding neighbors between ADT and RNA; per RNA reduction
for (tissue in tissues){
  seurats[[tissue]]  <- FindMultiModalNeighbors(
    seurats[[tissue]] , reduction.list = list("pca_variable", "adt_pca"), 
    dims.list = list(1:50, 1:11), weighted.nn.name = "weighted.nn.variable",
    snn.graph.name = "snn.variable",
      modality.weight.name = "RNA.weight.variable")
  
  seurats[[tissue]]  <- FindMultiModalNeighbors(
    seurats[[tissue]] , reduction.list = list("pca_var_and_known", "adt_pca"), 
    dims.list = list(1:50, 1:11), weighted.nn.name = "weighted.nn.var.and.known",
    snn.graph.name = "snn.var.and.known",
    modality.weight.name = "RNA.weight.var.and.known")
  
  seurats[[tissue]]  <- FindMultiModalNeighbors(
    seurats[[tissue]] , reduction.list = list("pca_known_only", "adt_pca"), 
    dims.list = list(1:50, 1:11), weighted.nn.name = "weighted.nn.known.only",
    snn.graph.name = "snn.known.only",
    modality.weight.name = "RNA.weight.known.only")
}

# now we re-do the UMAP step only on the neighbor data
for (tissue in tissues){
  seurats[[tissue]]  = RunUMAP(seurats[[tissue]], 
                               nn.name = "weighted.nn.variable", 
          reduction.name = "wnn.umap.variable", reduction.key = "umap_")
  
  seurats[[tissue]]  = RunUMAP(seurats[[tissue]], 
                               nn.name = "weighted.nn.var.and.known", 
                               reduction.name = "wnn.umap.var.and.known", 
                               reduction.key = "umap_")
  
  seurats[[tissue]]  = RunUMAP(seurats[[tissue]], 
                               nn.name = "weighted.nn.known.only", 
                               reduction.name = "wnn.umap.known.only", 
                               reduction.key = "umap_")
}

get_reduction_df = function(seurats, tissue, reduction){
  seurats[[tissue]]@reductions[[reduction]]@cell.embeddings %>% 
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname"))
}

# make huge figures. The left half and the right half are the same plots but
# with the singleR predictions, or the original clustering, colored
# the diff rows are genes in variable features, the two cols are presence / absence of the ADTs
for (tissue in tissues){
  
rna_variable_pred = get_reduction_df(seurats, tissue, "umap_variable") %>% 
  ggplot(aes(x = umapvariable_1, y = umapvariable_2, 
             color = singleR_immgen_prediction))+
  theme_minimal(8)+
  theme(panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = new_palette)+
  geom_point(size = 0.3)+
  theme(legend.position = "none")+
  labs(x = "umap 1", y = "umap 2", title = "RNA only, variable genes only")
rna_variable_cluster = get_reduction_df(seurats, tissue, "umap_variable") %>% 
  ggplot(aes(x = umapvariable_1, y = umapvariable_2, 
             color = clustering_original))+
  scale_color_manual(values = qualitative_palette)+
  theme_minimal(8)+
  theme(panel.background = element_rect(fill = "transparent"))+
  geom_point(size = 0.3)+
  theme(legend.position = "none")+
  labs(x = "umap 1", y = "umap 2", title = "RNA only, variable genes only")
adt_variable_pred = get_reduction_df(seurats, tissue, "wnn.umap.variable") %>% 
  ggplot(aes(x = umap_1, y = umap_2, 
             color = singleR_immgen_prediction))+
  theme_minimal(8)+
  theme(legend.key.height = unit(2, "mm"),
        panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = new_palette)+
  geom_point(size = 0.3)+
  labs(x = "umap 1", y = "umap 2", title = "RNA+ADT, variable genes only")
adt_variable_cluster = get_reduction_df(seurats, tissue, "wnn.umap.variable") %>% 
  ggplot(aes(x = umap_1, y = umap_2, 
             color = clustering_original))+
  theme_minimal(8)+
  theme(legend.key.height = unit(2, "mm"),
        panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = qualitative_palette)+
  geom_point(size = 0.3)+
  labs(x = "umap 1", y = "umap 2", title = "RNA+ADT, variable genes only")


rna_var.and.known_pred = get_reduction_df(seurats, tissue, "umap_var_and_known") %>% 
  ggplot(aes(x = umapvarandknown_1, y = umapvarandknown_2, 
             color = singleR_immgen_prediction))+
  theme_minimal(8)+
  theme(panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = new_palette)+
  geom_point(size = 0.3)+
  theme(legend.position = "none")+
  labs(x = "umap 1", y = "umap 2", title = "RNA only, variable and known genes")
rna_var.and.known_cluster = get_reduction_df(seurats, tissue, "umap_var_and_known") %>% 
  ggplot(aes(x = umapvarandknown_1, y = umapvarandknown_2, 
             color = clustering_original))+
  scale_color_manual(values = qualitative_palette)+
  theme_minimal(8)+
  theme(panel.background = element_rect(fill = "transparent"))+
  geom_point(size = 0.3)+
  theme(legend.position = "none")+
  labs(x = "umap 1", y = "umap 2", title = "RNA only, variable and known genes")
adt_var.and.known_pred = get_reduction_df(seurats, tissue, "wnn.umap.var.and.known") %>% 
  ggplot(aes(x = wnnumapvarandknown_1, y = wnnumapvarandknown_2, 
             color = singleR_immgen_prediction))+
  theme_minimal(8)+
  theme(legend.key.height = unit(2, "mm"),
        panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = new_palette)+
  geom_point(size = 0.3)+
  labs(x = "umap 1", y = "umap 2", title = "RNA+ADT, variable and known genes")
adt_var.and.known_cluster = get_reduction_df(seurats, tissue, "wnn.umap.var.and.known") %>% 
  ggplot(aes(x = wnnumapvarandknown_1, y = wnnumapvarandknown_2, 
             color = clustering_original))+
  theme_minimal(8)+
  theme(legend.key.height = unit(2, "mm"),
        panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = qualitative_palette)+
  geom_point(size = 0.3)+
  labs(x = "umap 1", y = "umap 2", title = "RNA+ADT, variable and known genes")


rna_known.only_pred = get_reduction_df(seurats, tissue, "umap_known_only") %>% 
  ggplot(aes(x = umapknownonly_1, y = umapknownonly_2, 
             color = singleR_immgen_prediction))+
  theme_minimal(8)+
  theme(panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = new_palette)+
  geom_point(size = 0.3)+
  theme(legend.position = "none")+
  labs(x = "umap 1", y = "umap 2", title = "RNA only, known genes only")
rna_known.only_cluster = get_reduction_df(seurats, tissue, "umap_known_only") %>% 
  ggplot(aes(x = umapknownonly_1, y = umapknownonly_2, 
             color = clustering_original))+
  scale_color_manual(values = qualitative_palette)+
  theme_minimal(8)+
  theme(panel.background = element_rect(fill = "transparent"))+
  geom_point(size = 0.3)+
  theme(legend.position = "none")+
  labs(x = "umap 1", y = "umap 2", title = "RNA only, known genes only")
adt_known.only_pred = get_reduction_df(seurats, tissue, "wnn.umap.known.only") %>% 
  ggplot(aes(x = wnnumapknownonly_1, y = wnnumapknownonly_2, 
             color = singleR_immgen_prediction))+
  theme_minimal(8)+
  theme(legend.key.height = unit(2, "mm"),
        panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = new_palette)+
  geom_point(size = 0.3)+
  labs(x = "umap 1", y = "umap 2", title = "RNA+ADT, known genes only")
adt_known.only_cluster = get_reduction_df(seurats, tissue, "wnn.umap.known.only") %>% 
  ggplot(aes(x = wnnumapknownonly_1, y = wnnumapknownonly_2, 
             color = clustering_original))+
  theme_minimal(8)+
  theme(legend.key.height = unit(2, "mm"),
        panel.background = element_rect(fill = "transparent"))+
  scale_color_manual(values = qualitative_palette)+
  geom_point(size = 0.3)+
  labs(x = "umap 1", y = "umap 2", title = "RNA+ADT, known genes only")
plt = gridExtra::grid.arrange(rna_variable_pred,
                        adt_variable_pred,
                        rna_variable_cluster,
                        adt_variable_cluster,
                        rna_var.and.known_pred, 
                        adt_var.and.known_pred,
                        rna_var.and.known_cluster,
                        adt_var.and.known_cluster,
                        rna_known.only_pred, 
                        adt_known.only_pred,
                        rna_known.only_cluster,
                        adt_known.only_cluster,
                        nrow = 3, widths = c(1,1.5,1,1.3))
ggsave(paste0("./output/plots_and_tables/re_clustering/",
              tissue, "_umaps_RNAgenes_vs_ADTinclusion.png"),
       plot = plt, dpi = 300, width = 12, height = 8)
}


##### Lets recluster for just 3 conditions:
# 1) original + ADT
# 2) expanded RNA (with known important genes)
# 3) expanded RNA + ADT
# WARNING! Doing louvain 2 right now because leiden is being weird
library("reticulate")
reticulate::py_config()

resolutions = seq(from = 0.25, to = 2, by = 0.25)
for (tissue in tissues){
  
  # original + adt
  seurats[[tissue]] = seurats[[tissue]] %>%
    FindClusters(resolution = resolutions,
                 algorithm=2,
                 graph.name = "snn.variable")
  seurats[[tissue]]$snn.variable_res0.0 = seurats[[tissue]]$clustering_original
  
  # expanded + adt
  seurats[[tissue]] = seurats[[tissue]] %>%
    FindClusters(resolution = resolutions,
                 algorithm=2,
                 graph.name = "snn.var.and.known")
  seurats[[tissue]]$snn.var.and.known_res0.0 = seurats[[tissue]]$clustering_original
  
  # expanded only
  seurats[[tissue]] = seurats[[tissue]] %>%
    FindNeighbors(dims = 1:50,reduction = "pca_var_and_known",
                  graph.name = c("nn.rnaonly.var.and.known",
                                 "snn.rnaonly.var.and.known")) %>%
    FindClusters(resolution = resolutions,
                 algorithm=2,
                 graph.name = "snn.rnaonly.var.and.known")
  seurats[[tissue]]$snn.rnaonly.var.and.known_res0.0 = seurats[[tissue]]$clustering_original
  
  
  # orig only
  seurats[[tissue]] = seurats[[tissue]] %>%
    FindNeighbors(dims = 1:50,reduction = "pca_variable",
                  graph.name = c("nn.rnaonly.variable",
                                 "snn.rnaonly.variable")) %>%
    FindClusters(resolution = resolutions,
                 algorithm=2,
                 graph.name = "snn.rnaonly.variable")
  seurats[[tissue]]$snn.rnaonly.variable_res0.0 = seurats[[tissue]]$clustering_original
  
}

prediction = "singleR_mousernaseq_prediction"
prediction = "singleR_immgen_prediction"
prediction = "sctype_combined_prediction"
predictions = c("singleR_mousernaseq_prediction",
                "singleR_immgen_prediction",
                "sctype_combined_prediction")
for (tissue in tissues){
  for (prediction in predictions){
    seurats[["small_intestine"]]@meta.data %>% 
      dplyr::select(c(starts_with(prediction),
                      starts_with("snn.rnaonly.variable_res"),
                      starts_with("snn.variable_res"),
                      starts_with("snn.rnaonly.var.and.known_res"),
                      starts_with("snn.var.and.known_res"))) %>%
      tidyr::pivot_longer(-starts_with(prediction), 
                          names_to = "alg", values_to = "cluster") %>%
      tidyr::separate(alg, sep = "_res.", into = c("alg", "res")) %>%
      mutate(alg = case_when(
        stringr::str_detect(alg, "snn.rnaonly.variable") ~ "RNA\nvariable genes",
        stringr::str_detect(alg, "snn.variable") ~ "RNA + ADT\nvariable genes",
        stringr::str_detect(alg, "snn.rnaonly.var.and.known") ~ "RNA\nvariable + known important genes",
        stringr::str_detect(alg, "snn.var.and.known") ~ "RNA + ADT\nvariable + known important genes",
      )) %>%
      filter(res %in% c( "0.25","0.5","0.75", "1", "2")) %>%
      group_by(alg, res, cluster) %>%
      mutate(n_cells = n()) %>%
      ungroup() %>%
      mutate(!!prediction := factor(.data[[prediction]],
                                    levels = unique(
                                      .data[[prediction]][order(n_cells,decreasing = TRUE)]
                                    ))) %>%
      ggplot(aes(x = cluster, fill = .data[[prediction]]))+
      geom_bar()+
      scale_fill_manual(values = c(new_palette, qualitative_palette))+
      facet_grid(alg~ res)+
      theme_minimal(8)+
      theme(panel.background = element_rect(fill = "transparent"))
    ggsave(paste0("./output/plots_and_tables/re_clustering/",
                  tissue, "_cluster_barplot_", prediction, ".png"),
           dpi = 300, width = 8, height = 6)
  }
}
