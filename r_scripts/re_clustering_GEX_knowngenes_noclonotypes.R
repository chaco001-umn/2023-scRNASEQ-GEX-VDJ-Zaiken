##############
# This script was made after re_clustering_GEX_and_ADT, with the decision
# to not use the ADT, to use the variable + known genes, and remove any TCR or BCRs
#
###############



rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(Orthology.eg.db)
source("./r_scripts/functions_and_constants.R")
outfile = function(file_name, tissue, output_dir = "./output/plots_and_tables/re_clusterng_GEX_knowngenes_no_clonotypes/"){
  dir.create(output_dir, showWarnings = FALSE)
  paste0(output_dir,  tissue, file_name)
}
new_palette <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00", "#FFFF33", 
  "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62", 
  "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", 
  "#B3B3B3", "#F4A582", "#C6DBEF", "#F1E2B3", "#BEBADA"
)

re_add_cell_type_predictions = FALSE
if (re_add_cell_type_predictions){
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

# do it and also make sure the row order is right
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

# save so we don't have to do this again
saveRDS(seurats, 
        "./output/intermediate_objects/seurats_with_cell_predictions.RDS")
}

seurats = readRDS("./output/intermediate_objects/seurats_with_cell_predictions.RDS")
# 

# grab the immune genes.
source("./r_scripts/sctype_expanded.R")

# also get all of the tissue + immune genes as that is likely useful for clustering
tissue_and_immune_genes = lapply(sctype_genesets,
                       function(x){
                         c(x$gs_positive %>% do.call("c", .) %>% unname,
                           x$gs_negative %>% do.call("c", .) %>% unname) %>% 
                           unique
                       }) %>%
  do.call("c", .) %>% unname %>% unique

# we need to mouse-ify the gene names; we lose 62 immune genes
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

clonotype_genes_to_remove = c()
for (tissue in tissues){
  clonotype_genes_to_remove = c(clonotype_genes_to_remove,
      rownames(seurats[[tissue]])[str_detect(rownames(seurats[[tissue]]), "Tcr")]
  )
}
clonotype_genes_to_remove = unique(clonotype_genes_to_remove)


# note: it looks like Tcr clonotype genes were not in these lists
# note 2: in a test run, I did leiden vs. louvain; they are highly highly similar
for (tissue in tissues){
  # normalize
  seurats[[tissue]] = SCTransform(seurats[[tissue]], method = "glmGamPoi",
              vars.to.regress = c("percent_mito","CC.Difference"),
              vst.flavor="v2", verbose = FALSE)
  variable_genes = VariableFeatures(seurats[[tissue]])
  clonotype_genes_to_remove %>% intersect(variable_genes)
  # we cluster using on the variable AND known important features
  VariableFeatures(seurats[[tissue]]) = c(VariableFeatures(seurats[[tissue]]),
                             mouse_tissue_and_immune_genes %>%
                               intersect(row.names(seurats[[tissue]]))) %>%
    unique %>% setdiff(clonotype_genes_to_remove)
  
  seurats[[tissue]] = seurats[[tissue]] %>%
    RunPCA(verbose = FALSE,
           reduction.name = "pca.var.and.known") %>%
    FindNeighbors(dims = 1:50,
                  reduction = "pca.var.and.known") %>%
    RunUMAP(dims = 1:50,
            reduction = "pca.var.and.known",
            reduction.name = "umap.var.and.known")
  
  seurats[[tissue]] = seurats[[tissue]] %>%
    FindClusters(resolution = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1),
                 algorithm=4,
                 method="igraph")
  colnames(seurats[[tissue]]@meta.data)[str_detect(colnames(seurats[[tissue]]@meta.data), "SCT_")] = (
    paste0("leiden_",colnames(seurats[[tissue]]@meta.data)[str_detect(colnames(seurats[[tissue]]@meta.data), "SCT_")]))
  
}

# make clustrees
library(clustree)
for (tissue in tissues){
  plt = clustree(seurats[[tissue]], prefix = "leiden_SCT_snn_res.", layout = "sugiyama")+
    guides(edge_color = "none", edge_alpha = "none")
  
  ggsave(outfile("_clustree.png", tissue), dpi = 300,
         plot = plt, width = 6, height = 8)
}

# lets build a color map for all predictions; this is also useful to compare 
# distributions across tissues in a loose way
cell_types = lapply(tissues,function(tissue){
  data.frame(tissue = tissue,
             singleR_mousernaseq = seurats[[tissue]]@meta.data$singleR_mousernaseq_prediction,
             singleR_immgen = seurats[[tissue]]@meta.data$singleR_immgen_prediction,
             sctype_combined = seurats[[tissue]]@meta.data$sctype_combined_prediction)
  }) %>%
  do.call("rbind", .)

mousernaseq_ignore = cell_types %>%
  group_by(singleR_mousernaseq) %>%
  summarize(n = n()) %>%
  filter(n < 50) %>%
  pull(singleR_mousernaseq)
mousernaseq_order = cell_types %>%
  group_by(singleR_mousernaseq) %>%
  summarize(n = n()) %>%
  filter(n > 50) %>%
  arrange(desc(n)) %>%
  pull(singleR_mousernaseq)
immgen_ignore = cell_types %>%
  group_by(singleR_immgen) %>%
  summarize(n = n()) %>%
  filter(n < 50) %>%
  pull(singleR_immgen)
immgen_order = cell_types %>%
  group_by(singleR_immgen) %>%
  summarize(n = n()) %>%
  filter(n > 50) %>%
  arrange(desc(n)) %>%
  pull(singleR_immgen)
sctype_ignore = cell_types %>%
  group_by(sctype_combined) %>%
  summarize(n = n()) %>%
  filter(n < 50) %>%
  pull(sctype_combined)
sctype_order = cell_types %>%
  group_by(sctype_combined) %>%
  summarize(n = n()) %>%
  filter(n > 50) %>%
  arrange(desc(n)) %>%
  pull(sctype_combined)

singleR_mousernaseq_palette = qualitative_palette[1:length(mousernaseq_order)]
names(singleR_mousernaseq_palette) = mousernaseq_order

singleR_immgen_palette = new_palette[1:length(immgen_order)]
names(singleR_immgen_palette) = immgen_order

sctype_palette = rev(c(qualitative_palette, new_palette))[1:length(sctype_order)]
names(sctype_palette) = sctype_order
palettes = list(
  singleR_mousernaseq_palette,singleR_immgen_palette,sctype_palette
)
palettes[["singleR_immgen_clusterlabel"]] = singleR_immgen_palette
palettes[["singleR_mousernaseq_clusterlabel"]] = singleR_mousernaseq_palette
palettes[["sctype_combined_clusterlabel"]] = sctype_palette
names(palettes) = c("singleR_mousernaseq_prediction",
                    "singleR_immgen_prediction",
                    "sctype_combined_prediction",
                    names(palettes)[4:6])
saveRDS(palettes, "./output/intermediate_objects/palettes.RDS")
# Let's apply it in the metadata
for (tissue in tissues){
  seurats[[tissue]]$singleR_mousernaseq_prediction = factor(
    seurats[[tissue]]$singleR_mousernaseq_prediction, levels = mousernaseq_order
  )
  seurats[[tissue]]$singleR_immgen_prediction = factor(
    seurats[[tissue]]$singleR_immgen_prediction, levels = immgen_order
  )
  seurats[[tissue]]$sctype_combined_prediction = factor(
    seurats[[tissue]]$sctype_combined_prediction, levels = sctype_order
  )
}

# re-grab
cell_types = lapply(tissues,function(tissue){
  data.frame(tissue = tissue,
             singleR_mousernaseq = seurats[[tissue]]@meta.data$singleR_mousernaseq_prediction,
             singleR_immgen = seurats[[tissue]]@meta.data$singleR_immgen_prediction,
             sctype_combined = seurats[[tissue]]@meta.data$sctype_combined_prediction)
}) %>%
  do.call("rbind", .)

cell_types %>%
  ggplot(aes(x = tissue, fill = singleR_mousernaseq))+
  geom_bar(position = position_fill())+
  scale_fill_manual(values = singleR_mousernaseq_palette)

cell_types %>%
  ggplot(aes(x = tissue, fill = singleR_immgen))+
  geom_bar(position = position_fill())+
  scale_fill_manual(values = singleR_immgen_palette)

cell_types %>%
  ggplot(aes(x = tissue, fill = sctype_combined))+
  geom_bar(position = position_fill())+
  scale_fill_manual(values = sctype_palette)

# apply cluster-level labels following sctype's approach
### the way sctype collapses to cluster is by finding the max summed score,
### NOT max per cell then the most frequent label. So we'll follow that approach
cluster_column = "leiden_SCT_snn_res.0.5"
for (tissue in tissues){
  seurats[[tissue]]@meta.data  = seurats[[tissue]]@meta.data %>%
    tibble::rownames_to_column("cellname") %>%
    #dplyr::select(-c(singleR_immgen_clusterlabel,
    #          singleR_mousernaseq_clusterlabel,
    #          sctype_combined_clusterlabel)) %>%
    left_join(
      seurats[[tissue]]@meta.data %>%
        group_by(.data[[cluster_column]], singleR_immgen_prediction) %>%
        summarize(score = sum(singleR_immgen_maxscore)) %>%
        group_by(.data[[cluster_column]]) %>%
        summarize(singleR_immgen_clusterlabel = paste0(.data[[cluster_column]][1],
                                                       ") ",
                                                       singleR_immgen_prediction[score == max(score)])
                  ) %>%
        merge(
          seurats[[tissue]]@meta.data %>%
            group_by(.data[[cluster_column]], singleR_mousernaseq_prediction) %>%
            summarize(score = sum(singleR_mousernaseq_maxscore)) %>%
            group_by(.data[[cluster_column]]) %>%
            summarize(singleR_mousernaseq_clusterlabel = paste0(.data[[cluster_column]][1],
                                                                ") ",
                                                                singleR_mousernaseq_prediction[score == max(score)])
            )
        ) %>%
        merge(
          seurats[[tissue]]@meta.data %>%
            group_by(.data[[cluster_column]], sctype_combined_prediction) %>%
            summarize(score = sum(sctype_combined_maxscore)) %>%
            group_by(.data[[cluster_column]]) %>%
            summarize(sctype_combined_clusterlabel = paste0(.data[[cluster_column]][1],
                                                            ") ",
              sctype_combined_prediction[score == max(score)]))
        )
    ) %>%
    tibble::column_to_rownames("cellname") 
}


# examine the predicted cell types in our chosen cluster
tissue = "colon"
seurats[[tissue]]@meta.data %>%
  ggplot(aes(x = singleR_immgen_clusterlabel, fill = singleR_immgen_prediction))+
  geom_bar()+
  scale_fill_manual(values = singleR_immgen_palette)
seurats[[tissue]]@meta.data %>%
  ggplot(aes(x = sctype_combined_clusterlabel, fill = sctype_combined_prediction))+
  geom_bar()+
  scale_fill_manual(values = sctype_palette)


get_reduction_df = function(seurats, tissue, reduction){
  seurats[[tissue]]@reductions[[reduction]]@cell.embeddings %>% 
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>%
    left_join(seurats[[tissue]]@meta.data %>%
                as.data.frame() %>%
                tibble::rownames_to_column("cellname"))
}

predictions = c("singleR_immgen", "singleR_mousernaseq","sctype_combined")
for (prediction in predictions){
  for (tissue in tissues){
    
    cluster_prediction = paste0(prediction, "_clusterlabel")
    cell_prediction = paste0(prediction, "_prediction")
    a = get_reduction_df(seurats, tissue, "umap.var.and.known") %>%  
      mutate(cluster_prediction = factor(.data[[cluster_prediction]],
                                                  levels = unique(
                                                    .data[[cluster_prediction]][order(leiden_SCT_snn_res.0.5)]
                                                  ))) %>%
      ggplot(aes(x = umapvarandknown_1, y = umapvarandknown_2, 
                 color = cluster_prediction))+
      geom_point(size = 0.2)+
      scale_color_manual(values = qualitative_palette,
                         guide = guide_legend(
                           title = cluster_prediction,
                           override.aes = list(size = 3)
                         ))+
      ggrepel::geom_text_repel(
        data = . %>%
          group_by(.data[[cluster_prediction]]) %>%
          summarize(umapvarandknown_1 = median(umapvarandknown_1),
                    umapvarandknown_2 = median(umapvarandknown_2)) %>%
          mutate(prefix = str_sub(.data[[cluster_prediction]], 1, 3)) %>%
          mutate(prefix = str_remove(prefix, "\\)")) %>% 
          mutate(prefix = str_remove(prefix, " ")),
        aes(label = prefix), min.segment.length = 0,
        color = "black"
      )+
      theme_minimal(8)+
      labs(x = "umap 1", y = "umap 2")+
      theme(panel.background = element_rect(fill = "transparent"),
            legend.key.height = unit(1, "mm"))
    
    
    b = seurats[[tissue]]@meta.data %>%  
      mutate(cluster_prediction = factor(.data[[cluster_prediction]],
                                         levels = unique(
                                           .data[[cluster_prediction]][order(leiden_SCT_snn_res.0.5)]
                                         ))) %>%
      ggplot(aes(x = cluster_prediction, 
                 fill = .data[[cell_prediction]]))+
      geom_bar()+
      scale_fill_manual(values = palettes[[cluster_prediction]])+
      theme_minimal(8)+
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.key.height = unit(1, "mm"))+
      labs(x = cluster_prediction)
    
    c = get_reduction_df(seurats, tissue, "umap.var.and.known") %>%  
      mutate(cluster_prediction = factor(.data[[cluster_prediction]],
                                         levels = unique(
                                           .data[[cluster_prediction]][order(leiden_SCT_snn_res.0.5)]
                                         ))) %>%
      left_join(seurats[[tissue]]@assays$HTO$data %>% t() %>%
                  as.data.frame() %>% 
                  tibble::rownames_to_column("cellname") ) %>%
      tidyr::pivot_longer(any_of(ADTs), names_to = "ADT", values_to = "reads") %>%
      group_by(ADT) %>%
      mutate(norm_count = reads / max(reads)) %>%
      ggplot(aes(x = umapvarandknown_1, y = umapvarandknown_2, 
                 color = norm_count))+
      geom_point(size = 0.5)+
      scale_color_gradient(low = "#EEEEEE", high = "black")+
      theme_minimal(8)+
      labs(x = "umap 1", y = "umap 2")+
      theme(panel.background = element_rect(fill = "transparent"))+
      facet_wrap(~ADT)
    
    plt = gridExtra::grid.arrange(a,b,c, nrow = 3)
    ggsave(outfile(paste0("_labeled_umap_and_stacked_bars_", prediction, ".png"),
                   tissue), plot = plt, dpi = 300, width = 6, height = 9)
    
  }
}


### FindAllMarkers, especially to understand why there are > 1 T cell groups 
### in some tissues
markers = list()
for (tissue in tissues){
  Idents(seurats[[tissue]]) = "leiden_SCT_snn_res.0.5"
  markers[[tissue]] = FindAllMarkers(seurats[[tissue]], 
                                     assay = "RNA",
                                     test.use = "roc", 
                                     only.pos = TRUE)
  saveRDS(markers, "./output/intermediate_objects/findallmarkers_re_clustering_GEX_knowngenes.RDS")
}

#### save the 15 top markers dotplot
for (tissue in tissues){
  

markers[[tissue]] %>% 
  mutate(leiden_SCT_snn_res.0.5 = cluster) %>%
  left_join(seurats[[tissue]]@meta.data %>%
              dplyr::select(leiden_SCT_snn_res.0.5,
                     singleR_immgen_clusterlabel,
                     sctype_combined_clusterlabel) %>%
              distinct()) %>% 
  group_by(singleR_immgen_clusterlabel) %>%
  slice_max(order_by = myAUC, n = 15) %>%
  ungroup() %>%
  mutate(singleR_immgen_clusterlabel = factor(singleR_immgen_clusterlabel,
              levels = unique(singleR_immgen_clusterlabel[order(cluster)]))) %>%
    mutate(gene = factor(gene,
                         levels = unique(gene[order(singleR_immgen_clusterlabel)]))) %>%
  ggplot(aes(x = singleR_immgen_clusterlabel, y = gene, size = myAUC^2,
             color = singleR_immgen_clusterlabel))+
  geom_point(shape = 20)+
  guides(size = "none", color = "none")+
  scale_color_manual(values = palettes[["singleR_immgen_clusterlabel"]] %>% unname)+
  #scale_color_gradient(low = "lightgray", high = "black")+
  scale_size_continuous(range = c(0.2,0.6))+
  coord_flip()+
  theme_minimal(8)+
    labs(y = "")+
  theme(panel.grid.major.y = element_line(color = "black", linewidth = 0.2),
        panel.grid.major.x = element_line(color = "grey", linewidth=0.1),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 3),
        legend.key.height = unit(1, "mm"))
 ggsave(outfile("_topmarkers_dotplot.png", tissue), dpi = 300,
        width = 7, height = 2)
  
}

# I think that's basically it with clustering; next steps are proportions
# and pseudobulk so lets save

saveRDS(seurats, "./output/intermediate_objects/seurats_from_re_clustering_GEX_knowngenes.RDS")


## Lets also do FindAllMarkers on the ADT data
adt_markers = list()
for (tissue in tissues){
  Idents(seurats[[tissue]]) = "leiden_SCT_snn_res.0.5"
  # toss sample HTOs
  DefaultAssay(seurats[[tissue]]) = "HTO"
  seurats[[tissue]][["HTO"]] = subset(seurats[[tissue]][["HTO"]], features = ADTs)
  # normalize
  seurats[[tissue]] = NormalizeData(seurats[[tissue]], assay = "HTO", 
                                    normalization.method ="CLR", verbose = FALSE)
  
  
  adt_markers[[tissue]] = FindAllMarkers(seurats[[tissue]], 
                                     assay = "HTO",
                                     test.use = "roc", 
                                     only.pos = TRUE)
}
adt_markers


#### save the 15 top markers dotplot
for (tissue in tissues){
  
  
  adt_markers[[tissue]] %>% 
    mutate(leiden_SCT_snn_res.0.5 = cluster) %>%
    left_join(seurats[[tissue]]@meta.data %>%
                dplyr::select(leiden_SCT_snn_res.0.5,
                              singleR_immgen_clusterlabel,
                              sctype_combined_clusterlabel) %>%
                distinct()) %>% 
    mutate(singleR_immgen_clusterlabel = factor(singleR_immgen_clusterlabel,
                                                levels = unique(singleR_immgen_clusterlabel[order(cluster)]))) %>%
    mutate(gene = factor(gene,
                         levels = unique(gene[order(singleR_immgen_clusterlabel)]))) %>%
    ggplot(aes(x = singleR_immgen_clusterlabel, y = gene, size = myAUC^2,
               color = singleR_immgen_clusterlabel))+
    geom_point(shape = 20)+
    guides(size = "none", color = "none")+
    scale_color_manual(values = palettes[["singleR_immgen_clusterlabel"]] %>% unname)+
    #scale_color_gradient(low = "lightgray", high = "black")+
    scale_size_continuous(range = c(0.8,2))+
    coord_flip()+
    theme_minimal(8)+
    labs(y = "")+
    theme(panel.grid.major.y = element_line(color = "black", linewidth = 0.2),
          panel.grid.major.x = element_line(color = "grey", linewidth=0.1),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 3),
          legend.key.height = unit(1, "mm"))
  ggsave(outfile("_ADTtopmarkers_dotplot.png", tissue), dpi = 300,
         width = 3, height = 2)
  
}
