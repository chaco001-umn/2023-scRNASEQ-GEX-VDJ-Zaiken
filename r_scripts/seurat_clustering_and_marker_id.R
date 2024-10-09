rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)
source("./r_scripts/functions_and_constants.R")
outfile = function(file_name, tissue, output_dir = "./output/plots_and_tables/seurat_clustering_and_marker_id/"){
  dir.create(output_dir, showWarnings = FALSE)
  paste0(output_dir,  tissue, file_name)
}

# this was generated in seurat_per_tissue_per_sample_QC.R
seurats = readRDS("./output/intermediate_objects/seurats_from_seurat_per_tissue_per_sample_QC.RDS")

# normalize with SCTransform, regressing out percent_mito and cell cycle
# also run RunPCA so we can look at elbow plots for choosing dimensions later
for (tissue in tissues){
  seurats[[tissue]] <- SCTransform(seurats[[tissue]], method = "glmGamPoi",
                                   vars.to.regress = c("percent_mito","CC.Difference"),
                                   vst.flavor="v2", verbose = FALSE)
  seurats[[tissue]] <- RunPCA(seurats[[tissue]], verbose = FALSE)
}

# make elbow plots
for (tissue in tissues){
  plt = ElbowPlot(seurats[[tissue]],ndims = 50, reduction = "pca")+
    labs(title = tissue)
  ggsave(outfile("_elbow.png", tissue), dpi = 300,
         plot = plt, width = 5, height = 4)
}

# find neighbors, and make sure we're in the right identity
library("reticulate")
reticulate::use_condaenv("/home/blazpano/shared/RI_Analysis/Project_020_GVHD_By_Organ/software/cellhashr")
reticulate::py_config()
for (tissue in tissues){
  Idents(seurats[[tissue]]) = "consensuscall"
  seurats[[tissue]] = FindNeighbors(seurats[[tissue]] , dims = 1:50) 
  seurats[[tissue]] = RunUMAP(seurats[[tissue]], dims = 1:50)
  seurats[[tissue]] = FindClusters(seurats[[tissue]],
                                   resolution = c(0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1),
                                   algorithm=4,
                                   method="igraph")
  
}

# save umaps with different clusters or features on them
for (tissue in tissues){
  plt = make_umap_across_resolutions(seurats, tissue)
  ggsave(outfile("_umap_clusters_across_resolutions.png", tissue), dpi = 300,
         plot = plt, width = 7, height = 7)
  plt = make_umap_across_QC_features(seurats, tissue)
  ggsave(outfile("_umap_clusters_across_QC_features.png", tissue), dpi = 300,
         plot = plt, width = 8, height = 2.5)
}


## examine clustering stability with clustree

library(clustree)
for (tissue in tissues){
  plt = clustree(seurats[[tissue]], prefix = "SCT_snn_res.", layout = "sugiyama")+
    guides(edge_color = "none", edge_alpha = "none")
  
  ggsave(outfile("_clustree_sugiyama.png", tissue), dpi = 300,
         plot = plt, width = 6, height = 8)
}


## I think in general resolution = 0.5 is pretty good so let's try that
for (tissue in tissues){
  plt = make_umap_across_samples(seurats, tissue, resolution = "0.5")+
    theme(panel.border = element_rect(fill = NA))
  ggsave(outfile("_umap_res_0.5_across_samples.png", tissue), dpi = 300,
         plot = plt, width = 7, height = 5)
}


# lets use FindAllMarkers with res = 0.5
for (tissue in tissues){
  Idents(seurats[[tissue]]) = "SCT_snn_res.0.5"
}

# note: Marissa used assay = "RNA", whereas my active assay is "SCT"; which to use?
# github and Marissa say RNA because the log2FC make more sense.
# I tested both and looked at the top 20 for each tissue--the lists overlap >90% 
# so I think we're good with RNA
# re-do but using the RNA assay
markers = list()
for (tissue in tissues){
  markers[[tissue]] =  FindAllMarkers(seurats[[tissue]], assay = "RNA",
                                      test.use = "wilcox", only.pos = TRUE)
}

# plot the top 20 over-expressed markers
for (tissue in tissues){
  plt = markers[[tissue]]%>%
    group_by(cluster) %>%
    filter(avg_log2FC > 1) %>%
    slice_max(avg_log2FC, n = 20) %>%
    ungroup() %>%
    arrange(cluster) %>%
    mutate(gene = factor(gene, levels = unique(gene))) %>%
    ggplot(aes(x = 0, y = gene, size = avg_log2FC))+
    geom_point()+
    facet_wrap(~cluster, scales = "free_y", nrow = 2)+
    theme_minimal(8)+
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank())+
    labs(x = "", y = "Marker Gene", title = tissue)
  ggsave(outfile("_top20_markers.png", tissue), dpi = 300,
         plot = plt, width = 7, height = 5)
}


# take a look at the ADT markers on the UMAP plots

#normalize the HTO data after subsetting out just the ADTs
for (tissue in tissues){
  seurats[[tissue]][["HTO"]] = subset(seurats[[tissue]][["HTO"]], 
                                      features = ADTs)
  seurats[[tissue]] = NormalizeData(seurats[[tissue]], 
                                   normalization.method = "CLR", 
                                   margin = 2, assay = "HTO")
}

# make the UMAPs with the ADT tags on top
for (tissue in tissues){
  plt = plot_adt_tags_on_umap(seurats, tissue)
  ggsave(outfile("_umap_with_norm_ADT.png", tissue), dpi = 300,
         plot = plt, width = 7, height = 7.5)
}
