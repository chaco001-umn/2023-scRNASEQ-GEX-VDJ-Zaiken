rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)
library(edgeR)
library(tidyr)
library(stringr)
library(speckle)
source("./r_scripts/functions_and_constants.R")
outfile = function(file_name, tissue, output_dir = "./output/plots_and_tables/cell_proportions/"){
  dir.create(output_dir, showWarnings = FALSE)
  paste0(output_dir,  tissue, file_name)
}


min_reads_per_pseudobulk = 50000 

seurats = readRDS(file = "./output/intermediate_objects/seurats_from_sctype_seurat_findmarkers_ADTs.RDS")

##
# do the stats
###
prop_stats = list()
for (tissue in tissues){
  prop_stats[[tissue]] = propeller(clusters = seurats[[tissue]]$SCT_snn_res.0.5, 
                         sample = seurats[[tissue]]$consensuscall,
                         group =seurats[[tissue]]$treatment)
  prop_stats[[tissue]] = prop_stats[[tissue]] %>%
    rename(cluster = BaselineProp.clusters) %>%
    rename(PropMean.All = BaselineProp.Freq) %>%
    rename(BMOnly = PropMean.BMOnly) %>%
    rename(aGVHD = PropMean.cGVHD) %>%
    rename(T = Tstatistic) %>%
    mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
    arrange(cluster)
}
# save them

saveRDS(prop_stats, "./output/plots_and_tables/cell_proportions/proportion_stats.RDS")


##
# take a look at the cell type amounts stacked
###
for (tissue in tissues){
  plt = seurats[[tissue]]@meta.data %>%
    group_by(SCT_snn_res.0.5, consensuscall, treatment, sample) %>%
    summarize(cells = n()) %>%
    ungroup() %>%
    mutate(sample = str_replace(sample, "cGVHD", "aGVHD")) %>%
    mutate(sample = factor(sample,
                           levels = c(paste0("BMOnly-",1:4), 
                                      paste0("aGVHD-", 1:4)))) %>%
    ggplot(aes(x = sample, y= cells, fill = SCT_snn_res.0.5))+
    scale_fill_manual(values = qualitative_palette, 
                      guide = guide_legend("cluster"))+
    geom_bar(stat = "identity")+
    theme_minimal(8)+
    labs(x = "", y = "cluster cell count")
  ggsave(outfile("_cellcounts_stacked.png", tissue), dpi = 300,
         plot = plt, width = 5, height = 4)
}

##
# take a look at the cell type proportions stacked
###
for (tissue in tissues){
  plt = seurats[[tissue]]@meta.data %>%
    group_by(SCT_snn_res.0.5, consensuscall, treatment, sample) %>%
    summarize(cells = n()) %>%
    ungroup() %>%
    group_by(consensuscall) %>%
    mutate(cell_prop = cells / sum(cells)) %>%
    mutate(sample = str_replace(sample, "cGVHD", "aGVHD")) %>%
    mutate(sample = factor(sample,
                           levels = c(paste0("BMOnly-",1:4), 
                                      paste0("aGVHD-", 1:4)))) %>%
    ggplot(aes(x = sample, y= cell_prop, fill = SCT_snn_res.0.5))+
    scale_fill_manual(values = qualitative_palette, 
                      guide = guide_legend("cluster"))+
    geom_bar(stat = "identity")+
    theme_minimal(8)+
    labs(x = "", y = "cluster proportion")
  ggsave(outfile("_cellproportions_stacked.png", tissue), dpi = 300,
         plot = plt, width = 5, height = 4)
}

##
# save dotplots of the clusters with different cell proportions
###
for (tissue in tissues){
  
  plt = seurats[[tissue]]@meta.data %>%
    group_by(SCT_snn_res.0.5, treatment, sample) %>%
    summarize(cells = n(), .groups = "drop") %>%
    complete(SCT_snn_res.0.5, sample, fill = list(cells = 0)) %>%
    mutate(treatment = str_sub(sample, 1, -3)) %>%
    group_by(sample) %>%
    mutate(cell_prop = cells / sum(cells)) %>%
    ungroup() %>%
    mutate(treatment = str_replace(treatment, "cGVHD", "aGVHD")) %>%
    mutate(treatment = factor(treatment,
                              levels = c("BMOnly", "aGVHD"))) %>%
    filter(SCT_snn_res.0.5 %in% prop_stats[[tissue]]$BaselineProp.clusters[prop_stats[[tissue]]$FDR < 0.05]) %>%
    ggplot(aes(x = treatment, y = cell_prop, color = SCT_snn_res.0.5))+
    geom_point(position = position_jitter(width = 0.1), size = 2, shape = 1)+
    facet_wrap(~SCT_snn_res.0.5, scale = "free_y", nrow = 1)+
    expand_limits(y = 0)+
    stat_summary(fun = mean, shape = "-", size = 2, color = "black")+
    theme_minimal(8)+
    theme(panel.border = element_rect(fill = "transparent"),
          legend.position = "none",
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))+
    labs(x = "", y = "cluster proportion")
  ggsave(outfile("_sigcellproportions_points.png", tissue), dpi = 300,
         plot = plt, width = 5, height = 2)
  
}
