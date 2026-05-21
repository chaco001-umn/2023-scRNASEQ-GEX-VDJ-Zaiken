rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)
source("./r_scripts/functions_and_constants.R")

# this script grabbed the functions from the sctype repo
source("./r_scripts/sctype.R")

# this is the resolution we choose to apply cluster-level results and 
# run findAllMarkers
resolution = "SCT_snn_res.0.5"
n_markers = 15
min_diff = 0.15  # how much the difference in fraction cells expressing between focal cluster and others must be to include top marker
# most clusters / tissues are fine with 0.5, but a few cases (cluster 6, colon) needed much lower
outfile = function(file_name, tissue, output_dir = "./output/plots_and_tables/sctype_seurat_findmarkers_ADTs/"){
  dir.create(output_dir, showWarnings = FALSE)
  paste0(output_dir,  tissue, file_name)
}

# this was generated in seurat_per_tissue_per_sample_QC.R
seurats = readRDS("./output/intermediate_objects/seurats_from_seurat_clustering.RDS")

# add treatment data
for (tissue in tissues){
  seurats[[tissue]]@meta.data$sample = treatments_from_samples(
    seurats[[tissue]]@meta.data$consensuscall
  )
  seurats[[tissue]]@meta.data$treatment = stringr::str_sub(
    seurats[[tissue]]@meta.data$sample, 1, -3
  )
}
##  RUN SCTYPE AND ADD TO METADATA

celltype_predictions = list()
for (tissue in tissues){
  # get scaled counts and make the symbols Human-like
  scaled_counts =  as.matrix(seurats[[tissue]][["RNA"]]$data)
  rownames(scaled_counts) = toupper(rownames(scaled_counts))
  
  # run the function
  celltype_predictions[[tissue]] = sctype_score(scRNAseqData = scaled_counts, scaled = TRUE,
                                      gs = gs_list$gs_positive, 
                                      gs2 = gs_list$gs_negative)
  
}

# put the sctype top hits, per cell and per cluster, into the metadata
for (tissue in tissues){
  seurats[[tissue]]@meta.data = join_sctype_cell_and_cluster_predictions(
    celltype_predictions,
    seurats, tissue,resolution)
}

##  RUN FINDALLMARKERS AND ADD TO METADATA

markers = list()
for (tissue in tissues){
  Idents(seurats[[tissue]]) = resolution
  markers[[tissue]] =  Seurat::FindAllMarkers(seurats[[tissue]], assay = "RNA",
                                      test.use = "wilcox", only.pos = TRUE)
}

# put the findmarkers top n_markers hits into the metadata, if they pass the min_diff filter
for (tissue in tissues){
  seurats[[tissue]]@meta.data = join_findmarkers_cluster_predictions(markers,
                                                                     seurats,
                                                            tissue,resolution,
                                                            n_markers,min_diff = min_diff)
}

#### MAKE QC / PERCENT BARPLOTS FOR FINDMARKERS AND SCYYPE

# these plots are kind of QC for findmarkers-- they show the percent cells
# expressing for the focal cluster and the other clusters for each of the top
# 10 marker genes per cluster, with the top being defined as the largest
# difference between pct.1 and pct.2
for (tissue in tissues){
  plt = plot_percent_expressing_from_findmarkers(markers, tissue, 
                                                 n_markers = n_markers, 
                                                 min_diff = min_diff)
  ggsave(outfile("_findmarkers_top_gene_percent_diff.png", tissue), dpi = 300,
         plot = plt, width = 8, height = 3.5)
}


# save clustered heatmaps of the prediction weights from sctype, with the cluster labels
for (tissue in tissues){
  plt =  make_sctype_heatmap(celltype_predictions, seurats, tissue)
  ggsave(outfile("_sctype_weights_heatmap.png", tissue), dpi = 300,
         plot = plt, width = 8, height = 4)
}


#This shows barplots of the main celltype calls from sctype split by cluster,
# with the top markers from findmarkers as the legend labels
for (tissue in tissues){
  plt =  make_sctype_maxcall_barplot_with_findmarkers_labels(seurats, 
                                                             tissue,
                                                             resolution,
                                                             min_frac = 0.03)
  ggsave(outfile("_sctype_maxcalls_barplot_with_findmarkers_labels.png", tissue), dpi = 300,
         plot = plt, width = 8, height = 4.5)
}

## show the number of cells per cluster 
for (tissue in tissues){
  plt = seurats[[tissue]]@meta.data %>% 
    group_by(treatment, sample, cell_label) %>%
    summarize(cells = n()) %>%
    ungroup() %>%
    tidyr::complete(treatment, sample, cell_label, fill = list(cells = 0)) %>%
    ggplot(aes(x = 0, y = cells, color = treatment, fill = cell_label,
               group = sample))+
    geom_bar(stat = "identity",position = position_dodge())+
    scale_color_manual(values = trt_colors$treatment)+
    scale_fill_manual(values = qualitative_palette,
                      guide = guide_legend(title = "Cluster / SCTtype top cells"))+
    facet_grid(cell_label~., scales = "free_y")+
    labs(x = "", y = "raw cell count")+
    theme_minimal(8)+
    theme(strip.text.y.right = element_blank(),
          legend.text = element_text(size = 5))
  ggsave(outfile("_cellcounts_per_cluster_and_sample_with_sctype_labels.png", tissue), dpi = 300,
         plot = plt, width = 4.5, height = 6)
}

#### UMAPS

# look at the max prediction on the umap. This function is per-celltype,
# it doesn't track by cluster
for (tissue in tissues){
  plt =  plot_maxcelltype_on_umap(celltype_predictions, seurats, tissue)
  ggsave(outfile("_sctype_maxcalls_on_umap.png", tissue), dpi = 300,
         plot = plt, width = 7, height = 5)
}

# look at the top celltype labels PER cluster
for (tissue in tissues){
  plt =  plot_sctype_on_umap(celltype_predictions, seurats, tissue,
                             resolution, 0.04, 0.05)
  ggsave(outfile("_sctype_per_cluster_on_umap.png", tissue), dpi = 300,
         plot = plt, width = 7, height = 5)
}

# plot the top n_marker marker genes per cluster
for (tissue in tissues){
  plt =  plot_findmarkers_per_cluster_on_umap(seurats, tissue,
                             resolution)
  ggsave(outfile("_findmarkers_per_cluster_on_umap.png", tissue), dpi = 300,
         plot = plt, width = 7, height = 5)
}

#####
# take a look at the ADT markers 
#####


#normalize the HTO data after subsetting out just the ADTs
for (tissue in tissues){
  seurats[[tissue]][["HTO"]] = subset(seurats[[tissue]][["HTO"]], 
                                      features = ADTs)
  seurats[[tissue]] = NormalizeData(seurats[[tissue]], 
                                    normalization.method = "CLR", 
                                    margin = 2, assay = "HTO")
}

# show the heuristic threshold, and save it
for (tissue in tissues){
  plt = seurats[[tissue]]@assays$HTO$data %>%
    t() %>%
    as.data.frame() %>%
    tidyr::pivot_longer(cols = everything(),
                        names_to = "ADT", values_to = "norm_count") %>%
    ggplot(aes(x = norm_count, y = ADT))+
    ggridges::geom_density_ridges(linewidth = 0.2)+
    stat_summary(fun = function(x){
      max(1, median(x) + sd(x))
    }, geom = "point", shape = "|", color = "black", size = 2)+
    theme_minimal(8)+
    labs(x = "log norm. counts")
  ggsave(outfile("_ADT_densities_and_thresholds.png", tissue), dpi = 300,
         plot = plt, width = 5, height = 3)
}


### examine squared and log10 transformations of the ADT counts
# - sort of looks like log transformation might clarify the peaks
# NOTE: the data were already CLR normalized, so the log transform is really log(log(x))
library(tidyr)
for (tissue in tissues){
plt = seurats[[tissue]]@assays$HTO$data %>%
  t() %>% 
  as.data.frame() %>%
  pivot_longer(cols = everything(),
               names_to = "ADT", values_to = "count") %>%
  mutate(raw = count,
         squared = count^2,
         log10 = log10(count)) %>%
  dplyr::select(-count) %>%
  pivot_longer(cols = -ADT,
               names_to = "transformation", values_to = "count") %>%  
  mutate(transformation = factor(transformation,
                                 levels = c("raw", "squared", "log10"))) %>%
  ggplot(aes(x = count))+
  geom_histogram(bins=25)+
  #scale_y_log10()+
  facet_wrap(transformation ~ ADT, scales = "free", nrow =3)+
  theme_minimal(8)+
  labs(x = "", y = "# cells")
  ggsave(outfile("_ADT_densities_after_transformation.png", tissue), dpi = 300,
         plot = plt, width = 10, height = 5)
}

# fit a gaussian mixture model with G = 2 to the data
# then find the threshold by predicting over an evenly spaced range
# and finding the datapoint where the prediction of the group membership is worst
# additionally, if the threshold is smaller than 90% of the median, we retry 5 times
get_gmm_thresh = function(y, retries = 5){
  library(mclust)
  mix = Mclust(y, G = 2)
  x_for_space = seq(from = min(y), to = max(y), length.out = 10000)
  prediction = predict(mix, newdata = x_for_space)
  prediction_diff = apply(prediction$z, 1, FUN = function(x) abs(x[1]-x[2]))
  thresh = x_for_space[prediction_diff == min(prediction_diff)][1]
  if (retries > 0 & thresh < (0.9 * median(y))){
    return(get_gmm_thresh(y, retries - 1))
  }
  c(thresh, unname(mix$parameters$mean))
}

# show the GMM threshold, and save it
for (tissue in tissues){
  plt = seurats[[tissue]]@assays$HTO$data %>%
  t() %>%
  as.data.frame() %>%
  tidyr::pivot_longer(cols = everything(),
                      names_to = "ADT", values_to = "norm_count") %>%
  ggplot(aes(x = norm_count, y = ADT))+
  ggridges::geom_density_ridges(linewidth = 0.2,)+
  #stat_summary(fun = function(x){
  #  median(x) + sd(x)
  #}, geom = "point", shape = "|", color = "black", size = 2)+
  stat_summary(fun = function(x){
    x = get_gmm_thresh(x)
    if (diff(x[2:3]) < 0.3 | x[1] < median(x)) return(NA)
    return(x[1])
  }, geom = "point", shape = "|", color = "blue", size = 2)+
  theme_minimal(8)+
  labs(x = "log norm. counts")
  ggsave(outfile("_ADT_densities_and_GMM_thresholds.png", tissue), dpi = 300,
         plot = plt, width = 5, height = 3)
}


# this behemoth in need of refactor 
# 1. adds back the GMM-based pos / neg data to metadata
# 2. saves heatmaps clustered and sorted
get_final_gmm_thresh = function(y){
  x = get_gmm_thresh(y)
  if (diff(x[2:3]) < 0.3 | x[1] < median(y)){return(Inf)}
  return(x[1])
}
for (tissue in tissues){
  tmp = seurats[[tissue]]@assays$HTO$data %>%
    t() %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cellname") %>% 
    tidyr::pivot_longer(cols =all_of(ADTs),
                        names_to = "ADT", values_to = "norm_count") %>% 
    group_by(ADT) %>%
    mutate(ADT_threshold = get_final_gmm_thresh(norm_count)) %>%
    group_by(cellname) %>%
    summarize(pos_ADTs = paste(ADT[norm_count > ADT_threshold],
                               collapse = ";")) %>%
    right_join(
      seurats[[tissue]]@meta.data %>%
        tibble::rownames_to_column("cellname")
    ) %>% 
    tibble::column_to_rownames("cellname") 
  
  # add it to the table
  for (ADT in ADTs){
    tmp[ADT] = stringr::str_detect(tmp$pos_ADTs, ADT)
  }
  seurats[[tissue]]@meta.data = tmp
  
  # make a heatmap
  tmp = tmp[,ADTs] %>%
    as.matrix()
  tmp[tmp] = 1
  
  # sort rows by cluster then treatment
  tmp = tmp[seurats[[tissue]]@meta.data %>%
    tibble::rownames_to_column("cellname") %>%
    arrange(SCT_snn_res.0.5, treatment) %>%
    pull("cellname"), ]
  cluster_colors = qualitative_palette[1:length(unique(
    seurats[[tissue]]@meta.data$SCT_snn_res.0.5
  ))]

  names(cluster_colors) = seurats[[tissue]]@meta.data %>%
    mutate(cell_label =
             stringr::str_remove_all(cell_label, "\n") 
    ) %>%
    mutate(cell_label = ifelse(
      stringr::str_count(cell_label) > 50,
      paste0(stringr::str_sub(cell_label,1 ,47), "..."),
      cell_label
    )) %>%
    arrange(SCT_snn_res.0.5) %>%
    pull(cell_label)%>%
    unique
  trt_colors[["cell_label"]]= cluster_colors
  
  trt_colors[["cell_label"]] = cluster_colors
  plt = tmp %>%
    t() %>%
    pheatmap::pheatmap(annotation_col =
                         seurats[[tissue]]@meta.data %>%
                         mutate(cell_label =
                                  stringr::str_remove_all(cell_label, "\n") 
                         ) %>%
                         mutate(cell_label = ifelse(
                           stringr::str_count(cell_label) > 50,
                           paste0(stringr::str_sub(cell_label,1 ,47), "..."),
                           cell_label
                         )) %>%
                         mutate(cell_label = 
                                  factor(cell_label,
                                         levels = unique(cell_label[order(
                                           SCT_snn_res.0.5
                                         )]))) %>%
                         dplyr::select(cell_label, treatment),
                       show_colnames = FALSE,
                       treeheight_row = 10, treeheight_col = 20,
                       annotation_colors = trt_colors,
                       fontsize = 6,
                       color = colorRampPalette(c("lightgray","black"))(2))
  ggsave(outfile("_GMM_ADT_positives_heatmap_clustered.png", tissue), dpi = 300,
         plot = plt, width = 8, height = 3)
  
  # here it is without the cells clustered, instead sorted by cluster
  

  plt = tmp %>%
    t() %>%
    pheatmap::pheatmap(annotation_col =
                         seurats[[tissue]]@meta.data %>%
                         mutate(cell_label =
                                  stringr::str_remove_all(cell_label, "\n") 
                                ) %>%
                         mutate(cell_label = ifelse(
                           stringr::str_count(cell_label) > 50,
                           paste0(stringr::str_sub(cell_label,1 ,47), "..."),
                           cell_label
                         )) %>%
                         mutate(cell_label = 
                                  factor(cell_label,
                                         levels = unique(cell_label[order(
                                           SCT_snn_res.0.5
                                         )]))) %>%
                         dplyr::select(cell_label, treatment),
                       cluster_cols = FALSE,
                       show_colnames = FALSE,
                       treeheight_row = 10, treeheight_col = 0,
                       annotation_colors = trt_colors,
                       fontsize = 6,
                       fontsize_row = 6,
                       color = colorRampPalette(c("lightgray","black"))(2))
  ggsave(outfile("_GMM_ADT_positives_heatmap_sorted.png", tissue), dpi = 300,
         plot = plt, width = 8, height = 2.5)
  
}
  
# make barcharts showing positives of ADTs per cluster
for (tissue in tissues){
  
  plt = seurats[[tissue]]@meta.data %>%
    select(SCT_snn_res.0.5, cell_label, top_markers, all_of(ADTs)) %>%
    tidyr::pivot_longer(all_of(ADTs), names_to = "ADT", values_to = "present") %>%
    filter(present) %>%
    group_by(cell_label, ADT) %>%
    summarize(n_pos = n()) %>%
    ungroup() %>%
    tidyr::complete(cell_label, ADT, fill =list(n_pos= 0)) %>%
    ggplot(aes(x = cell_label,y = n_pos, fill = cell_label))+
    geom_bar(stat = "identity", position = position_dodge())+
    facet_wrap(~ADT, ncol = 1, scales = "free")+
    scale_fill_manual(values = qualitative_palette,
                      guide = guide_legend("cluster: top sctype calls"))+
    theme_minimal(8)+
    theme(axis.text.x = element_blank(),
          legend.text = element_text(size = 5),
          axis.text.y = element_text(size = 4))+
    labs(x = "", y = "# cells positive")
  ggsave(outfile("_GMM_ADT_positives_n_by_cluster.png", tissue), dpi = 300,
         plot = plt, width = 5, height = 5)
}
 

# make the UMAPs with the ADT tags on top
for (tissue in tissues){
  plt = plot_adt_tags_on_umap(seurats, tissue)
  ggsave(outfile("_umap_with_norm_ADT.png", tissue), dpi = 300,
         plot = plt, width = 7, height = 7.5)
}



# take a look at proportions barplots by cluster / sctype

for (tissue in tissues){
  plt = seurats[[tissue]]@meta.data %>% 
    ggplot(aes(x = sample, fill = cell_label))+
    geom_bar(position = position_fill())+
    coord_flip()+
    labs(x = "",
         y = "cell fraction")+
    theme_minimal(6)
  ggsave(outfile("_sctype_cluster_prop_barplots.png",tissue),
         plot = plt, dpi = 300, width = 7, height = 5)
}

saveRDS(seurats, file = "./output/intermediate_objects/seurats_from_sctype_seurat_findmarkers_ADTs.RDS")
