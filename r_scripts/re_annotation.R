rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)
source("./r_scripts/functions_and_constants.R")

# the point of this is to 

# a) run singleR on the clusters
# b) make a report with all the annotation data for each cluster
#    under it
# c) use b to re-label the clusters so they mostly match across tissues

seurats = readRDS(file = "./output/intermediate_objects/seurats_from_sctype_seurat_findmarkers_ADTs.RDS")

# we predict on immgen AND the full mouse atlas with singleR
library(celldex)
library(SingleR)

ref = celldex::ImmGenData()
ref2 = celldex::MouseRNAseqData()

for (tissue in tissues){
  sce <- as.SingleCellExperiment(seurats[[tissue]])
  
  annotations = SingleR(test = sce, ref = ref, 
                        labels = ref$label.main)
  seurats[[tissue]]$singleR_immgen_prediction = annotations$labels
  seurats[[tissue]]$singleR_immgen_maxscore = apply(annotations$scores,
                                                    1, max)
  
  annotations2 = SingleR(test = sce, ref = ref2, 
                         labels = ref2$label.main)
  seurats[[tissue]]$singleR_mousernaseq_prediction = annotations2$labels
  seurats[[tissue]]$singleR_mousernaseq_maxscore = apply(annotations2$scores,
                                                         1, max)
}
## lets do sctype again but with more stuff
source("./r_scripts/sctype_expanded.R")

# now we make two sets of predictions for sctype
# 1) a new "combined" prediction that groups immune ref and the ref of the tissue in question
# 2) the original imune-only one
for (tissue in tissues){
  # get scaled counts and make the symbols Human-like
  scaled_counts =  as.matrix(seurats[[tissue]][["RNA"]]$data)
  rownames(scaled_counts) = toupper(rownames(scaled_counts))
  
  # run the function
  celltype_predictions = sctype_score(scRNAseqData = scaled_counts,
                                  scaled = TRUE,
                                  gs = sctype_genesets[[tissue]]$gs_positive, 
                                  gs2 = sctype_genesets[[tissue]]$gs_negative)

  max_scores = rowMax(t(celltype_predictions))
  names(max_scores) = rownames(t(celltype_predictions))
  predictions = apply(t(celltype_predictions),
                      1,
                      function(x){
                        rownames(celltype_predictions)[x == max(x)][1]
                      }) 
  seurats[[tissue]]$sctype_combined_prediction = predictions
  seurats[[tissue]]$sctype_combined_maxscore = max_scores
  
  # now repeat for immune only
  
  immune_predictions = sctype_score(scRNAseqData = scaled_counts,
                                      scaled = TRUE,
                                      gs = orig_immune_geneset$gs_positive, 
                                      gs2 = orig_immune_geneset$gs_negative)
  
  max_immune_scores = rowMax(t(immune_predictions))
  names(max_immune_scores) = rownames(t(immune_predictions))
  predictions = apply(t(immune_predictions),
                      1,
                      function(x){
                        rownames(immune_predictions)[x == max(x)][1]
                      }) 
  seurats[[tissue]]$sctype_immune_prediction = predictions
  seurats[[tissue]]$sctype_immune_maxscore = max_immune_scores
}

# we save these
saveRDS(seurats,
       "./output/intermediate_objects/seurats_from_re_annotation.RDS")

## make alluvial plots comparing predictions
library(ggalluvial)

for (tissue in tissues){
  seurats[[tissue]]@meta.data %>%
  group_by(sctype_immune_prediction,
           sctype_combined_prediction) %>%
  summarize(n = n()) %>%
  ggplot(aes(axis1 = sctype_combined_prediction, 
             axis2 = sctype_immune_prediction,
             y = n)) +
  scale_x_discrete(limits = c("sctype_combined_prediction",
                              "sctype_immune_prediction"), 
                   labels = c("sctype combined",
                              "sctype immune only"),
                   expand = c(.2, .05)) +
  xlab("typer") +
  geom_alluvium() +
  geom_stratum() +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), 
            size = 2)+
  labs(x = "cell typing algorithm / database",
        y = "# cells")+
  theme_minimal(8)
ggsave(paste0("./output/plots/re_annotation/",
              tissue,
              "_alluvial_sctype_im_vs_combined.png"),
       dpi = 300, width = 6, height = 6)

seurats[[tissue]]@meta.data %>%
  group_by(singleR_immgen_prediction,
           sctype_combined_prediction,
           singleR_mousernaseq_prediction) %>%
  summarize(n = n()) %>%
  ggplot(aes(axis1 = singleR_immgen_prediction,
             axis2 = sctype_combined_prediction, 
             axis3 = singleR_mousernaseq_prediction,
             axis4 = singleR_immgen_prediction,
             y = n)) +
  scale_x_discrete(limits = c("singleR_immgen_prediction",
                              "sctype_combined_prediction",
                              "singleR_mousernaseq_prediction",
                              "singleR_immgen_prediction2"), 
                   labels = c("singleR immgen",
                              "sctype combined",
                              "singleR mousernaseq",
                              "singleR immgen (again)"),
                   expand = c(.2, .05)) +
  xlab("typer") +
  geom_alluvium() +
  geom_stratum() +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), 
            size = 2)+
  labs(x = "cell typing algorithm / database",
       y = "# cells")+
  theme_minimal(8)
ggsave(paste0("./output/plots/re_annotation/",
              tissue,
             "_alluvial_sctype_singleR.png"),
       dpi = 300, width = 8, height = 6)
}

### Add the labels to the current clusters
cluster_column = "SCT_snn_res.0.5"


### the way sctype collapses to cluster is by finding the max summed score,
### NOT max per cell then the most frequent label. So we'll follow that approach
for (tissue in tissues){
seurats[[tissue]]@meta.data  = seurats[[tissue]]@meta.data %>%
  tibble::rownames_to_column("cellname") %>%
  left_join(
  seurats[[tissue]]@meta.data %>%
    group_by(.data[[cluster_column]], singleR_immgen_prediction) %>%
    summarize(score = sum(singleR_immgen_maxscore)) %>%
    group_by(.data[[cluster_column]]) %>%
    summarize(singleR_immgen_clusterlabel = singleR_immgen_prediction[score == max(score)]) %>%
    merge(
      seurats[[tissue]]@meta.data %>%
        group_by(.data[[cluster_column]], singleR_mousernaseq_prediction) %>%
        summarize(score = sum(singleR_mousernaseq_maxscore)) %>%
        group_by(.data[[cluster_column]]) %>%
        summarize(singleR_mousernaseq_clusterlabel = singleR_mousernaseq_prediction[score == max(score)])
    ) %>%
    merge(
      seurats[[tissue]]@meta.data %>%
        group_by(.data[[cluster_column]], sctype_combined_prediction) %>%
        summarize(score = sum(sctype_combined_maxscore)) %>%
        group_by(.data[[cluster_column]]) %>%
        summarize(sctype_combined_clusterlabel = ifelse(
           max(score) < n()/4, "unknown",
           sctype_combined_prediction[score == max(score)]))
    )
  ) %>%
  tibble::column_to_rownames("cellname") 
}


### UMAP with the new cluster labels
for (tissue in tissues){
seurats[[tissue]]@meta.data %>%
  as.data.frame() %>%
  tibble::rownames_to_column("cellname") %>% 
  left_join(
    seurats[[tissue]]@reductions$umap@cell.embeddings %>%
      as.data.frame() %>%
      tibble::rownames_to_column("cellname")
  ) %>% 
  mutate(sctype_and_singleR = paste(paste0(SCT_snn_res.0.5, ")"), 
                                    sctype_combined_clusterlabel,
                                    singleR_immgen_clusterlabel,
                                    singleR_mousernaseq_clusterlabel,
                                    sep = "\n")) %>%
  mutate(sctype_and_singleR = factor(sctype_and_singleR,
                                     levels = unique(
                                       sctype_and_singleR[order(SCT_snn_res.0.5)]
                                     ))) %>%
  ggplot(aes(x = umap_1, y = umap_2, color = sctype_and_singleR))+
  geom_point(size = 0.2)+
  scale_color_manual(values = qualitative_palette,
                     guide = guide_legend("sctype-combined\nsR-immgen\nsR-mousernaseq"))+
  ggrepel::geom_text_repel(
    data = . %>%
      group_by(SCT_snn_res.0.5, sctype_and_singleR) %>%
      summarize(umap_1 = median(umap_1),
                umap_2 = median(umap_2)),
    aes(label = SCT_snn_res.0.5),
    min.segment.length = 0,
    color = "black", size = 6
  )+
  facet_wrap(~treatment, nrow = 2)+
  theme_minimal(8)+
  theme(panel.background = element_rect(fill = "transparent"))+
  labs(x = "umap 1", y = "umap 2")
ggsave(paste0("./output/plots/re_annotation/",
              tissue,
              "_umap_newlabels.png"),
       dpi = 300, width = 6, height = 6)
}


### examine the ADT tags with the new labeling
collapse_labels <- function(sctype_combined_prediction) {
  case_when(
    str_detect(sctype_combined_prediction, "T cells") |
      str_detect(sctype_combined_prediction, "killer") |
      str_detect(sctype_combined_prediction, "-like") ~ "T cells",
    str_detect(sctype_combined_prediction, "B cells") ~ "B cells",
    str_detect(sctype_combined_prediction, "onocytes") ~ "Monocytes",
    str_detect(sctype_combined_prediction, "Myeloid") |
    str_detect(sctype_combined_prediction, "rythro") |
      str_detect(sctype_combined_prediction, "Megakaryo") |
      str_detect(sctype_combined_prediction, "Platelets") ~ "Ery(Mye)throid lineage",
    str_detect(sctype_combined_prediction, "phils") |
      str_detect(sctype_combined_prediction, "Macrophages") |
      str_detect(sctype_combined_prediction, "Granulocytes") ~ "Granulocytes",
    str_detect(sctype_combined_prediction, "HSC/MPP") |
      str_detect(sctype_combined_prediction, "Hemato") |
      str_detect(sctype_combined_prediction, "Progen") ~ "Hematopoietic Progenitors",
    str_detect(sctype_combined_prediction, "Hepato") ~ "Hepatoblast/cytes",
    str_detect(sctype_combined_prediction, "Stroma") |
      str_detect(sctype_combined_prediction, "Mesothel")|
      str_detect(sctype_combined_prediction, "Mesench") ~ "Stroma/Mesothelial/Mesenchyme",
    str_detect(sctype_combined_prediction, "ENS")|
      str_detect(sctype_combined_prediction, "Chromaff") ~ "ENS/Chromaffin",
    
    str_detect(sctype_combined_prediction, "ndothe") ~ "Endothelial cells",
    TRUE ~ sctype_combined_prediction # Default case
  )
}
new_palette <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00", "#FFFF33", 
  "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62", 
  "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", 
  "#B3B3B3", "#F4A582", "#C6DBEF", "#F1E2B3", "#BEBADA"
)

names(new_palette) = lapply(tissues,FUN = function(tissue){
  seurats[[tissue]]@meta.data %>%
    mutate(collapsed_sctype_prediction = 
             collapse_labels(sctype_combined_prediction)) %>%
    select(collapsed_sctype_prediction) %>%
    pull() %>% unique()
}) %>%
  do.call("c", .) %>% unique %>%
  collapse_labels()

for (tissue in tissues){
  
plt = seurats[[tissue]]@assays$HTO$data %>%  
   pheatmap::pheatmap(scale = "row",
                     color = colorRampPalette(c("purple", "black","green"))(50),
                     annotation_col = seurats[[tissue]]@meta.data %>%
                       mutate(collapsed_sctype_prediction = 
                                collapse_labels(sctype_combined_prediction)) %>%
                       select(collapsed_sctype_prediction),
                     annotation_colors = list(
                       collapsed_sctype_prediction = new_palette
                     ),
                     treeheight_row = 0,
                     treeheight_col = 40,
                     border_color = NA,
                     annotation_names_col = FALSE,
                     show_colnames = FALSE,
                     fontsize = 8)
ggsave(paste0("./output/plots/re_annotation/",tissue,
              "_ADT_heatmap_with_collapsed_sctype.png"),
       plot = plt, dpi = 300, width = 6, height = 3)

}



