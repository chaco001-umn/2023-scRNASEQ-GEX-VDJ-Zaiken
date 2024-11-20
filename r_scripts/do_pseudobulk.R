rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)
library(DESeq2)
library(edgeR)
library(tidyr)
library(stringr)
source("./r_scripts/functions_and_constants.R")
outfile = function(file_name, tissue, output_dir = "./output/plots_and_tables/pseudobulk/"){
  dir.create(output_dir, showWarnings = FALSE)
  paste0(output_dir,  tissue, file_name)
}


min_reads_per_pseudobulk = 50000 

seurats = readRDS(file = "./output/intermediate_objects/seurats_from_sctype_seurat_findmarkers_ADTs.RDS")

##
# do pseudobulking with edgeR  here we keep by libsize rather than cell count
###

# make dgelists and add some metadata
dge_lists = list()
for (tissue in tissues){
  dge_lists[[tissue]] = Seurat2PB(seurats[[tissue]], 
                                  sample="consensuscall", 
                                  cluster="SCT_snn_res.0.5")
  dge_lists[[tissue]]$samples$treatment = treatments_from_samples(
    dge_lists[[tissue]]$samples$sample
    ) %>% 
    stringr::str_sub(1,-3)
  dge_lists[[tissue]]$samples$cluster_treatment = paste(dge_lists[[tissue]]$samples$cluster, 
                                                        dge_lists[[tissue]]$samples$treatment, sep = "_")
  
}

# make sample correlation heatmaps
for (tissue in tissues){
  y = dge_lists[[tissue]]
  
  cluster_palette = qualitative_palette[1:length(unique(y$samples$cluster))]
  names(cluster_palette) = as.character(1:length(cluster_palette))
  colors = list(treatment = trt_colors$treatment,
                cluster = cluster_palette)
  
  # sample correlations
  plt = cpm(y, log = TRUE) %>%
    cor %>%
    {.^2} %>%
    pheatmap::pheatmap(annotation_col = 
                         y$samples %>%
                         mutate(treatment = treatments_from_samples(sample) %>%
                                  stringr::str_sub(1,-3)) %>%
                         select(cluster, treatment),
                       annotation_colors = colors,
                       show_rownames = FALSE,
                       show_colnames = FALSE,
                       border_color = NA,
                       treeheight_row = 0,
                       treeheight_col = 20,
                       fontsize = 6)
  
  ggsave(outfile("_correlationmap.png",tissue),dpi = 300,
         plot = plt, width = 4, height = 3.25 )
  
  # create gene-sample heatmap
  cpmy = cpm(y, log = TRUE)
  cpmy = cpmy[rowSds(cpmy) > 0, ]
  cv = rowSds(cpmy) / rowMeans(cpmy)
  cpmy = cpmy[cv > sort(cv, decreasing = TRUE)[501], ]
  plt = cpmy %>%
    pheatmap::pheatmap(scale = "row",
                       annotation_col = 
                         y$samples %>%
                         mutate(treatment = treatments_from_samples(sample) %>%
                                  stringr::str_sub(1,-3)) %>%
                         select(cluster, treatment),
                       annotation_colors = colors,
                       show_rownames = FALSE,
                       fontsize = 6,
                       fontsize_row = 4,
                       treeheight_row =0,
                       show_colnames = FALSE,
                       border_color = NA)
  ggsave(outfile("_gene_sample_heatmap.png",tissue),dpi = 300,
         plot = plt, width = 4, height = 4 )
}

##### Filter dge_lists for samples with insufficient reads and genes with low expression
for (tissue in tissues){
  # toss samples with insufficient reads
  keep.samples <- rownames(dge_lists[[tissue]]$samples)[dge_lists[[tissue]]$samples$lib.size > min_reads_per_pseudobulk]
  dge_lists[[tissue]] = dge_lists[[tissue]][, keep.samples, keep = FALSE]
  
  # toss clusters that dont have at least 2 samples per treatment
  keep_clusters = dge_lists[[tissue]]$samples %>%
    group_by(cluster,treatment) %>%
    filter(n() >= 2) %>%
    select(cluster, treatment) %>%
    distinct() %>%
    group_by(cluster) %>%
    filter(n() == 2) %>%
    pull(cluster) %>% 
    unique
  
  keepers = (dge_lists[[tissue]]$samples$cluster %in% keep_clusters)
  dge_lists[[tissue]] = dge_lists[[tissue]][,keepers, keep = FALSE]
  
  # toss lowly expressed genes
  keep.genes <- filterByExpr(dge_lists[[tissue]], group=y$samples$cluster_treatment)
  dge_lists[[tissue]] <- dge_lists[[tissue]][keep.genes, , keep=FALSE]
  
  # normalize for depth
  dge_lists[[tissue]] <- normLibSizes(dge_lists[[tissue]])
  
}

# make PCA plots for each sample
for (tissue in tissues){
  y = dge_lists[[tissue]]
  
  # toss clusters that dont have at least 2 samples per treatment
  keep_clusters = y$samples %>%
    group_by(cluster,treatment) %>%
    filter(n() >= 2) %>%
    select(cluster, treatment) %>%
    distinct() %>%
    group_by(cluster) %>%
    filter(n() == 2) %>%
    pull(cluster) %>% 
    unique
  
  # generate PCA for each filter-passed cluster
  for (cluster in keep_clusters){
    plt =   generate_pseudobulk_pca(y, cluster)
    ggsave(outfile(paste0("PCA_cluster_", cluster, ".png"), tissue),
           plot = plt, dpi = 300, width = 3, height = 2.5)
  }
}

###### Do edgeR analysis
edger_results = list()
for (tissue in tissues){
  edger_results[[tissue]] = list()
  y = dge_lists[[tissue]]
  # toss clusters that dont have at least 2 samples per treatment
  keep_clusters = y$samples %>%
    group_by(cluster,treatment) %>%
    filter(n() >= 2) %>%
    select(cluster, treatment) %>%
    distinct() %>%
    group_by(cluster) %>%
    filter(n() == 2) %>%
    pull(cluster) %>% 
    unique
  
  # apply the stats to each cluster
  for (cluster in keep_clusters){
    cluster_string = paste0("cluster", cluster)
    y_sub = y[, str_detect(colnames(y), cluster_string)]
    design = model.matrix(~ treatment, data = y$samples[rownames(y$samples) %in% colnames(y_sub),])
    y_sub = estimateDisp(y_sub, design, robust = TRUE)
    fit <- glmQLFit(y_sub, design, robust=TRUE)
    qlf <- glmQLFTest(fit,coef = "treatmentcGVHD") %>% 
      as.data.frame() %>% 
      arrange(PValue) %>%
      mutate(FDR = p.adjust(PValue, method = "BH"))
    edger_results[[tissue]][[cluster]] = qlf
  }
}

# plot heatmap plots of sig results from edgeR
trt_colors$treatment = c(BMOnly = "blue", aGVHD = "green")
colors = list(treatment = trt_colors$treatment,
              cluster = cluster_palette)
for (tissue in tissues){
  for (cluster in names(edger_results[[tissue]]))
  {
    sig_genes = edger_results[[tissue]][[cluster]] %>%
      filter(FDR < 0.05 & abs(logFC) > 1) %>%
      arrange(FDR) %>% 
      slice_head(n = 100) %>%
      pull(gene)
    if (length(sig_genes) == 0){
      next
    }
    these_colors = colors
    these_colors$cluster = colors$cluster[names(colors$cluster) == cluster]
    plt = cpm(dge_lists[[tissue]], log = TRUE)[sig_genes, 
            rownames(dge_lists[[tissue]]$sample)[dge_lists[[tissue]]$samples$cluster == cluster]] %>%
      pheatmap::pheatmap(scale = "row", cluster_cols = FALSE,
                         annotation_col = dge_lists[[tissue]]$samples %>%
                           select(treatment, cluster) %>%
                           mutate(treatment = ifelse(treatment == "cGVHD", "aGVHD", treatment)),
                         annotation_colors = these_colors,
                         show_colnames = FALSE,
                         treeheight_row = 0,
                         fontsize = 6, fontsize_row = 4,
                         border_color = NA,
                         color = colorRampPalette(c("purple","black", "yellow"))(100))
    ggsave(outfile(paste0("_sigheatmap_cluster_",cluster, ".png"),tissue),
           plot = plt, dpi = 300, width = 3, height = 5)
  }
}


# plot volcano plots from edgeR
for (tissue in tissues){
  for (cluster in names(edger_results[[tissue]]))
  {
    plt = edger_results[[tissue]][[cluster]] %>%
      mutate(gene = ifelse(FDR < 0.05 & abs(logFC) > 1, gene, NA)) %>%
      ggplot(aes(x = logFC, y = -log10(FDR), label = gene))+
      geom_point(size = 1)+
      ggrepel::geom_text_repel(size = 2)+
      theme_minimal(8)+
      theme(panel.border = element_rect(fill = "transparent"))+
      labs(x = "logFC (aGVHD - BMOnly)", y = "-log10(FDR)", title = paste0("cluster = ",cluster))
    ggsave(outfile(paste0("_volcano_cluster_",cluster, ".png"),tissue),
           plot = plt, dpi = 300, width = 5, height = 4)
  }
}


#  apply GSEA to all clusters
library(clusterProfiler)
library(org.Mm.eg.db)
GSEA_results = list()
for (tissue in tissues){
  GSEA_results[[tissue]] = list()
  for (cluster in names(edger_results[[tissue]]))
  {
    deg_list = edger_results[[tissue]][[cluster]] %>%
      mutate(p_sign = sign(logFC) * -log10(PValue)) %>%
      arrange(desc(p_sign)) %>%
      pull(p_sign, name = gene)
   out = gseGO(deg_list,
               OrgDb = org.Mm.eg.db,
               keyType = "SYMBOL",eps = 0,
               minGSSize = 30, maxGSSize = 200,)
   # we only save if there are significant results
   if (nrow(out) > 0){
     out = simplify(out)
     GSEA_results[[tissue]][[cluster]] = out
   }
  }
}


# Plot the GSEA results as ridgeplots
for (tissue in tissues){
  for (cluster in names(GSEA_results[[tissue]]))
  {
    plt = (GSEA_results[[tissue]][[cluster]] %>% 
      ridgeplot())$data %>%
      tibble::rownames_to_column("gene") %>%
      separate("gene", into = c(NA, "gene"), "\\.") %>%
      group_by(category) %>%
      arrange(desc(abs(value))) %>%
      mutate(genes = paste(gene[1:15], collapse = ","),
             logfc_order = mean(value)) %>% 
      mutate(genes = str_remove_all(genes, ",NA")) %>%
      ungroup() %>%
      mutate(category = as.character(category)) %>%
      mutate(category = ifelse(str_count(category) > 60,
                               paste0(str_sub(category, 1, 57), "..."),
                               category)) %>%
      mutate(category = factor(category, levels = unique(
        category[order(logfc_order)]
      ))) %>%
      ggplot(aes(x = value, y = category))+
      ggridges::geom_density_ridges()+
      geom_text(data = . %>%
                  dplyr::select(-c(gene, p.adjust, value)) %>%
                  distinct(), 
                aes(x = 10, label = genes), hjust = 0, size = 2)+
      theme_minimal(8)+
      scale_x_continuous(expand = expansion(mult = c(0, 1.6)),
                         breaks = seq(from = -15, to = 10, by = 5))+
      labs(x = "log2FC (aGVHD - BMOnly)", y = "GO:BP")
    ggsave(outfile(paste0("_gseGO_ridgeplot_",cluster, ".png"),tissue),
           plot = plt, dpi = 300, width = 8, height = 4)
  }
}


## Save the results into excel spreadsheets
pseudobulk_results = list()
for (tissue in tissues){
  for (cluster in names(edger_results[[tissue]]))
  {
    pseudobulk_results[[paste0("DEG_", tissue, "_cluster_", cluster)]] = edger_results[[tissue]][[cluster]]
    pseudobulk_results[[paste0("gseGO_", tissue, "_cluster_", cluster)]] = GSEA_results[[tissue]][[cluster]] %>%
      as.data.frame()
    
  }
}
library(writexl)
writexl::write_xlsx(pseudobulk_results,
                    "./output/plots_and_tables/pseudobulk/pseudobulk_edger_and_gseGO.xlsx")
