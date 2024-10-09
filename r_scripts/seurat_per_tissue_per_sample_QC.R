##
# packages are in renv.  /panfs/jay/groups/21/blazpano/shared/RI_Analysis/Project_020_GVHD_By_Organ/renv/library/linux-rocky-8.10/R-4.4/x86_64-pc-linux-gnu
# need to module load glpk/5.0-gcc-8.2.0-dh5jstu in the environment first
#
rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)
source("./r_scripts/functions_and_constants.R")
outfile = function(file_name, tissue, output_dir = "./output/plots_and_tables/seurat_QC/"){
  paste0(output_dir,  tissue, file_name)
}
# load the data for each tissue.
# we use the filtered data because we dont want barcodes that are associated
# with fewer than ~100 UMIs 

raw_counts = sapply(tissues,
                     FUN = function(tissue){
                       Read10X(matrices_dirs[[tissue]]) 
                     }, USE.NAMES = TRUE,simplify = FALSE)

# [1] "Gene Expression" "Custom"
# vdj data will need to be added separately

# Load Gene Expression Data into the Seurat Object
seurats = sapply(tissues,
          FUN = function(tissue){
            CreateSeuratObject(counts = Matrix::Matrix(
              as.matrix(raw_counts[[tissue]]$`Gene Expression`), 
              sparse = T), 
              project = tissue)
          }, USE.NAMES = TRUE,simplify = FALSE)

# The HTO and ADT data are both in Custom and will go into HTO
# not sure how to assign in apply so using a loop
for (tissue in tissues){
  seurats[[tissue]][["HTO"]] = CreateAssayObject(counts = raw_counts[[tissue]]$Custom)
}

######
## append cellHashR data -- this is done roughly manually because appendCellHashing expects
## an older version of seurat
##
## NOTES: for now, using the full consensus for liver, spleen, colon because that looked good 
##.       (for colon all 3 tries were similarly okayish)
##.       for small_intestine, using the "fewer_methods" consensus
######
for (tissue in tissues){
  cellhashr_results_file = paste0("./output/plots_and_tables/cellhashR/", tissue, "_cellhashr_results.txt")
  df = readr::read_table(cellhashr_results_file)
  
  ## seurat adds a "-#" prefix for each capture cell. There is only 1, so we just add 1 here too. 
  df$cellbarcode <- paste0(df$cellbarcode,"-1")
  # subset the seurat object to common cells (cells with HTOs)
  seurats[[tissue]] = subset(seurats[[tissue]],cells = df$cellbarcode)
  
  # Add the cellhashR results to the data frame
  seurats[[tissue]]@meta.data = seurats[[tissue]]@meta.data %>%
    tibble::rownames_to_column("cellbarcode") %>%
    left_join(df) %>%
    tibble::column_to_rownames("cellbarcode")
}


# quick test--are percentageFeature calculated on normalized data?? no - I tested by 
# scattering percent.mt pre- and post-normalization and got a line through y=x,
# so am deleting test code but leaving this comment.


###
# collate some other QC covariates
# cell cycle scores, percent_mito and percent_ribo
###

to_mus <- function(x) {
  paste0(substr(x,1,1), tolower(substr(x,2,nchar(x))))
}
for (tissue in tissues){
  # must normalize for cellcycle scoring, even though we'll do a better normalization later
  seurats[[tissue]] <- NormalizeData(seurats[[tissue]])
  
  seurats[[tissue]] = PercentageFeatureSet(seurats[[tissue]], pattern = "^mt-", col.name="percent_mito") 
  seurats[[tissue]] = PercentageFeatureSet(seurats[[tissue]],"^Rp[sl]", col.name = "percent_ribo")
  # cc.genes is from seurat -- a helper list of human-named cell cycle genes
  seurats[[tissue]] = Seurat::CellCycleScoring(seurats[[tissue]], 
                         s.features = to_mus(cc.genes$s.genes),
                         g2m.features = to_mus(cc.genes$g2m.genes))
  seurats[[tissue]]$CC.Difference = seurats[[tissue]]$S.Score - seurats[[tissue]]$G2M.Score
}

# note--somewhere along the line I was repeating data, so check here:
seurats[["colon"]]@meta.data %>% head
seurats[["liver"]]@meta.data %>% head
seurats[["small_intestine"]]@meta.data %>% head
seurats[["spleen"]]@meta.data %>% head


###
# make plots of the four most relevant QC metrics
##
library(ggbeeswarm)
library(gridExtra)
make_QC_plots = function(metadata, category_colors, 
                         features_thresh = 200,
                         ncount_thresh = 600,
                         mito_thresh = 15,
                         ribo_thresh = 30){
  a= metadata %>%
    ggplot(aes(x = consensuscall, y = nFeature_RNA, fill = consensuscall))+
    scale_fill_manual(values = category_colors)+
    geom_violin()+
    ggbeeswarm::geom_quasirandom(size = 0.05, alpha = 0.5)+
    scale_y_log10()+
    geom_hline(yintercept = features_thresh)+
    theme_bw(12)+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))+
    theme(legend.position = "none")+
    labs(x = "", y = "nFeature (RNA)")
  b = metadata %>%
    ggplot(aes(x = consensuscall, y = nCount_RNA, fill = consensuscall))+
    scale_fill_manual(values = category_colors)+
    geom_violin()+
    scale_y_log10()+
    ggbeeswarm::geom_quasirandom(size = 0.05, alpha = 0.5)+
    geom_hline(yintercept = ncount_thresh)+
    theme_bw(12)+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))+
    theme(legend.position = "none")+
    labs(x = "", y = "nCount (RNA)")
  c = metadata %>%
    ggplot(aes(x = consensuscall, y = percent_mito, fill = consensuscall))+
    scale_fill_manual(values = category_colors)+
    geom_violin()+
    ggbeeswarm::geom_quasirandom(size = 0.05, alpha = 0.5)+
    theme_bw(12)+
    geom_hline(yintercept = mito_thresh)+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))+
    theme(legend.position = "none")+
    labs(x = "", y = "% mitochondrial")
  d = metadata %>%
    ggplot(aes(x = consensuscall, y = percent_ribo, fill = consensuscall))+
    scale_fill_manual(values = category_colors)+
    geom_violin()+
    ggbeeswarm::geom_quasirandom(size = 0.05, alpha = 0.5)+
    theme_bw(12)+
    geom_hline(yintercept = ribo_thresh)+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))+
    theme(legend.position = "none")+
    labs(x = "", y = "% ribosomal")
  grid.arrange(a,b,c,d)
}

for (tissue in tissues){
  plt = make_QC_plots(seurats[[tissue]]@meta.data, category_colors = category_colors)
  ggsave(outfile("_QC_violin.png", tissue), dpi = 300,
         plot = plt, width = 8, height = 6)
  ggsave(outfile("_QC_violin.pdf", tissue), dpi = 300,
         plot = plt, width = 8, height = 6)  
}

# filter out to singlets, then filter on features
for (tissue in tissues){
  Idents(seurats[[tissue]] ) = "consensuscall.global"
  seurats[[tissue]] = subset(seurats[[tissue]],idents = "Singlet")
  seurats[[tissue]] = subset(seurats[[tissue]], 
                             subset =  percent_mito < 15 & nFeature_RNA > 200 & nCount_RNA > 1000)
  
}

# save the number of cells post-filtering
sapply(tissues, 
       FUN = function(tissue){
          table(seurats[[tissue]]$consensuscall)
        },
      simplify = TRUE) %>%
  t() %>%
  as.data.frame() %>%
  tibble::rownames_to_column("tissue") %>%
  readr::write_tsv(file = outfile("cells_per_sample_per_tissue.tsv", tissue = ""))

# save the list of seurat objects
saveRDS(seurats, file = "./output/intermediate_objects/seurats_from_seurat_per_tissue_per_sample_QC.RDS")
