.libPaths("./software/R_4.4/")
reinstall = TRUE
if (reinstall){
  install.packages("renv")
  renv::init(bioconductor = TRUE)
  renv::install("Seurat", type = "binary")
  renv::install("devtools")
  BiocManager::install("DropletUtils")
  BiocManager::install("demuxmix")
  devtools::install_github(repo = 'bimberlab/cellhashR', 
                           ref = 'master', dependencies = TRUE, upgrade = 'always')
  renv::install("readr")
  renv::install("ggplot2")
  renv::install("kableExtra")
  renv::install("webshot2")
  renv::remove("preprocessCore")
  devtools::install_github('bmbolstad/preprocessCore', dependencies = T, 
                           upgrade = 'always', configure.args = '--disable-threading')
  renv::install("pheatmap")
  renv::install("ggbeeswarm")
  renv::install("glmGamPoi")
  
  library("reticulate")
  reticulate::use_condaenv("/home/blazpano/shared/RI_Analysis/Project_020_GVHD_By_Organ/software/cellhashr")
  reticulate::py_config()
  py_install("python-igraph")
  py_install("leidenalg", forge = TRUE)
  
  devtools::install_github('immunogenomics/presto')
  renv::install("openxlsx")
  renv::install("HGNChelper")
  renv::install("mclust")
  renv::install("DESeq2")
  renv::install("clusterProfiler")
  renv::install("org.Mm.eg.db")
  renv::install("writexl")
  
  renv::install("speckle")
  renv::install("SingleR")
  renv::install("celldex")
  renv::install("msigdbr")
  renv::install("metap")
}

renv::snapshot()
