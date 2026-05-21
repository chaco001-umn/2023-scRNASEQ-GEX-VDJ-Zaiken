

# load gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
# load cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

compile_genesets = function(){
  
  lapply(c("dplyr","HGNChelper","openxlsx"), library, character.only = T)
  
  sctype_genesets = list()
  db_ <- "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx";
  
  # prepare gene sets
  immune_gs <- gene_sets_prepare(db_, "Immune system")
  intestine_gs <- gene_sets_prepare(db_, "Intestine")
  spleen_gs <- gene_sets_prepare(db_, "Spleen")
  liver_gs <- gene_sets_prepare(db_, "Liver")
  sctype_genesets[["colon"]] = list(gs_positive = c(immune_gs$gs_positive,
                                                    intestine_gs$gs_positive),
                                    gs_negative = c(immune_gs$gs_negative,
                                                    intestine_gs$gs_negative))
  sctype_genesets[["small_intestine"]] = list(gs_positive = c(immune_gs$gs_positive,
                                                              intestine_gs$gs_positive),
                                              gs_negative = c(immune_gs$gs_negative,
                                                              intestine_gs$gs_negative))
  
  sctype_genesets[["spleen"]] = list(gs_positive = c(immune_gs$gs_positive,
                                                     spleen_gs$gs_positive),
                                     gs_negative = c(immune_gs$gs_negative,
                                                     spleen_gs$gs_negative))
  
  
  sctype_genesets[["liver"]] = list(gs_positive = c(immune_gs$gs_positive,
                                                    liver_gs$gs_positive),
                                    gs_negative = c(immune_gs$gs_negative,
                                                    liver_gs$gs_negative))
  sctype_genesets
}

message("use sctype_genesets[[tissue]] for sctype_score")
sctype_genesets = compile_genesets()
orig_immune_geneset = {
  db_ = "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_short.xlsx";
  immune_gs = gene_sets_prepare(db_, "Immune system")
  immune_gs
}
