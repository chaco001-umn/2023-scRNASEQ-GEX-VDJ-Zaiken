##
# packages are in renv.  /panfs/jay/groups/21/blazpano/shared/RI_Analysis/Project_020_GVHD_By_Organ/renv/library/linux-rocky-8.10/R-4.4/x86_64-pc-linux-gnu
# need to module load glpk/5.0-gcc-8.2.0-dh5jstu in the environment first
#
rm(list = ls())
library(dplyr)
library(tidyr)
library(pheatmap)
library(ggplot2)
source("./r_scripts/functions_and_constants.R")
dir.create(outfile("cellhashR"),showWarnings = FALSE)
outfile = function(file_name, tissue, output_dir = "./output/plots/cellhashR/"){
  paste0(output_dir,  tissue, file_name)
}
reticulate::use_condaenv("/home/blazpano/shared/RI_Analysis/Project_020_GVHD_By_Organ/software/cellhashr")
reticulate::py_config()
library(cellhashR)
#https://bimberlab.github.io/cellhashR/articles/V03-Benchmark-example.html
# GMM_demux installed in ./software/cellhashR minforge env
# same with demux_EMp
sample_barcodes = paste0("TotalSeq-C030", 1:8)
hto_per_tissue = sapply(tissues,
                        FUN = function(tissue){
                          pdf(outfile("_QC_plots.pdf", tissue),h=6,w=7)
                          tmp = ProcessCountMatrix(rawCountData = matrices_dirs[[tissue]],
                                             barcodeWhitelist =sample_barcodes,
                                             minCountPerCell = 5,
                                             metricsFile = outfile("_QC_metrics.txt",tissue),
                                             datatypeName = "Custom",
                                             doPlot = TRUE)
                          dev.off()
                          tmp
                        }, USE.NAMES = TRUE) 

# consensus demultiplexing -- this just produces the results, need 
# to use appendCellHashing to add to seurat object later
methods <- c("bff_raw", "bff_cluster","htodemux","gmm_demux","multiseq")


hto_calls_per_tissue = (
  sapply(tissues,
          FUN = function(tissue){
            pdf(outfile("_cellhashing_plots.pdf", tissue),h=6,w=7)
            tmp = GenerateCellHashingCalls(barcodeMatrix = hto_per_tissue[[tissue]], 
               methods = methods, 
               methodsForConsensus = methods[methods != "bff_raw"],
               metricsFile = outfile("_cellhashing_metrics.txt",tissue),
               bff_cluster.doublet_thresh=0.05,
               bff_cluster.neg_thresh=0.05,
               bff_cluster.dist_frac=0.1,
               maxAllowableDoubletRate = 0.35) # high in colon (0.23), higher in liver (0.28), highest in GMM_demux spleen (0.33)
            dev.off()
            tmp
  }, USE.NAMES = TRUE, simplify = FALSE))

# save the barcode-level results
sapply(tissues,
       FUN = function(tissue){
         write.table(hto_calls_per_tissue[[tissue]], 
                     file = outfile("_cellhashr_results.txt", tissue), 
                     sep = '\t', row.names = FALSE, quote = FALSE)
         
       })

# i want to make a heatmap that also annotation_col the calls
# arrangement is consensus single (by barcode), doublet, negative, discordant
# to make this how I wanted took some code so I put it in functions_and_constants.R
lapply(tissues,
       FUN = function(tissue){
         phm = make_pheatmap(hto_calls_per_tissue[[tissue]],hto_per_tissue[[tissue]])
         
         ggsave(outfile("_call_heatmap.pdf", tissue),
                plot = phm,width = 5, height = 7)
         ggsave(outfile("_call_heatmap.png", tissue),
                plot = phm,dpi = 300, width = 5, height = 7)
       })

###make simple tables to show later of the number, and rate, of singlets / doublets etc
lapply(tissues,
       FUN = function(tissue){
         tmp = readr::read_table(outfile("_cellhashing_metrics.txt",tissue),
                                 col_names = c("func", "category", "count")) %>%
           tidyr::separate(category, sep = "\\.", into = c("type", "method"),fill = "right") %>%
           as.data.frame() %>%
           filter(!is.na(method)) %>%
           filter(type != "cutoff") %>%
           group_by(method) %>%
           mutate(percent = signif(100 * count / sum(count),4)) %>%
           ungroup() %>%
           tidyr::pivot_longer(cols = c("count", "percent"), names_to = "metric", values_to = "value") %>%
           tidyr::pivot_wider(names_from = "method", values_from = "value") %>%
           mutate(type = factor(type, levels = c("Singlet", "Doublet", "Negative","NotCalled"))) %>%
           arrange(metric, type) %>%
           select(c(metric, type, multiseq, gmm_demux, htodemux, bff_cluster, bff_raw)) %>%
           readr::write_csv(file = outfile("_cellhashing_summary_table.csv", tissue))
       })

### make a simple table of the # of de-multiplexed cells per tissue
lapply(tissues,
       FUN = function(tissue){
         tmp = readr::read_table(outfile("_cellhashr_results.txt",tissue)) %>%
           filter(consensuscall.global == "Singlet") %>%
           group_by(consensuscall) %>%
           summarize(n = n()) %>%
           mutate(tissue = tissue)
       }) %>%
  do.call(rbind, .) %>%
  pivot_wider(names_from = consensuscall, values_from = n) %>%
  readr::write_csv(file = outfile("_cells_per_sample.csv", "all_tissues"))


# I'd like to repeat the previous but only look at the discordant calls
# to dig in there.  need to work on this to sort by the remainer callers calls
phm = make_pheatmap(hto_calls_per_tissue[[tissue]], hto_per_tissue[[tissue]],
                    discordant_only = TRUE)
ggsave(outfile("_discordantcall_heatmap.pdf", tissue),
       plot = phm,width = 5, height = 7)


#### callers that don't work: demuxem, demuxmix, dropletutils
