rm(list = ls())
library(dplyr)
library(ggplot2)
library(stringr)
library(tidyr)
library(kableExtra)
tissues = c("colon","liver","small_intestine","spleen")

# load data
results = data.frame()
for (tissue in tissues){
  path = paste0("./output/cellranger_multi/",
                tissue,
                "/outs/per_sample_outs/",
                tissue,
                "/metrics_summary.csv")
  results = results %>% rbind(
                  readr::read_csv(path) %>%
                    mutate(tissue = tissue)
                  )
}

# save pretty table of library stats for each tissue (GEX)
results %>%
  filter(Category == "Library") %>%
  filter(`Library Type` == "Gene Expression") %>%
  #filter(`Grouped By` == "Fastq ID") %>%
  select(tissue, `Metric Name`, `Metric Value`) %>%
  distinct() %>%
  pivot_wider(names_from = "tissue", 
              values_from = "Metric Value") %>%
  kableExtra::kable() %>%
  kableExtra::kable_classic() %>%
  kableExtra::save_kable("./output/plots_and_tables/cellranger/cellranger_GEX_library_stats_table.pdf")

# save pretty table of cells stats for each tissue (GEX)
results %>%
  filter(Category == "Cells") %>%
  filter(`Library Type` == "Gene Expression") %>%
  select(tissue, `Metric Name`, `Metric Value`) %>%
  distinct() %>%
  pivot_wider(names_from = "tissue", 
              values_from = "Metric Value") %>%
  kableExtra::kable() %>%
  kableExtra::kable_classic() %>%
  kableExtra::save_kable("./output/plots_and_tables/cellranger/cellranger_GEX_cells_stats_table.pdf")


# save pretty table of library stats for each tissue (Custom)
results %>%
  filter(Category == "Library") %>%
  filter(`Library Type` == "Custom Feature") %>%
  #filter(`Grouped By` == "Fastq ID") %>%
  select(tissue, `Metric Name`, `Metric Value`) %>%
  distinct() %>%
  pivot_wider(names_from = "tissue", 
              values_from = "Metric Value") %>%
  kableExtra::kable() %>%
  kableExtra::kable_classic() %>%
  kableExtra::save_kable("./output/plots_and_tables/cellranger/cellranger_Custom_library_stats_table.pdf")

# save pretty table of cells stats for each tissue (Custom)
results %>%
  filter(Category == "Cells") %>%
  filter(`Library Type` == "Custom Feature") %>%
  select(tissue, `Metric Name`, `Metric Value`) %>%
  distinct() %>%
  pivot_wider(names_from = "tissue", 
              values_from = "Metric Value") %>%
  kableExtra::kable() %>%
  kableExtra::kable_classic() %>%
  kableExtra::save_kable("./output/plots_and_tables/cellranger/cellranger_Custom_cells_stats_table.pdf")


# save pretty table of library stats for each tissue (VDJ)
results %>%
  filter(Category == "Library") %>%
  filter(`Library Type` == "VDJ T") %>%
  #filter(`Grouped By` == "Fastq ID") %>%
  select(tissue, `Metric Name`, `Metric Value`) %>%
  distinct() %>%
  pivot_wider(names_from = "tissue", 
              values_from = "Metric Value") %>%
  kableExtra::kable() %>%
  kableExtra::kable_classic() %>%
  kableExtra::save_kable("./output/plots_and_tables/cellranger/cellranger_VDJ_library_stats_table.pdf")

# save pretty table of cells stats for each tissue (Custom)
results %>%
  filter(Category == "Cells") %>%
  filter(`Library Type` == "VDJ T") %>%
  select(tissue, `Metric Name`, `Metric Value`) %>%
  distinct() %>%
  pivot_wider(names_from = "tissue", 
              values_from = "Metric Value") %>%
  kableExtra::kable() %>%
  kableExtra::kable_classic() %>%
  kableExtra::save_kable("./output/plots_and_tables/cellranger/cellranger_VDJ_cells_stats_table.pdf")



