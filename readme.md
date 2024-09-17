## Repository for analysis of single cell data for Michael Zaiken. 

This repo contains analysis scripts but no data or references. 

This single cell experiment had eight samples per tissue type. Per tissue, four samples were control, and four samples had graft-versus-host-disease (GVHD). GVHD was induced by injection of millions of T cells. 

The samples were processed with 10x Chromium using TotalSeq-3 chemistry. There are three libraries per sample: GEX, VDJ, and FB (feature barcodes). FB had two purposes: 1) for sample de-multiplexing, and 2) for antibody capture of about 10 specific immune cell markers.

Each tissue was processed as a single capture. 

In addition, a GEX and TCR library of the injected T cells was sequenced as a 'T0' control.

### Cellranger

Cellranger multi was used for the multiplexed samples, because it claims to better call cells when GEX and VDJ are both present. 

The feature and library information for the cellranger runs is in ./input/cellranger_metadata as csv files. Each run required a "multi config csv" which is present for each tissue type ("multi_[tissue name].csv"). Additionally, each run required a feature csv, but since this was the same information for each tissue type, I only made one ("multi_features_colon.csv.)
The slurm scripts that ran cellranger are in ./scripts, and are called "cellranger_multi_[tissue name].sh". Each was submitted independenly. 

### R analysis

1. project dependencies are in project_setup.R
2. cellranger metrics were compiled in compile_cellranger_metrics.R
3. demultiplexing with cellhashR was done in cellhashR_per_tissue.R

Helper functions and whatnot (including a useful way to make a heatmap of all cellhashR results) is in functions_and_constants.R



