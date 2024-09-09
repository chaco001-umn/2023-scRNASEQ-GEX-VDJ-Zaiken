#!/bin/bash
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --partition=agsmall
#SBATCH --mem=498000mb
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBATCH --job-name=cellranger_purified_t_cells
#SBATCH -A blazpano

# this script was given to me by mmacchie

module load umgc/1.0
module load cellranger/8.0.1

#mro: v4.0.12
#mrp: v4.0.12
#python: Python 3.10.8
#numpy: 1.24.4
#scipy: 1.10.1
#pysam: 0.21.0
#h5py: 3.9.0
#pandas: 2.1.4
#STAR: 2.7.2a
#samtools: samtools 1.16.1

# Set variables
MULTI_CSV="/home/blazpano/shared/RI_Analysis/Project_020_GVHD_By_Organ/input/cellranger_metadata/multi_purified_t_cells.csv"

# Change the working directory
OUT_DIR="/home/blazpano/shared/RI_Analysis/Project_020_GVHD_By_Organ/output/cellranger_multi/"
mkdir -p ${OUT_DIR}
cd ${OUT_DIR}


echo -n "Ran: "
date

# Run cellranger multi 
cellranger multi --id="purified_t_cells" \
--csv=${MULTI_CSV} \
--localmem=480 \
--localcores=32 \

echo -n "Done: "
date