#!/bin/bash
#SBATCH --job-name=annot_snn
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/%u/ipf_scanpy/results/07b_annotate_snn_%j.log
module load anaconda3/2024.06
source activate /courses/BINF6430.202710/students/hegde.shw/finalproject/envs/scanpy
python /scratch/$USER/ipf_scanpy/scripts/07b_annotate_snn.py
