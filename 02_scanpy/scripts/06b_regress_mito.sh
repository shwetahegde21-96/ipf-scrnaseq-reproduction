#!/bin/bash
#SBATCH --job-name=regress
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/%u/ipf_scanpy/results/06b_regress_mito_%j.log
module load anaconda3/2024.06
source activate /courses/BINF6430.202710/students/hegde.shw/finalproject/envs/scanpy
python /scratch/$USER/ipf_scanpy/scripts/06b_regress_mito.py
