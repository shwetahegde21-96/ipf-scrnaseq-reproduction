#!/bin/bash
#SBATCH --job-name=recluster
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --output=/courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/results/06_remove_doublets_recluster_%j.log
module load anaconda3/2024.06
source activate /courses/BINF6430.202710/students/hegde.shw/finalproject/envs/scanpy
python /courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/scripts/06_remove_doublets_recluster.py
