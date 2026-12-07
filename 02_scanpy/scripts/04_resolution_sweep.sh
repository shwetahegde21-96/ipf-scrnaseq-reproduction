#!/bin/bash
#SBATCH --job-name=louvain_res
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=/courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/results/04_resolution_sweep_%j.log
module load anaconda3/2024.06
source activate /courses/BINF6430.202710/students/hegde.shw/finalproject/envs/scanpy
python /courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/scripts/04_resolution_sweep.py
