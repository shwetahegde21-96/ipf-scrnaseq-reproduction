#!/bin/bash
#SBATCH --job-name=scanpy_cluster
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --output=/courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/results/03_filter_cluster_%j.log
module load anaconda3/2024.06
source activate /courses/BINF6430.202710/students/hegde.shw/finalproject/envs/scanpy
python /courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/scripts/03_filter_cluster.py
