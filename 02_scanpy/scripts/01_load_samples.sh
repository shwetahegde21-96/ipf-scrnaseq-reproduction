#!/bin/bash
#SBATCH --job-name=scanpy_load
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/results/01_load_samples_%j.log
module load anaconda3/2024.06
source activate /courses/BINF6430.202710/students/hegde.shw/finalproject/envs/scanpy
python /courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/scripts/01_load_samples.py
