#!/bin/bash
#SBATCH --job-name=snn
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=160G
#SBATCH --time=10:00:00
#SBATCH --output=/scratch/%u/ipf_scanpy/results/06c_snn_%j.log
module load anaconda3/2024.06
source activate /courses/BINF6430.202710/students/hegde.shw/finalproject/envs/scanpy
python /scratch/$USER/ipf_scanpy/scripts/06c_snn.py
