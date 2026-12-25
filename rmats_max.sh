#!/bin/bash
#SBATCH --ntasks-per-node=1
#SBATCH -N 1
#SBATCH -o outputfile_rmats
#SBATCH -e errorfile_rmats
#SBATCH -t 72:00:00
#SBATCH -J rmats
#SBATCH -p normal

cd dir

python rmats.py --b1 max_t.txt --b2 max_c.txt --gtf Gambusia_affinis.ASM309773v1.108.gtf --tmp max_tmp --od max_mf -t paired --readLength 150 --libType fr-firststrand --cstat 0.0001 --variable-read-length --novelSS


#fr-firststrand means the aligned strand of the first read is not used as the original strand and instead the other strand is used as the original, and in htseq-count the parameter should be set as -s reverse
#max_t.txt and max_c.txt are the files containing directories of sorted bam files