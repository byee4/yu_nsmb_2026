#!/usr/bin/env bash

module load circstamp/a7c4316

export PYTHON_EGG_CACHE=/tscc/lustre/ddn/scratch/$USER
snakemake -s /tscc/projects/ps-yeolab4/software/circstamp/a7c4316/bin/circSTAMP_pipe/SnakeMain.smk \
    --configfile /tscc/nfs/home/bay001/projects/tao_circrna_20240812/permanent_data/RBM15_OE_KD_rar11_N2A/RBM15_OE_KD_rar11_N2A.yaml \
    --profile /tscc/projects/ps-yeolab4/software/circstamp/c89ea98/bin/circSTAMP_pipe/profiles/tscc2
