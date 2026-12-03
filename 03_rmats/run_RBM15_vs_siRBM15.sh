module load rmats/4.3.0

rmats.py \
--gtf /tscc/projects/ps-yeolab3/bay001/annotations/GRCh38/gencode_v40/gencode.v40.annotation.gtf \
--b1 /tscc/nfs/home/bay001/projects/tao_circrna_20240812/permanent_data/nextflow_rnaseq/rmats/RBM15.txt \
--b2 /tscc/nfs/home/bay001/projects/tao_circrna_20240812/permanent_data/nextflow_rnaseq/rmats/siRBM15.txt \
--od /tscc/nfs/home/bay001/projects/tao_circrna_20240812/permanent_data/nextflow_rnaseq/rmats/RBM15_vs_siRBM15 \
--tmp /tscc/nfs/home/bay001/projects/tao_circrna_20240812/permanent_data/nextflow_rnaseq/rmats/RBM15_vs_siRBM15/tmp \
-t paired \
--libType fr-firststrand \
--readLength 100 \
--variable-read-length \
--nthread 8 