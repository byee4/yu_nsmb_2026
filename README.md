# Large-scale RNA-binding protein tethering screen discovers modulators of circular RNA metabolism

Code by B. Yee for the computational analyses in:

Yu T, Her H-L, Hou K, Rothamel KL, Rhine K, Yee BA, Kan L, Liang Q, Xu S, Tang D, Choi C, Street LA, Naritomi J,
Nguyen G, Mizrahi O, Kwon EJ, Jovanovic M, Lai EC, Yeo GW. Large-scale RNA-binding protein tethering screen
discovers modulators of circular RNA metabolism. *Nat Struct Mol Biol* 33(11):1676-1689 (2026).
doi:[10.1038/s41594-026-01911-7](https://doi.org/10.1038/s41594-026-01911-7) (PMID 42983073, PMC13759317).

All paths in the code refer to TSCC storage (`/tscc/nfs/home/bay001/...`, `/tscc/projects/ps-yeolab3/bay001/...`).
Nothing here is runnable off TSCC without editing paths. Notebook outputs are cleared.
Data, figures and tables are not in this repo.

## Data accessions

SuperSeries **GSE314435**, with sub-series:

| Series | Content | B. Yee's part |
| --- | --- | --- |
| GSE277896 | circRNA-seq of 13 RBP overexpression / siRNA knockdowns in HEK293T (screen, one library per condition) and RBM15 OE / KD in N2A (3 replicates per condition) | N2A GTFs (06) and GEO submission; screen differential-expression tables are H.-L. Her's |
| GSE314433 | HEK293T RBM15 OE (vs FLAG) and KD (vs siNT) total RNA-seq, 3 replicates per condition | 01, 02, 03, 07 |
| GSE314431 | Ribosome profiling + matched RNA-seq, HEK293T | co-author |
| GSE314432 | LARP4B RIP-circRNA-seq and LARP4B eCLIP, HEK293T | co-author |
| GSE314434 | Drosophila nito RNAi / GOF total RNA-seq | co-author |

The paper text available to us has no data-availability statement; the accessions above are the GEO SuperSeries
records titled with the paper title.

## Contents

| Folder / file | What it does | Feeds |
| --- | --- | --- |
| `01_nfcore_rnaseq_hek293t/params_2025-04-12_00-50-11.json`, `software_versions.yml` | nf-core/rnaseq 3.13.2 run parameters and tool versions (STAR/Salmon, GRCh38 + GENCODE v40) for the HEK293T total RNA-seq (40 libraries incl. the RBM15 ones) | Methods "rRNA-depleted total RNA-seq and analysis"; GSE314433 |
| `02_deseq2/deseq2.ipynb`, `OE_vs_FLAG.tsv`, `si_vs_NT.tsv` | tximport + DESeq2 (R 4.2.3, DESeq2 1.38.3), RBM15 OE vs FLAG and siRBM15 vs siNT, volcano plots, RBM15 read-count plots, PCA | Extended Data Fig. 4a,b,d,e (probable) |
| `02_deseq2/annotate_circrnas.ipynb` | Annotates RBM15 positively regulated circRNA coordinates with parent genes (GENCODE v40), used to highlight linear cognates in the volcano plots | Extended Data Fig. 4d,e (probable) |
| `03_rmats/run_*.sh`, `{FLAG,RBM15,siNT,siRBM15}.txt` | rMATS 4.3.0 (module `rmats/4.3.0`), paired, `fr-firststrand`, GENCODE v40: RBM15_vs_FLAG, siRBM15_vs_siNT, siNT_vs_FLAG, siNT_vs_siRBM15, RBM15_vs_siRBM15 | Methods rMATS; Extended Data Fig. 5a,b |
| `03_rmats/summarize.py` | Filters rMATS output (FDR < 0.05, \|dPSI\| >= 0.1 by default), writes `significant_*` tables and summary counts | Extended Data Fig. 5a,b |
| `03_rmats/overlap_rmats_results.ipynb` | Overlaps significant skipped-exon events between comparisons and with parent genes / positions of RBM15 positively regulated circRNAs (Venn plots) | Extended Data Fig. 5a,b (probable) |
| `04_eclip_metagene/metagene.ipynb`, `plot_metagene.ipynb` | RBM15 and SRSF1 eCLIP (ENCODE K562 Skipper bigWigs, ENCSR196INN and ENCSR432XUP) signal in 150-nt windows around BSJs / flanking exon boundaries of the 760 RBM15-regulated circRNAs and around 893 significant skipped exons (siRBM15_vs_siNT); IP minus input | Extended Data Fig. 6e (confirmed: `RBM15_IP1`, `SRSF1_IP1`) |
| `05_rbm15_guide_design/guide_designer.py`, `inputs/circ.txt` | Finds the highest-eCLIP-enrichment 50-nt site inside RBM15 reproducible windows (K562) on given circRNAs and designs 20-nt guides | Fig. 5f-i guide sites (probable) |
| `06_ciriquant_n2a/RBM15_OE_KD_rar11_N2A.{csv,sh,yaml}` | circSTAMP pipeline (module `circstamp/a7c4316`: skewer, HISAT2, CIRI2, CIRIquant) on N2A RBM15 OE/KD circRNA-seq, mm10 + GENCODE vM25; includes the replicate DE definitions | GSE277896 N2A GTFs (confirmed); Fig. 7d-f, Extended Data Fig. 8d, Supplementary Table 5 inputs |
| `07_geo_processed/parse_processed_file.ipynb` | Subsets the merged Salmon transcript counts to the RBM15 OE/KD samples | GSE314433 `salmon.merged.transcript_counts.tsv.gz` (confirmed) |

### Evidence for the links

- **GSE314433**: md5 of the GEO file (uncompressed) = md5 of `permanent_data/GEO/RBM15_KD_OE_total_RNAseq/processed/salmon.merged.transcript_counts.tsv`
  = `785f728b14808b2a63dbce345107cee4`, which is the output of `07_geo_processed/parse_processed_file.ipynb`.
- **GSE277896 N2A**: md5 of the 12 files `RBM15_OE_KD_rar11_N2A/output/{FLAG,RBM15,siNT,siRBM15}_{1,2,3}.gtf` equal the
  deposited-file checksums recorded in `for_tao/processed_files_checksum.txt`. The pipeline lines in the `.log`
  files confirm skewer parameters `-z -r 0.2 -d 0.2 -q 13 -l 20` (Methods "circRNA sequencing analysis").
- **Sample identity (total RNA-seq)**: nf-core sample names (`HEK_RBM15_1`, ...) agree with the FASTQ names in
  `GEO/RBM15_KD_OE_total_RNAseq/raw` (`HEK_RBM15_1_rz_S16`, ...); read counts in the Trim Galore reports equal FASTQ read counts
  (HEK_RBM15_1 60,566,461; HEK_siRBM15_2 37,385,993).
- Extended Data Figs. 4 and 5: the code reproduces the analysis described by the main-text call-outs, but the figure
  images could not be compared; these are labelled probable.
- Extended Data Fig. 6e (confirmed): `metagene.ipynb` writes `{RBP}_{IP}_subtract_normalized_4panel.svg`. The published
  panel is `RBM15_IP1` and `SRSF1_IP1` (IP minus input, ENCODE K562): region counts (634 / 760 / 760 / 631 circRNA,
  893 skipped exons), y-axis ranges (0.004 and 0.005) and curve shapes match. IP2 differs (RBM15 axis to 0.007; SRSF1
  upstream-exon tail higher). Panel titles and the "rmats" to "SE" legend were relabelled after export.

### Tools and versions (from outputs)

- nf-core/rnaseq 3.13.2 (execution report), Trim Galore 0.6.7 / cutadapt 3.4, STAR 2.7.9a (`Log.out`), Salmon 1.10.1
  (`meta_info.json`), GRCh38 no-alt analysis set, GENCODE v40.
- DESeq2 1.38.3, tximport 1.26.1, R 4.2.3 (`sessionInfo()` in the notebook).
- rMATS 4.3.0: version taken from the module name in `run_*.sh`; the rMATS outputs record no version.
- N2A circRNA-seq: skewer 0.2.2, HISAT2 2.2.1 and samtools 1.18 (BAM `@PG`), BWA 0.7.17 (log), CIRI2, CIRIquant via
  `circstamp/a7c4316`.
- Metagene / guide design: Python 3 with pybedtools, pyBigWig, pysam, pyfaidx, Biopython (environment not recorded).

## Co-author analyses (not included)

Symlinks to the co-authors' code are in git-ignored folders `tao_yu/` and `hsuan-lin_her/` (present only in the
author's working copy).

| Analysis | Co-author | Code |
| --- | --- | --- |
| circRNA-seq of 13 RBP OE/KD (differential expression, Fig. 4a, Supplementary Table 3, GSE277896 `*.gtf.tsv`) | H.-L. Her | `hsuan-lin_her/circSTAMP_pipe/SnakePreprocess.smk`, `SnakeRunCIRI.smk`, `notebook/5_ciriquant_tether.ipynb`, `notebook/6_CIRIde_tether.ipynb`, `notebook/0_organize_file-iter3-tethering-screen-candidates.ipynb` |
| RBM15 positively / negatively regulated circRNA lists (755 / 5) | H.-L. Her | `hsuan-lin_her/circSTAMP_pipe/notebook/6_CIRIde_tether.ipynb`, `notebook/6_circde_RBM15.ipynb` |
| Metadensity of RBM15 eCLIP (ENCODE HepG2) at BSJs, Fig. 7a (n = 614 / 4 genes matches this notebook's output) | H.-L. Her | `hsuan-lin_her/circSTAMP_pipe/notebook/9_circle_metadensity-HepG2.ipynb` (also `9_circle_metadensity-HepG2_KDonly.ipynb`) |
| RBM15 eCLIP intersection with circRNAs (odds ratios, Fisher test; Extended Data Fig. 7b, likely) | H.-L. Her / T. Yu | `hsuan-lin_her/circSTAMP_pipe/notebook/6_circde_RBM15-eCLIP.ipynb`, `notebook/7_RBM15_intersect_w_eclip_flanking_intron.ipynb`, `tao_yu/RBM15analysis/intersect_eCLIP/tethering_screen_candidates_intersect_w_eCLIP_RBM15.ipynb` |
| Conservation (MCS) of RBM15 regulated circRNAs, Fig. 7c | T. Yu | `tao_yu/RBM15analysis/tethering_consistent/MCS analysis.ipynb`, `combine_excel.ipynb` |
| RBM15 AP-MS scatter (RNase +/-), Fig. 6a | T. Yu (MaxQuant / R analysis: Jovanovic lab, not found) | `tao_yu/RBM15analysis/RBM15_AP_MS/RBM15_AP_MS_noR_over_R_scatterplot.ipynb` |
| LARP4B eCLIP t-SNE with ENCODE RBPs, Extended Data Fig. 3c | T. Yu | `tao_yu/LARP4B_eCLIP/tSNE.ipynb` |
| LARP4B eCLIP (Skipper, Fig. 3f,g, Extended Data Fig. 3b) and LARP4B RIP-circRNA-seq (Extended Data Fig. 3g-i) | K. L. Rothamel (Skipper run), T. Yu (CIRI) | Not found |
| Ribosome profiling and matched RNA-seq, GSE314431 | O. Mizrahi, T. Yu | Not found |
| Drosophila nito RNAi / GOF circRNA analysis (CIRIquant, Fig. 7g,h, Extended Data Fig. 8e-h) | T. Yu | `tao_yu/CIRI/fly_RBM15/.ipynb_checkpoints/analyze_DEC_nito-checkpoint.ipynb` (checkpoint copy only) |
| Luciferase screen statistics and GO analysis (Fig. 1f, Extended Data Fig. 1j,k) | Not stated | Not found |

## Notes

- **Unpublished samples.** The nf-core run (01) included 40 libraries (13 RBPs OE/KD); only the RBM15 / FLAG / siNT samples were
  used by the kept code (02, 03, 04). The parameter file lists no sample names. The merged Salmon matrix deposited
  as GSE314433 contains 14 sample columns, including `HEK_siNT_4` and `HEK_siRBM15_4`, although GEO lists 12 samples and
  the DESeq2 and rMATS code uses replicates 1-3 only (see gaps).
- **Not kept (no published result traced to them):** `RBM15_OE_KD_rar11_HEK` (HEK293T RBM15 OE/KD circRNA-seq replicates, not in GEO),
  the first N2A attempt (`RBM15_OE_KD_rar11_N2A-0`, library type 2), the fly nf-core run (`dm6_rnaseq`) and its expression plot,
  the fly circRNA motif / k-mer / HOMER analyses, STAR QC table, `07_rmats_gencode35` (never run), N2A featureCounts, scratch notebooks.
  B. Yee's adaptation of the metadensity notebook (`9_circle_metadensity-HepG2_KDonly.ipynb`) was left out: its last saved
  state is SRSF1 K562, with bins by DE score (KD 1632 / 22, OV 664 / 359; up to 2000 sampled per bin) that do not match the
  paper's description for Fig. 7a. The Methods numbers (614, 4) come from H.-L. Her's notebook (see co-author table).
  That notebook (saved 2025-12-05, SRSF1 K562, rMATS skipped-exon metagene code) is an earlier version of the Extended Data Fig. 6e
  analysis, superseded by `04_eclip_metagene/metagene.ipynb` and `plot_metagene.ipynb` (IP minus input); the ED6e link stays probable.
- **RBM15 circRNA list.** `RBM15_pos_regulated_circRNAs.bed` and the metagene inputs hold 755 positive and 5 negative circRNAs
  (755 + 5 = 760 in `metagene.ipynb`); Results states "730 of 756 circRNAs" (Results, "RBM15 is a conserved circRNA regulator").
- **Methods wording.** The Methods ("rRNA-depleted total RNA-seq and analysis") say reads "were trimmed using trimmomatic (cutadapt
  v3.4)"; the run parameters show `trimmer = trimgalore` (Trim Galore 0.6.7 with cutadapt 3.4). The Methods ("Metadensity plot") describe
  n = 614 as "upregulated upon knockdown" and n = 4 as "downregulated upon knockdown"; the notebook behind these numbers builds them
  from the positively (RBM15_pos) and negatively (RBM15_neg) regulated lists, i.e. positive = up on overexpression, down on knockdown.
- **BAMs.** The STAR/Salmon BAMs named in the rMATS `*.txt` lists are no longer on disk; rMATS outputs are.
  The nf-core samplesheet (`samplesheet_20250411.csv`) was not saved.
- **N2A yaml.** Three co-author paths (annotation copies and a circRIP path) were replaced by placeholders.
- `02_deseq2/deseq2.ipynb` has the `si_vs_NT_inputs` and `OE_vs_FLAG_inputs` lines as alternatives (one commented out); as saved it is set to OE vs FLAG.
  The `inputs/` directories of symlinks to the nf-core `quant.sf` folders are not included.
- Kernels: R (`ir`) for `deseq2.ipynb`; Python 3 for the others.

License: see `LICENSE`.
