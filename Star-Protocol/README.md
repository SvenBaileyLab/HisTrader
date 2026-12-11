# HisTrader protocol: nucleosome-free regions from histone ChIP-seq

Scripts for the STAR Protocols paper *Protocol for mapping nucleosome-free
regions in histone modification ChIP-seq profiles with HisTrader to identify
enriched transcription factor motifs and prioritize noncoding variants*
(Esfehani, Kirbizakis, White, and Bailey; in preparation). The workflow aligns
histone-mark ChIP-seq reads, calls broad peaks, identifies nucleosome-free
regions (NFRs) inside them with [HisTrader](https://github.com/SvenBaileyLab/HisTrader)
1.1.0, compares two conditions, validates the NFRs with ATAC-seq, and tests
condition-specific NFRs for transcription factor motifs.

The example uses H3K27ac ChIP-seq and ATAC-seq of LNCaP cells treated with DHT
or vehicle (GEO: [GSE205885](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205885)),
aligned to hg38. Every organism-, assembly-, mark-, and condition-specific
value is set in one file, `resources/project.cfg`, so the same scripts run on
other data.

The protocol paper gives every command, explains each option, and lists the
expected outcomes and troubleshooting. This README is a short guide to running
the scripts.

## Requirements

- Linux or macOS with bash
- [Miniforge](https://github.com/conda-forge/miniforge) (conda with mamba)
- Internet access for nf-core pipelines, reference files, and SRA downloads
- Paired-end FASTQ files; ChIP-seq without an input or IgG control is supported

CPU and memory limits for the nf-core pipelines are set in
`resources/nextflow.config` and `THREADS` in `resources/project.cfg`. The
example values (24 CPUs, 700 GB maximum memory) are those of the example run;
set them to the resources of your computer.

## Quick start (example data)

Run every command from the project folder, with the `Histrader` environment
active.

### 1. Clone and install

```bash
git clone https://github.com/<owner>/<repository>.git Histrader_TestRun
cd Histrader_TestRun
mkdir -p fastq results logs paper_figures

mamba env create --file scripts/00_setup/environment.yml
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate Histrader
python -m histrader --help
```

### 2. Download the reference files

```bash
cd resources
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/hg38.analysisSet.fa.gz
gunzip -c hg38.analysisSet.fa.gz > hg38.fa
samtools faidx hg38.fa
cut -f1,2 hg38.fa.fai > hg38.chrom.sizes
cd ..

wget -O - https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
  | gunzip -c > resources/gencode.v44.annotation.gtf
wget -O - https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz \
  | gunzip -c > resources/hg38-blacklist.v2.bed
wget -P resources https://jaspar.elixir.no/download/data/2022/CORE/JASPAR2022_CORE_vertebrates_non-redundant_pfms_meme.txt
```

### 3. Download the sequencing data

`resources/sra_runs.tsv` pairs each SRA run with its sample name. The H3K27ac
libraries labeled R2 and R3 in GEO are renamed REP1 and REP2;
`resources/samples.tsv` lists the GEO metadata of every library.

```bash
mamba create -y -n sra -c conda-forge -c bioconda sra-tools pigz
conda activate sra
mkdir -p fastq sra_cache
while read -r SRR NAME; do
  prefetch --max-size 100G --output-directory sra_cache "${SRR}"
  fasterq-dump --split-files --threads 8 --outdir fastq "sra_cache/${SRR}"
  pigz -p 8 "fastq/${SRR}_1.fastq" "fastq/${SRR}_2.fastq"
  mv "fastq/${SRR}_1.fastq.gz" "fastq/${NAME}_R1.fastq.gz"
  mv "fastq/${SRR}_2.fastq.gz" "fastq/${NAME}_R2.fastq.gz"
done < resources/sra_runs.tsv
conda activate Histrader
ls fastq/*.fastq.gz | wc -l    # 16 files
rm -rf sra_cache
```

### 4. Run the workflow

The script numbers follow the order of the major steps; the protocol step
numbers are given in each script header.

| Major step | Protocol steps | Command | Output (`results/`) |
|---|---|---|---|
| Align H3K27ac ChIP-seq | 1-4 | `bash scripts/02_run_chipseq.sh` | `01_nfcore_chipseq/` |
| Align ATAC-seq | 5-8 | `bash scripts/03_run_atacseq.sh` | `01b_nfcore_atacseq/` |
| Replicate agreement | 9-12 | `bash scripts/03b_assess_chipseq_replicates.sh` | `01b_replicate_correlation/` |
| Broad peaks and SPMR signal | 13-18 | `bash scripts/04_call_h3k27ac_peaks.sh` | `02_macs2/` |
| HisTrader NFRs | 19-22 | `bash scripts/05_run_histrader.sh` | `03_histrader/` |
| NFR placement heatmaps (Figure 1) | 23-25 | `bash scripts/05b_plot_peak_vs_nfr.sh` | `03b_peak_vs_nfr_heatmaps/` |
| Gained, lost, and shared regions | 26-30 | `bash scripts/06_compare_h3k27ac.sh` | `04_simple_h3k27ac_change/` |
| NFR sets and profiles (Figure 2) | 31-38 | `bash scripts/07_build_nfr_sets.sh` | `05_nfr_sets/` |
| ATAC-seq validation (Figure 3) | 39-45 | `bash scripts/08_validate_with_atac.sh` | `06b_atac_validation/` |
| Motif enrichment | 46-52 | `bash scripts/09_run_motif_enrichment.sh` | `05b_dht_specific_shared_maxvalley/` |
| Motif plots (Figure 4) | 53-54 | `python scripts/10b_plot_ratio_motifs_with_logos.py` | `05b_dht_specific_shared_maxvalley/plots/` |

Two decisions are made along the way, in `resources/project.cfg`:

- **`REPLICATE_MODE`** (after the replicate-agreement step).
  `merge` pools the replicate BAM files of each condition before peak calling;
  `keep` calls peaks in every replicate and combines them into union peaks and
  a mean SPMR signal (`scripts/04b_make_union_peaks.sh`, run automatically).
  The example replicates correlated highly and were merged.
- **`PEAK_COMPARISON_METHOD`** (before the gained/lost step).
  `intersect` classifies regions by genomic overlap and works with any number
  of replicates; `diffbind` runs DiffBind with DESeq2
  (`scripts/06_diffbind.R`) and needs at least three replicates per condition
  and `REPLICATE_MODE=keep`. The example used `intersect`.

After alignment, the nf-core work folders can be deleted to free disk space
(`rm -rf work_chip work_atac`); `-resume` no longer works after this.

## Adapting the workflow to other data

Edit `resources/project.cfg` (Table 1 of the protocol) and the two sample
sheets.

- **Organism or assembly:** download its FASTA, GTF, blacklist (if one exists),
  and a JASPAR collection of the matching taxonomic group, and set
  `GENOME_FA`, `CHROM_SIZES`, `GTF`, `BLACKLIST`, `MITO_NAME` (`chrM` in UCSC,
  `MT` in Ensembl assemblies), `JASPAR_MEME`, and `MACS_GSIZE` (effective
  genome size for your read length). Chromosome names must match across all
  files.
- **Histone mark and conditions:** set `ANTIBODY`, `TREAT_LABEL`,
  `CTRL_LABEL`, `NREP`, and `NREP_ATAC`. Sample names must follow
  `<ANTIBODY>_<condition>_REP<n>` (ChIP-seq) and `ATAC_<condition>_REP<n>`
  (ATAC-seq). The figures use the labels from `project.cfg`; optional
  `TREAT_NAME` and `CTRL_NAME` entries set the names shown in the figures.
- **Noncoding variants (optional, protocol steps 55-57):** intersect a BED
  file of variants with the NFR sets in `results/05_nfr_sets/` (for example
  with `bedtools intersect`); the protocol describes this step without a
  script.
- **Motif highlighting:** `AR_FAMILY` and the count thresholds at the top of
  `scripts/10b_plot_ratio_motifs_with_logos.py` highlight the steroid-receptor
  motifs expected after androgen treatment; replace them with the motifs
  relevant to your experiment.

Output files of the motif step keep the example's names
(`DHT_specific.*`, `DHT_vehicle_shared.*`) whatever the labels; they hold the
treated-specific and shared max-valley NFRs.

## Expected results for the example

| Result | DHT | Vehicle |
|---|---|---|
| Broad H3K27ac peaks | 83,077 | 80,573 |
| All-valley NFRs | 148,732 | 145,777 |
| Max-valley NFRs (one per peak) | 66,103 | 64,828 |
| ATAC peaks in H3K27ac peaks recovered by an NFR | 85.0% (56,069 of 65,943) | 84.6% (56,662 of 67,011) |
| NFRs with an ATAC summit within 150 bp | 43.5% | 45.0% |

Comparing DHT with vehicle gave 12,169 gained, 9,886 lost, and 70,498 shared
H3K27ac regions. SEA compared 25,199 DHT-specific with 40,904 shared
max-valley NFRs; NR3C1, NR3C2, and AR had the highest enrichment ratios among
motifs present in at least 500 sequences of each set.

## Repository layout

```
scripts/
  00_setup/          environment.yml (all software, HisTrader 1.1.0) and an install helper
  02_ ... 10b_       one script per major step (see the table above)
  project_config.py  reads resources/project.cfg for the Python plotting scripts
  optional/          04_peak_qc.py (peak count, width, FRiP) and
                     downsample_nfr_recovery.sh (depth sensitivity of NFR calls)
resources/
  project.cfg        all parameters (Table 1 of the protocol)
  nextflow.config    CPU and memory limits for nf-core
  samplesheet_chipseq.csv, samplesheet_atac.csv   nf-core sample sheets
  sra_runs.tsv, samples.tsv                       example-data accessions and metadata
```

Reference files, FASTQ files, and results are not tracked (`.gitignore`).

## Software

All software is installed from `scripts/00_setup/environment.yml`: HisTrader
1.1.0 (PyPI), nf-core/chipseq 2.1.0 and nf-core/atacseq 2.1.2 (run through
Nextflow), MACS2 2.2.9.1, BEDTools 2.31.1, SAMtools, deepTools, MEME Suite
5.5.8 (SEA), UCSC bedClip and bedGraphToBigWig, Python 3.11 with NumPy,
pandas, SciPy, matplotlib, seaborn, pyBigWig, and PyRanges, and R 4.4 with
DiffBind and DESeq2 (optional).

## Citation

If you use these scripts, please cite the protocol (reference to be added on
publication) and HisTrader:

Kirbizakis, E., Yan, Y., Gnanapragasam, A., Cavalcante de Moura, J., Zhang, X.,
and Bailey, S.D. (2026). Cell Rep. Methods, 101607.
https://doi.org/10.1016/j.crmeth.2026.101607

The example data are from GEO GSE205885.

## License

GNU General Public License v3.0, the same license as HisTrader (see `LICENSE`).
