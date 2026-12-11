#!/usr/bin/env Rscript
# DiffBind comparison for experiments with at least 3 replicates per condition.

suppressPackageStartupMessages(library(DiffBind))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 9) {
  stop(paste(
    "Usage: 06_diffbind.R BAM_DIR PEAK_DIR OUT_DIR ANTIBODY",
    "TREATMENT CONTROL CELL_LINE FDR LOG2FC"
  ))
}

bam_dir <- args[1]
peak_dir <- args[2]
out_dir <- args[3]
antibody <- args[4]
treatment <- args[5]
control <- args[6]
cell_line <- args[7]
fdr_cutoff <- as.numeric(args[8])
log2fc_cutoff <- as.numeric(args[9])

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

find_samples <- function(condition) {
  pattern <- paste0("^", antibody, "_", condition,
                    "_REP[0-9]+[.]peaks[.]merged[.]bed$")
  peaks <- sort(list.files(peak_dir, pattern = pattern, full.names = TRUE))

  if (length(peaks) < 3) {
    stop(condition, " has only ", length(peaks),
         " replicate peak files; DiffBind requires at least 3")
  }

  sample_id <- sub("[.]peaks[.]merged[.]bed$", "", basename(peaks))
  replicate <- as.integer(sub(".*_REP", "", sample_id))
  bams <- file.path(bam_dir, paste0(sample_id, ".mLb.clN.sorted.bam"))

  if (any(!file.exists(bams))) {
    stop("Missing replicate BAM files: ", paste(bams[!file.exists(bams)], collapse = ", "))
  }

  data.frame(
    SampleID = sample_id,
    Tissue = cell_line,
    Factor = antibody,
    Condition = condition,
    Replicate = replicate,
    bamReads = bams,
    Peaks = peaks,
    PeakCaller = "bed",
    stringsAsFactors = FALSE
  )
}

samples <- rbind(find_samples(treatment), find_samples(control))
write.csv(samples, file.path(out_dir, "diffbind_samplesheet.csv"), row.names = FALSE)

db <- dba(sampleSheet = samples)

# summits=FALSE preserves the complete broad H3K27ac peak intervals rather
# than resizing every region around a narrow peak summit.
db <- dba.count(db, summits = FALSE)
db <- dba.contrast(
  db,
  contrast = c("Condition", treatment, control),
  minMembers = 3
)
db <- dba.analyze(db, method = DBA_DESEQ2)
saveRDS(db, file.path(out_dir, "diffbind_analysis.rds"))

report_gr <- dba.report(
  db,
  contrast = 1,
  method = DBA_DESEQ2,
  th = 1
)
report <- as.data.frame(report_gr)
report$chrom <- as.character(report$seqnames)
report$bed_start <- pmax(0, report$start - 1)
report$bed_end <- report$end

is_gained <- report$FDR <= fdr_cutoff & report$Fold >= log2fc_cutoff
is_lost <- report$FDR <= fdr_cutoff & report$Fold <= -log2fc_cutoff
is_shared <- !(is_gained | is_lost)

report$class <- "shared"
report$class[is_gained] <- "gained"
report$class[is_lost] <- "lost"
write.table(
  report,
  file.path(out_dir, "diffbind_all_regions.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write_bed <- function(rows, filename) {
  bed <- rows[, c("chrom", "bed_start", "bed_end"), drop = FALSE]
  write.table(
    bed, file.path(out_dir, filename), sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

write_bed(report[is_gained, , drop = FALSE], "gained_peaks.bed")
write_bed(report[is_lost, , drop = FALSE], "lost_peaks.bed")
write_bed(report[is_shared, , drop = FALSE], "shared_regions.bed")
write_bed(report[is_shared, , drop = FALSE], "background_peaks.bed")

summary <- data.frame(
  category = c("gained", "lost", "shared"),
  n_regions = c(sum(is_gained), sum(is_lost), sum(is_shared))
)
write.table(
  summary, file.path(out_dir, "summary.tsv"), sep = "\t",
  quote = FALSE, row.names = FALSE
)

pdf(file.path(out_dir, "diffbind_PCA.pdf"), width = 7, height = 6)
dba.plotPCA(db, attributes = DBA_CONDITION, label = DBA_ID)
dev.off()

pdf(file.path(out_dir, "diffbind_sample_correlation.pdf"), width = 7, height = 7)
plot(db)
dev.off()

print(summary)
