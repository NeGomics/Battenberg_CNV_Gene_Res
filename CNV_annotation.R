# ================================
# Battenberg segment → gene mapper
# Requirements: data.table, GenomicRanges, rtracklayer (Bioconductor)
# ================================

# install needed packages if missing:
# install.packages("data.table")
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("GenomicRanges", "rtracklayer"))

library(data.table)
library(GenomicRanges)
library(rtracklayer)

# ---------- USER INPUTS ----------
battenberg_path <- "/Users/ngoel/Desktop/richard/Battenberg/myc-p53/txt_files/GHM_LX-MYC-p53KO3_copynumber.txt"              # your Battenberg segments (TSV with columns: chr, startpos, endpos, …)
gtf_path        <- "/Users/ngoel/Desktop/richard/Battenberg/Homo_sapiens.GRCh38.110.gtf"   # GTF/GFF3 with gene features (must match your genome build)
out_prefix      <- sub("\\.txt$|\\.tsv$", "", basename(battenberg_path))
keep_biotype    <- NULL                           # e.g. "protein_coding" or c("protein_coding","lncRNA"); set NULL to keep all
force_add_chr   <- FALSE                           # set to FALSE if your GTF uses "1" style instead of "chr1"
ignore_strand   <- TRUE                           # Battenberg is unstranded; TRUE is usually correct
# ---------------------------------

# ---- 1) Read Battenberg segments ----
seg <- fread(battenberg_path)
# Standardize column names
expected <- c("chr","startpos","endpos")
missing_cols <- setdiff(expected, names(seg))
if (length(missing_cols)) stop("Missing required columns: ", paste(missing_cols, collapse = ", "))

setnames(seg, c("chr","startpos","endpos"), c("chr","start","end"))
# Add a segment id
seg[, seg_id := .I]

# Normalize chromosome naming to 'chrN' if requested
add_chr <- function(x) {
  x <- as.character(x)
  ifelse(startsWith(x, "chr"), x, paste0("chr", x))
}
if (force_add_chr) seg[, chr := add_chr(chr)]

# Make GRanges for segments
gr_seg <- GRanges(seqnames = seg$chr,
                  ranges   = IRanges(start = seg$start, end = seg$end),
                  seg_id   = seg$seg_id)

# ---- 2) Load genes from GTF/GFF3 ----
# rtracklayer::import works for both GTF and GFF3
gtf <- import(gtf_path)

# Keep only "gene" features; some files use "gene" in the "type" or "feature" field
type_col <- if ("type" %in% colnames(mcols(gtf))) "type" else if ("feature" %in% colnames(mcols(gtf))) "feature" else NULL
if (is.null(type_col)) stop("Could not find 'type' or 'feature' column in GTF/GFF3 metadata.")
genes <- gtf[mcols(gtf)[[type_col]] == "gene"]

# Harmonize chromosome naming with segments if needed
if (force_add_chr) {
  seqlevelsStyle <- function(gr) { ifelse(startsWith(seqlevels(gr), "chr"), "ucsc", "ensembl") }
  if (!all(startsWith(seqlevels(genes), "chr"))) {
    # add 'chr' prefix to gene seqlevels
    new_seq <- ifelse(startsWith(seqlevels(genes), "chr"), seqlevels(genes), paste0("chr", seqlevels(genes)))
    seqlevels(genes) <- new_seq
  }
}

# Safely extract gene attributes (names differ across sources)
get_col <- function(x, nm) if (nm %in% colnames(mcols(x))) mcols(x)[[nm]] else NA_character_
mcols(genes)$gene_id   <- get_col(genes, "gene_id")
mcols(genes)$gene_name <- get_col(genes, "gene_name")
# Biotype key can be 'gene_type', 'gene_biotype', or 'biotype'
if ("gene_type" %in% colnames(mcols(genes))) {
  mcols(genes)$gene_biotype <- mcols(genes)$gene_type
} else if (!"gene_biotype" %in% colnames(mcols(genes))) {
  mcols(genes)$gene_biotype <- get_col(genes, "biotype")
}

# Optional: filter by gene biotype
if (!is.null(keep_biotype)) {
  genes <- genes[as.character(mcols(genes)$gene_biotype) %in% keep_biotype]
}

# ---- 3) Find overlaps (segment × gene) ----
hits <- findOverlaps(gr_seg, genes, ignore.strand = ignore_strand)

# Build long-form result
res <- data.table(
  seg_id     = mcols(gr_seg)$seg_id[queryHits(hits)],
  seg_chr    = as.character(seqnames(gr_seg))[queryHits(hits)],
  seg_start  = start(gr_seg)[queryHits(hits)],
  seg_end    = end(gr_seg)[queryHits(hits)],
  gene_chr   = as.character(seqnames(genes))[subjectHits(hits)],
  gene_start = start(genes)[subjectHits(hits)],
  gene_end   = end(genes)[subjectHits(hits)],
  strand     = as.character(strand(genes))[subjectHits(hits)],
  gene_id    = as.character(mcols(genes)$gene_id[subjectHits(hits)]),
  gene_name  = as.character(mcols(genes)$gene_name[subjectHits(hits)]),
  gene_type  = as.character(mcols(genes)$gene_biotype[subjectHits(hits)])
)

# Join back all original Battenberg columns (nMaj1_A, nMin1_A, frac*, etc.)
res <- merge(res, seg, by = "seg_id", all.x = TRUE)

# Order rows nicely
setorder(res, seg_id, gene_chr, gene_start, gene_end)

# ---- 4) Write long-form table ----
out_long <- paste0(out_prefix, ".genes_annotated.long.tsv")
fwrite(res, out_long, sep = "\t")
cat(sprintf("Wrote %s rows to %s\n", nrow(res), out_long))

# ---- 5) Optional: collapsed table (one row per segment with comma-separated genes) ----
collapse_fields <- function(x) paste(unique(na.omit(x)), collapse = ",")
collapsed <- res[, .(
  seg_chr   = data.table::first(seg_chr),
  seg_start = data.table::first(seg_start),
  seg_end   = data.table::first(seg_end),
  genes     = collapse_fields(gene_name),
  gene_ids  = collapse_fields(gene_id)
), by = .(seg_id)]

# bring back Battenberg numeric/categorical columns too
bb_cols <- setdiff(names(seg), c("chr","start","end"))
collapsed <- merge(collapsed, seg[, ..bb_cols], by = "seg_id", all.x = TRUE)
setorder(collapsed, seg_id)

out_collapsed <- paste0(out_prefix, ".genes_annotated.collapsed.tsv")
fwrite(collapsed, out_collapsed, sep = "\t")
cat(sprintf("Wrote %s rows to %s\n", nrow(collapsed), out_collapsed))

# ---- 6) Quick preview ----
print(head(res, 10))
print(head(collapsed, 10))
