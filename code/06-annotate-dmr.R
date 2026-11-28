#!/usr/bin/env Rscript
# Annotate DMRs and DMLs from code/05-dmr.R with Ssal_v3.1 genes.
#
# Usage:
#   Rscript code/06-annotate-dmr.R
#
# Input:
#   output/05-dmr/dmr.tsv, dml.tsv, dmltest.tsv.gz (all tested CpGs)
#   data/genome/GCF_905237065.1_Ssal_v3.1_genomic.gtf.gz (NCBI RefSeq
#     annotation release for Ssal_v3.1; checksum in data/genome/md5checksums.txt)
#
# Each DMR/DML gets:
#   - a feature class, by priority: promoter (TSS -2,000 to +500 bp of any
#     transcript) > exon > intron > intergenic;
#   - the genes it overlaps (gene body or promoter), with NCBI description
#     and biotype;
#   - the nearest gene TSS on either strand and the signed distance to it
#     (negative = upstream of the gene);
#   - a confidence tier from the label-swap check (output/05-dmr-null):
#     DMRs with |difference| >= 0.4 had an estimated FDR of about 0.15,
#     >= 0.3 about 0.26, and all DMRs about 0.35.
# The feature mix of DMRs and DMLs is compared with that of all tested CpGs.
#
# Output: output/06-annotation/
#   dmr-annotated.tsv, dml-annotated.tsv   one row per DMR/DML
#   feature-enrichment.tsv                 feature mix vs tested CpGs
#   dmr-genes.tsv                          one row per gene with a DMR

suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
  library(data.table)
})
invisible(tools::psnice(value = 19))  # raven is a shared machine

REPO    <- Sys.getenv("REPO", "/home/shared/8TB_HDD_03/sr320/github/project-salmon-vaccine-wgbs")
DMR_DIR <- Sys.getenv("DMR_DIR", file.path(REPO, "output/05-dmr"))
OUT_DIR <- Sys.getenv("OUT_DIR", file.path(REPO, "output/06-annotation"))
GTF     <- file.path(REPO, "data/genome/GCF_905237065.1_Ssal_v3.1_genomic.gtf.gz")
PROM_UP   <- 2000
PROM_DOWN <- 500
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
log_msg <- function(...) cat(format(Sys.time(), "%F %T"), "|", ..., "\n")

# ---- Gene models -----------------------------------------------------------
log_msg("reading", basename(GTF))
gtf <- import(GTF)
genes <- gtf[gtf$type == "gene"]
genes <- genes[, c("gene_id", "description", "gene_biotype")]
tx    <- gtf[gtf$type == "transcript"]
exons <- reduce(gtf[gtf$type == "exon"], ignore.strand = TRUE)
prom  <- reduce(promoters(tx, upstream = PROM_UP, downstream = PROM_DOWN),
                ignore.strand = TRUE)
tss   <- resize(tx, 1, fix = "start")
log_msg(length(genes), "genes,", length(tx), "transcripts")

classify <- function(gr) {
  cls <- rep("intergenic", length(gr))
  cls[overlapsAny(gr, genes, ignore.strand = TRUE)] <- "intron"
  cls[overlapsAny(gr, exons)] <- "exon"
  cls[overlapsAny(gr, prom)]  <- "promoter"
  factor(cls, levels = c("promoter", "exon", "intron", "intergenic"))
}

# Genes whose body or promoter overlaps each region.
overlap_genes <- function(gr) {
  gene_ext <- promoters(genes, upstream = PROM_UP, downstream = 0)
  gene_ext <- suppressWarnings(punion(gene_ext, genes, fill.gap = TRUE, ignore.strand = TRUE))
  mcols(gene_ext) <- mcols(genes)
  h <- findOverlaps(gr, gene_ext, ignore.strand = TRUE)
  d <- data.table(i = queryHits(h), gene = gene_ext$gene_id[subjectHits(h)],
                  desc = gene_ext$description[subjectHits(h)],
                  biotype = gene_ext$gene_biotype[subjectHits(h)])
  d[, .(genes = paste(gene, collapse = ";"),
        gene_descriptions = paste(desc, collapse = "; "),
        gene_biotypes = paste(biotype, collapse = ";")), by = i]
}

nearest_tss <- function(gr) {
  mid <- resize(gr, 1, fix = "center")
  n <- distanceToNearest(mid, tss, ignore.strand = TRUE)
  t <- tss[subjectHits(n)]
  # signed: negative when the region lies upstream of the TSS
  d <- start(mid)[queryHits(n)] - start(t)
  d <- ifelse(as.character(strand(t)) == "-", -d, d)
  g <- genes[match(t$gene_id, genes$gene_id)]
  data.table(i = queryHits(n), nearest_gene = t$gene_id,
             nearest_description = g$description,
             nearest_biotype = g$gene_biotype, dist_to_tss = d)
}

annotate <- function(d, gr) {
  d <- copy(d)
  d[, feature := classify(gr)]
  d[, i := .I]
  d <- merge(d, overlap_genes(gr), by = "i", all.x = TRUE)
  d <- merge(d, nearest_tss(gr), by = "i", all.x = TRUE)
  d[, i := NULL][]
}

tier <- function(x) fcase(abs(x) >= 0.4, "A (|diff| >= 0.4, FDR ~0.15)",
                          abs(x) >= 0.3, "B (|diff| >= 0.3, FDR ~0.26)",
                          default = "C (all, FDR ~0.35)")

# ---- DMRs and DMLs ---------------------------------------------------------
dmr <- fread(file.path(DMR_DIR, "dmr.tsv"))
dmr_gr <- GRanges(dmr$chr, IRanges(dmr$start, dmr$end))
dmr <- annotate(dmr, dmr_gr)
dmr[, direction := fifelse(diff_Vac_minus_T0 > 0, "hyper_in_Vac", "hypo_in_Vac")]
dmr[, tier := tier(diff_Vac_minus_T0)]
dmr[, abs_area := abs(areaStat)]
setorder(dmr, tier, -abs_area)
dmr[, abs_area := NULL]
fwrite(dmr, file.path(OUT_DIR, "dmr-annotated.tsv"), sep = "\t")

dml <- fread(file.path(DMR_DIR, "dml.tsv"))
dml_gr <- GRanges(dml$chr, IRanges(dml$pos, dml$pos))
dml <- annotate(dml, dml_gr)
dml[, direction := fifelse(diff_Vac_minus_T0 > 0, "hyper_in_Vac", "hypo_in_Vac")]
setorder(dml, pval)
fwrite(dml, file.path(OUT_DIR, "dml-annotated.tsv"), sep = "\t")
log_msg("annotated", nrow(dmr), "DMRs and", nrow(dml), "DMLs")

# ---- Feature mix vs all tested CpGs ----------------------------------------
bg <- fread(cmd = paste("zcat", shQuote(file.path(DMR_DIR, "dmltest.tsv.gz"))),
            select = c("chr", "pos"))
bg_cls <- classify(GRanges(bg$chr, IRanges(bg$pos, bg$pos)))
# For DMRs, classify each CpG inside them so the unit matches the background.
in_dmr <- overlapsAny(GRanges(bg$chr, IRanges(bg$pos, bg$pos)), dmr_gr)
mix <- function(cls, set) {
  t <- table(cls)
  data.table(set = set, feature = names(t), n = as.integer(t),
             pct = round(100 * as.numeric(t) / sum(t), 1))
}
enr <- rbind(mix(bg_cls, "tested_CpGs"),
             mix(bg_cls[in_dmr], "CpGs_in_DMRs"),
             mix(dml$feature, "DMLs"))
enr <- merge(enr, enr[set == "tested_CpGs", .(feature, bg_pct = pct)], by = "feature")
enr[, fold_vs_tested := round(pct / bg_pct, 2)]
enr[, bg_pct := NULL]
setorder(enr, set, feature)
fwrite(enr, file.path(OUT_DIR, "feature-enrichment.tsv"), sep = "\t")
print(enr)

# ---- One row per gene with a DMR -------------------------------------------
g <- dmr[!is.na(genes), .(gene = unlist(strsplit(genes, ";"))),
         by = .(chr, start, end, diff_Vac_minus_T0, feature, tier)]
g <- merge(g, data.table(gene = genes$gene_id, description = genes$description,
                         biotype = genes$gene_biotype), by = "gene")
genes_out <- g[, .(n_dmr = .N,
                   best_tier = min(tier),
                   max_abs_diff = round(max(abs(diff_Vac_minus_T0)), 3),
                   directions = paste(sort(unique(fifelse(diff_Vac_minus_T0 > 0, "hyper", "hypo"))), collapse = "/"),
                   features = paste(sort(unique(as.character(feature))), collapse = "/")),
               by = .(gene, description, biotype)]
setorder(genes_out, best_tier, -max_abs_diff)
fwrite(genes_out, file.path(OUT_DIR, "dmr-genes.tsv"), sep = "\t")

log_msg("DMR features:", paste(names(table(dmr$feature)), table(dmr$feature), collapse = ", "))
log_msg("genes with a DMR:", nrow(genes_out),
        "(protein-coding:", sum(genes_out$biotype == "protein_coding"), ")")
log_msg("finished")
