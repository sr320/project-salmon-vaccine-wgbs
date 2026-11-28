#!/usr/bin/env Rscript
# GO enrichment of genes with a DMR, run on the real Vac vs T0 calls and on
# the two label-swapped (null) runs from code/05-dmr.R, so that terms that
# appear by chance with this design can be recognised.
#
# Usage:
#   Rscript code/07-go-enrichment.R
#
# Input:
#   output/05-dmr/{dmr.tsv,dmltest.tsv.gz}               real calls, tested CpGs
#   output/05-dmr-null/swap{1,2}/dmr.tsv                 label-swap calls
#   data/genome/GCF_905237065.1_Ssal_v3.1_genomic.gtf.gz  gene models
#   data/genome/gene2go_8030.tsv.gz   NCBI gene2go rows for Salmo salar
#     (taxid 8030), from https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
#
# Method:
#   - Gene region = gene body plus 2,000 bp upstream (as in 06-annotate-dmr.R).
#   - Universe = genes with >= 1 tested CpG in that region.
#   - A gene is "hit" when a DMR overlaps its region. Two DMR sets: all DMRs,
#     and |difference| >= 0.3 (estimated FDR about 0.26 vs 0.35).
#   - GO annotations are propagated to all ancestor terms (GO.db).
#   - goseq (Wallenius) corrects for genes with more tested CpGs being more
#     likely to carry a DMR. Terms with 10-500 universe genes are tested and
#     BH-adjusted within each ontology.
#
# Output: output/07-go/
#   go-<set>.tsv          all tested terms for each run and DMR set
#   go-summary.tsv        terms at FDR < 0.05 per run and set
#   go-top-real.tsv       real-run terms at FDR < 0.05, flagged if also
#                         nominally significant (p < 0.01) in either swap

suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
  library(data.table)
  library(goseq)
  library(GO.db)
})
invisible(tools::psnice(value = 19))  # raven is a shared machine

REPO    <- Sys.getenv("REPO", "/home/shared/8TB_HDD_03/sr320/github/project-salmon-vaccine-wgbs")
OUT_DIR <- Sys.getenv("OUT_DIR", file.path(REPO, "output/07-go"))
GTF     <- file.path(REPO, "data/genome/GCF_905237065.1_Ssal_v3.1_genomic.gtf.gz")
G2GO    <- file.path(REPO, "data/genome/gene2go_8030.tsv.gz")
RUNS <- c(real  = file.path(REPO, "output/05-dmr"),
          swap1 = file.path(REPO, "output/05-dmr-null/swap1"),
          swap2 = file.path(REPO, "output/05-dmr-null/swap2"))
PROM_UP <- 2000
MIN_SIZE <- 10
MAX_SIZE <- 500
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
log_msg <- function(...) cat(format(Sys.time(), "%F %T"), "|", ..., "\n")

# ---- Gene regions and universe ---------------------------------------------
log_msg("reading gene models")
gtf <- import(GTF)
genes <- gtf[gtf$type == "gene"]
genes$entrez <- sub("GeneID:", "", genes$db_xref)
region <- suppressWarnings(punion(promoters(genes, upstream = PROM_UP, downstream = 0),
                                  genes, fill.gap = TRUE, ignore.strand = TRUE))
names(region) <- genes$entrez

log_msg("counting tested CpGs per gene")
bg <- fread(cmd = paste("zcat", shQuote(file.path(RUNS[["real"]], "dmltest.tsv.gz"))),
            select = c("chr", "pos"))
n_cpg <- suppressWarnings(countOverlaps(region, GRanges(bg$chr, IRanges(bg$pos, bg$pos))))
# A few GeneIDs are annotated at more than one locus; sum their CpGs.
n_cpg <- tapply(n_cpg, names(region), sum)
bias <- n_cpg[n_cpg > 0]
universe <- names(bias)
rm(bg); invisible(gc())
log_msg(length(universe), "genes with >= 1 tested CpG")

# ---- GO annotations, propagated to ancestors -------------------------------
log_msg("reading GO annotations")
g2go <- fread(G2GO, select = c("GeneID", "GO_ID", "Qualifier", "Category"))
g2go <- g2go[!grepl("^NOT", Qualifier) & GeneID %in% as.integer(universe)]
anc <- list(Process   = as.list(GOBPANCESTOR),
            Function  = as.list(GOMFANCESTOR),
            Component = as.list(GOCCANCESTOR))
prop <- g2go[, .(GO = unique(c(GO_ID, unlist(anc[[Category[1]]][GO_ID])))),
             by = .(GeneID, Category)]
prop <- prop[GO != "all" & !is.na(GO)]
ont <- c(Process = "BP", Function = "MF", Component = "CC")
prop[, ontology := ont[Category]]
gene2cat <- split(prop$GO, as.character(prop$GeneID))
log_msg(length(gene2cat), "universe genes with GO terms;",
        uniqueN(prop$GO), "terms after propagation")

term_size <- prop[, .(size = uniqueN(GeneID)), by = .(GO, ontology)]
keep_terms <- term_size[size >= MIN_SIZE & size <= MAX_SIZE]
term_name <- suppressMessages(AnnotationDbi::select(GO.db, keep_terms$GO, "TERM", "GOID"))
keep_terms[, term := term_name$TERM[match(GO, term_name$GOID)]]

# ---- Enrichment ------------------------------------------------------------
hit_genes <- function(dir, min_diff) {
  d <- fread(file.path(dir, "dmr.tsv"))
  d <- d[abs(diff_Vac_minus_T0) >= min_diff]
  h <- suppressWarnings(findOverlaps(GRanges(d$chr, IRanges(d$start, d$end)),
                                     region, ignore.strand = TRUE))
  unique(names(region)[subjectHits(h)])
}

run_go <- function(hits) {
  de <- setNames(as.integer(universe %in% hits), universe)
  pwf <- suppressMessages(nullp(de, bias.data = bias, plot.fit = FALSE))
  res <- suppressMessages(goseq(pwf, gene2cat = gene2cat, method = "Wallenius",
                                use_genes_without_cat = TRUE))
  res <- as.data.table(res)[category %in% keep_terms$GO]
  # goseq adds its own term/ontology columns for GO IDs; use ours.
  res[, intersect(c("term", "ontology"), names(res)) := NULL]
  res <- merge(res, keep_terms, by.x = "category", by.y = "GO")
  res[, fdr := p.adjust(over_represented_pvalue, "BH"), by = ontology]
  setnames(res, c("category", "over_represented_pvalue", "numDEInCat", "numInCat"),
           c("GO", "p", "n_hit", "n_universe"))
  res <- res[, .(GO, ontology, term, n_hit, n_universe, p, fdr)]
  setorder(res, p)
  res
}

SETS <- c(all = 0, diff30 = 0.3)
results <- list()
for (r in names(RUNS)) for (s in names(SETS)) {
  hits <- hit_genes(RUNS[[r]], SETS[[s]])
  log_msg(r, s, ":", sum(universe %in% hits), "hit genes")
  res <- run_go(hits)
  res[, `:=`(run = r, set = s)]
  fwrite(res, file.path(OUT_DIR, sprintf("go-%s-%s.tsv", r, s)), sep = "\t")
  results[[paste(r, s)]] <- res
}
all_res <- rbindlist(results)

summ <- all_res[, .(terms_tested = .N, fdr_lt_0.05 = sum(fdr < 0.05),
                    fdr_lt_0.10 = sum(fdr < 0.10), p_lt_0.001 = sum(p < 0.001)),
                by = .(run, set)]
fwrite(summ, file.path(OUT_DIR, "go-summary.tsv"), sep = "\t")
print(summ)

null_p <- all_res[run != "real", .(min_null_p = min(p)), by = .(GO, set)]
top <- merge(all_res[run == "real" & fdr < 0.05], null_p, by = c("GO", "set"), all.x = TRUE)
top[, also_in_swap := !is.na(min_null_p) & min_null_p < 0.01]
setorder(top, set, p)
fwrite(top, file.path(OUT_DIR, "go-top-real.tsv"), sep = "\t")
print(top[, .(set, ontology, term, n_hit, n_universe, p = signif(p, 2),
              fdr = signif(fdr, 2), also_in_swap)])
log_msg("finished")
