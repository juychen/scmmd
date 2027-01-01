#!/usr/bin/env Rscript
# Combine region-level PEAK-matrix MAST results (3 regions), add BH/qvalue,
# annotate peaks with the gene annotation used for the DAR tables.
suppressPackageStartupMessages({
  library(data.table)
  library(qvalue)
})

DIR <- "/data2st1/junyi/output/atac1112/dar/region_peak_f01_20k"
PRE <- "region_peak_f01_20k"
REGIONS <- c("PFC", "AMY", "HIP")

files <- file.path(DIR, sprintf("tmp.degene.result.%s_%s.csv", PRE, REGIONS))
stopifnot(all(file.exists(files)))

d <- rbindlist(lapply(files, fread), fill = TRUE)
setnames(d, "primerid", "names", skip_absent = TRUE)
cat("rows:", nrow(d), " cols:", paste(colnames(d), collapse = ","), "\n")

# ---- BH + Storey qvalue per region --------------------------------------
d[, padjust_BH := p.adjust(`Pr(>Chisq)`, "BH"), by = Region]
d[, qvalue := {
  p  <- `Pr(>Chisq)`
  out <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  if (sum(ok) > 100) {
    q <- tryCatch(qvalue(p[ok])$qvalue, error = function(e) NULL)
    out[ok] <- if (is.null(q)) p.adjust(p[ok], "BH") else q
  } else {
    out[ok] <- p.adjust(p[ok], "BH")
  }
  out
}, by = Region]

setorder(d, Region, `Pr(>Chisq)`)
fwrite(d, file.path(DIR, sprintf("MASTNG_%s_all_comparisons.csv", PRE)))

# ---- summary ------------------------------------------------------------
s <- d[, .(n_tested      = .N,
           sig_BH_0.05   = sum(padjust_BH < 0.05, na.rm = TRUE),
           sig_q_0.05    = sum(qvalue < 0.05, na.rm = TRUE),
           up_q          = sum(qvalue < 0.05 & coef > 0, na.rm = TRUE),
           down_q        = sum(qvalue < 0.05 & coef < 0, na.rm = TRUE),
           min_p         = min(`Pr(>Chisq)`, na.rm = TRUE),
           n_cells_group1 = unique(n_cells_group1)[1],
           n_cells_group2 = unique(n_cells_group2)[1]),
       by = Region]
fwrite(s, file.path(DIR, sprintf("summary_FDR_%s.csv", PRE)))
print(s)

# ---- annotate peaks -----------------------------------------------------
ann <- fread("/data2st1/junyi/output/atac1112/dar/celltype.L2/MAST_dar_annotated.csv",
             select = c("names", "gene_name", "gene_id", "distance",
                        "annotation_x", "encodeCCRE", "primary_region"))
ann <- unique(ann, by = "names")
cat("annotation map:", nrow(ann), "peaks\n")

m <- merge(d, ann, by = "names", all.x = TRUE, sort = FALSE)
setorder(m, Region, `Pr(>Chisq)`)
fwrite(m, file.path(DIR, sprintf("MASTNG_%s_FDR_annotated.csv", PRE)))

sig <- m[!is.na(padjust_BH) & padjust_BH < 0.05]
fwrite(sig, file.path(DIR, sprintf("MASTNG_%s_sig_BH0.05_annotated.csv", PRE)))
cat("significant peaks (BH<0.05):", nrow(sig), "\n")

# per-region significant gene counts
gg <- sig[!is.na(gene_name) & gene_name != "",
          .(n_sig_peaks = .N,
            n_genes = uniqueN(gene_name),
            up = sum(coef > 0), down = sum(coef < 0)), by = Region]
print(gg)
fwrite(gg, file.path(DIR, sprintf("summary_sig_genes_%s.csv", PRE)))
cat("DONE\n")
