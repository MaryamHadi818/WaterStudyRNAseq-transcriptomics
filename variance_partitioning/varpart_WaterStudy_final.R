# =============================================================================
# Variance Partitioning — Metrosideros WaterStudy RNA-seq
# Hoffman & Schadt (2016) variancePartition package
#
# TWO-MODEL APPROACH (required by the 2x2 design):
#   Model A: ~ (1|Island) + (1|Treatment) + (1|Island:Treatment)
#   Model B: ~ (1|Niche)  + (1|Treatment) + (1|Niche:Treatment)
#
# Runs drought then waterlogging, then cross-stress comparison.
#
# Author : Maryam Hadi
# Study  : Common-garden water stress, 4 Metrosideros taxa,
#          2 islands (Hawaii/Oahu) x 2 niches (dry/wet) x 3 treatments
# =============================================================================

# =============================================================================
# 0.  USER SETTINGS
# =============================================================================

COUNT_D   <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/DvsC.L/DvsC.L.normalized_counts.txt"
COUNT_WL  <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/WLvsC.T/WLvsC.T.normalized_counts.txt"
META_D    <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/DvsC.removedflaggedS.xlsx"
META_WL   <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/WlvsC.removedflaggedS3.txt"
ANNOT     <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/cleanproannotation.xlsx"

N_GENES   <- 8000   # top MAD genes for network
N_CORES   <- 4      # CPU cores
OUT_DIR   <- "VarPart_WaterStudy"

# =============================================================================
# 1.  PACKAGES
# =============================================================================

# Run once then comment out:
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("variancePartition", "BiocParallel"))
# install.packages(c("readxl", "ggplot2", "tidyr", "openxlsx", "gridExtra"))

suppressPackageStartupMessages({
  library(variancePartition)
  library(BiocParallel)
  library(readxl)
  library(ggplot2)
  library(tidyr)
  library(openxlsx)
  library(gridExtra)
})

register(MulticoreParam(N_CORES))
dir.create(OUT_DIR, showWarnings = FALSE)

# Colour palette — shared across all figures
PAL <- c(
  "Island"           = "#E41A1C",
  "Niche"            = "#377EB8",
  "Treatment"        = "#4DAF4A",
  "Island:Treatment" = "#FF7F00",
  "Niche:Treatment"  = "#984EA3",
  "Residuals"        = "grey75"
)

cat("==========================================================\n")
cat("Metrosideros WaterStudy — Variance Partitioning\n")
cat(sprintf("Output: %s/\n", OUT_DIR))
cat("==========================================================\n\n")

# =============================================================================
# 2.  HELPER FUNCTIONS
# =============================================================================

# Safe column selector — avoids [ ] misinterpreting ":" in column names
safe_select <- function(df, cols) {
  idx <- match(intersect(cols, colnames(df)), colnames(df))
  df[, idx, drop = FALSE]
}

# Look up Description from annotation
get_desc <- function(ids, n = 65) {
  x <- annot[ids, "Description"]
  x[is.na(x)] <- "-"
  substr(as.character(x), 1, n)
}

# Add dominant term column (excludes Residuals)
add_dominant <- function(df, term_cols) {
  sub       <- safe_select(df, term_cols)
  df$dominant <- term_cols[apply(sub, 1, which.max)]
  df
}

# Second-largest term name
second_term <- function(row_vals) names(sort(row_vals, decreasing = TRUE))[2]

# =============================================================================
# 3.  ANNOTATION (loaded once, shared by both analyses)
# =============================================================================

cat("Loading annotation...\n")
annot           <- as.data.frame(read_excel(ANNOT))
colnames(annot)[1] <- "BlastHit"       # unnamed OmicsBox boolean col
rownames(annot) <- annot$SeqName
cat(sprintf("  %d genes, %d columns\n\n", nrow(annot), ncol(annot)))

# =============================================================================
# 4.  CORE FUNCTION  run_varpart(analysis)
# =============================================================================

run_varpart <- function(analysis) {

  stopifnot(analysis %in% c("drought", "WL"))

  is_drought <- analysis == "drought"
  label      <- ifelse(is_drought, "Drought (C vs D)", "Waterlogging (C vs WL)")
  trt_level  <- ifelse(is_drought, "D", "WL")
  pfx        <- ifelse(is_drought, "D", "WL")

  cat("##########################################################\n")
  cat(sprintf("## %s\n", label))
  cat("##########################################################\n\n")

  # ── 4a. Count matrix ────────────────────────────────────────────────────────
  cat("  Loading count matrix...\n")
  counts_raw <- read.table(ifelse(is_drought, COUNT_D, COUNT_WL),
                           sep = "\t", header = TRUE,
                           row.names = 1, check.names = FALSE)
  cat(sprintf("    %d genes x %d samples (full matrix)\n",
              nrow(counts_raw), ncol(counts_raw)))

  # ── 4b. Metadata ─────────────────────────────────────────────────────────────
  cat("  Loading metadata...\n")
  meta <- if (is_drought) as.data.frame(read_excel(META_D)) else
                          read.table(META_WL, sep = "\t", header = TRUE,
                                     stringsAsFactors = FALSE)
  rownames(meta) <- meta$SampleID
  cat(sprintf("    %d samples\n", nrow(meta)))

  # ── 4c. Derived variables ────────────────────────────────────────────────────
  meta$Niche     <- ifelse(meta$Taxa %in% c("I","T"), "dry", "wet")
  meta$Island    <- ifelse(meta$Island == "H",         "Hawaii", "Oahu")
  meta$Treatment <- factor(meta$Treatment, levels = c("C", trt_level))
  meta$Island    <- factor(meta$Island,    levels = c("Hawaii", "Oahu"))
  meta$Niche     <- factor(meta$Niche,     levels = c("dry", "wet"))
  meta$Taxa      <- factor(meta$Taxa)

  cat("\n  Design balance:\n")
  print(table(meta$Island, meta$Niche, meta$Treatment))

  # ── 4d. Subset to real (non-zero) samples ────────────────────────────────────
  keep <- meta$SampleID
  miss <- setdiff(keep, colnames(counts_raw))
  if (length(miss)) {
    cat(sprintf("  WARNING: %d metadata samples missing from matrix: %s\n",
                length(miss), paste(miss, collapse=", ")))
    keep <- intersect(keep, colnames(counts_raw))
    meta <- meta[keep, ]
  }

  counts_sub <- counts_raw[, keep]

  # Drop any all-zero columns (OmicsBox zeroes other-treatment samples)
  nonzero     <- colSums(counts_sub) > 0
  n_zeroed    <- sum(!nonzero)
  if (n_zeroed > 0) {
    cat(sprintf("  Removing %d all-zero columns (other-treatment samples)\n",
                n_zeroed))
    counts_sub <- counts_sub[, nonzero]
    meta       <- meta[colnames(counts_sub), ]
  }
  cat(sprintf("  Final matrix for analysis: %d genes x %d samples\n",
              nrow(counts_sub), ncol(counts_sub)))

  # ── 4e. Log2 transform ───────────────────────────────────────────────────────
  # Input is TMM-normalized (decimal values confirmed). log2(x+1) is correct.
  cat("  Log2(TMM+1) transforming...\n")
  expr_log <- log2(counts_sub + 1)

  # ── 4f. MAD filter ───────────────────────────────────────────────────────────
  cat(sprintf("  Filtering to top %d genes by MAD...\n", N_GENES))
  row_mad    <- apply(expr_log, 1, function(x) median(abs(x - median(x))))
  keep_genes <- names(sort(row_mad, decreasing = TRUE)[seq_len(N_GENES)])
  expr_filt  <- expr_log[keep_genes, ]
  cat(sprintf("    Retained: %d genes x %d samples\n",
              nrow(expr_filt), ncol(expr_filt)))

  # ── 4g. TWO-MODEL VARIANCE PARTITIONING ──────────────────────────────────────
  # The 2x2 design (one taxon per Island x Niche cell) is over-parameterized
  # when Island + Niche + both interactions are fitted simultaneously.
  # Solution: two separate focused models.
  #
  #   Model A — Island axis (tests H4):
  #     ~ (1|Island) + (1|Treatment) + (1|Island:Treatment)
  #
  #   Model B — Niche axis (tests H2):
  #     ~ (1|Niche) + (1|Treatment) + (1|Niche:Treatment)

  form_A <- ~ (1|Island) + (1|Treatment) + (1|Island:Treatment)
  form_B <- ~ (1|Niche)  + (1|Treatment) + (1|Niche:Treatment)

  cat("\n  Running Model A (Island axis)...\n")
  t0    <- proc.time()
  vp_A  <- fitExtractVarPartModel(expr_filt, form_A, meta,
                                  BPPARAM = MulticoreParam(N_CORES))
  cat(sprintf("    Done in %.0fs\n", (proc.time()-t0)["elapsed"]))

  cat("  Running Model B (Niche axis)...\n")
  t0    <- proc.time()
  vp_B  <- fitExtractVarPartModel(expr_filt, form_B, meta,
                                  BPPARAM = MulticoreParam(N_CORES))
  cat(sprintf("    Done in %.0fs\n\n", (proc.time()-t0)["elapsed"]))

  # ── 4h. Build combined data frame ────────────────────────────────────────────
  # Align on shared genes (a handful may fail REML in one model but not the other)
  dfA <- as.data.frame(vp_A)
  dfB <- as.data.frame(vp_B)

  # Clamp any residual negatives to 0
  dfA[dfA < 0] <- 0
  dfB[dfB < 0] <- 0

  dfA$gene_id <- rownames(dfA)
  dfB$gene_id <- rownames(dfB)

  shared <- intersect(dfA$gene_id, dfB$gene_id)
  n_drop <- N_GENES - length(shared)
  cat(sprintf("  Genes in both models: %d  (dropped %d REML failures)\n\n",
              length(shared), n_drop))

  A <- dfA[match(shared, dfA$gene_id), ]
  B <- dfB[match(shared, dfB$gene_id), ]
  stopifnot(identical(A$gene_id, B$gene_id))

  # Combined frame — draw each term from the model that estimated it
  vp_df <- data.frame(
    gene_id            = shared,
    Island             = A$Island,
    Niche              = B$Niche,
    Treatment          = (A$Treatment + B$Treatment) / 2,
    "Island:Treatment" = A[["Island:Treatment"]],
    "Niche:Treatment"  = B[["Niche:Treatment"]],
    Residuals          = (A$Residuals + B$Residuals) / 2,
    check.names        = FALSE,
    stringsAsFactors   = FALSE,
    row.names          = shared
  )

  ALL_TERMS <- c("Island","Niche","Treatment",
                 "Island:Treatment","Niche:Treatment","Residuals")
  DOM_TERMS <- setdiff(ALL_TERMS, "Residuals")

  # ── 4i. Summary ──────────────────────────────────────────────────────────────
  med  <- function(t) median(vp_df[[t]], na.rm=TRUE) * 100
  mn   <- function(t) mean(vp_df[[t]],   na.rm=TRUE) * 100
  sdev <- function(t) sd(vp_df[[t]],     na.rm=TRUE) * 100
  p10  <- function(t) mean(vp_df[[t]] > 0.10, na.rm=TRUE) * 100
  p20  <- function(t) mean(vp_df[[t]] > 0.20, na.rm=TRUE) * 100

  summary_df <- data.frame(
    Term       = ALL_TERMS,
    Model      = c("A","B","avg","A","B","avg"),
    Median_pct = round(sapply(ALL_TERMS, med),  3),
    Mean_pct   = round(sapply(ALL_TERMS, mn),   3),
    SD_pct     = round(sapply(ALL_TERMS, sdev), 3),
    Pct_gt10   = round(sapply(ALL_TERMS, p10),  1),
    Pct_gt20   = round(sapply(ALL_TERMS, p20),  1),
    row.names  = NULL,
    stringsAsFactors = FALSE
  )

  cat(sprintf("  ── SUMMARY: %s ──\n", label))
  print(summary_df[, c("Term","Model","Median_pct","Mean_pct","Pct_gt10")])

  # H4 result
  im <- med("Island");            nm <- med("Niche")
  tm <- med("Treatment")
  it <- med("Island:Treatment");  nt <- med("Niche:Treatment")

  ratio_str <- if (nm == 0) "Inf (Niche=0)" else sprintf("%.2fx", im/nm)
  verdict   <- if (im > nm) "ISLAND > NICHE  ->  H4 SUPPORTED" else
                             "NICHE  > ISLAND ->  H2 SUPPORTED"

  cat(sprintf("\n  H4 TEST (%s):\n", label))
  cat(sprintf("    Island              [Model A]: %6.3f%%\n", im))
  cat(sprintf("    Niche               [Model B]: %6.3f%%\n", nm))
  cat(sprintf("    Treatment               [avg]: %6.3f%%\n", tm))
  cat(sprintf("    Island x Treatment  [Model A]: %6.3f%%\n", it))
  cat(sprintf("    Niche  x Treatment  [Model B]: %6.3f%%\n", nt))
  cat(sprintf("    Island/Niche ratio: %s\n", ratio_str))
  cat(sprintf("    Verdict: %s\n\n", verdict))

  # ── 4j. Dominant term ────────────────────────────────────────────────────────
  vp_df <- add_dominant(vp_df, DOM_TERMS)

  dom_tbl     <- as.data.frame(table(vp_df$dominant), stringsAsFactors = FALSE)
  names(dom_tbl) <- c("Term","Genes")
  dom_tbl$Pct <- round(dom_tbl$Genes / sum(dom_tbl$Genes) * 100, 1)
  dom_tbl     <- dom_tbl[order(-dom_tbl$Genes), ]

  cat("  DOMINANT TERM PER GENE:\n")
  for (i in seq_len(nrow(dom_tbl)))
    cat(sprintf("    %-25s %5d  (%.1f%%)\n",
                dom_tbl$Term[i], dom_tbl$Genes[i], dom_tbl$Pct[i]))
  cat("\n")

  # ── 4k. Overlap: Island > 10% AND Treatment > 10% ────────────────────────────
  hi_isl  <- vp_df$gene_id[vp_df$Island    > 0.10]
  hi_trt  <- vp_df$gene_id[vp_df$Treatment > 0.10]
  ov_IT   <- intersect(hi_isl, hi_trt)
  cat(sprintf("  Island>10%% AND Treatment>10%%: %d genes\n", length(ov_IT)))

  # Second-largest term distributions
  idom <- safe_select(vp_df[vp_df$dominant=="Island",    ], DOM_TERMS)
  tdom <- safe_select(vp_df[vp_df$dominant=="Treatment", ], DOM_TERMS)
  if (nrow(idom) > 0) {
    cat("\n  In Island-dominant genes, 2nd-largest term:\n")
    print(table(apply(idom, 1, second_term)))
  }
  if (nrow(tdom) > 0) {
    cat("\n  In Treatment-dominant genes, 2nd-largest term:\n")
    print(table(apply(tdom, 1, second_term)))
  }
  cat("\n")

  # ── 4l. Top genes per term ────────────────────────────────────────────────────
  # Use Model A for Island/Island:Treatment, Model B for Niche/Niche:Treatment
  vp_src <- list(
    "Island"           = dfA,
    "Treatment"        = dfA,   # both models — use A
    "Island:Treatment" = dfA,
    "Niche"            = dfB,
    "Niche:Treatment"  = dfB
  )

  for (term in DOM_TERMS) {
    src       <- vp_src[[term]]
    src_shared <- src[src$gene_id %in% shared, ]
    ord       <- order(src_shared[[term]], decreasing = TRUE)[seq_len(min(15, nrow(src_shared)))]
    top_genes <- src_shared$gene_id[ord]
    top_vals  <- round(src_shared[[term]][ord] * 100, 1)
    top_desc  <- get_desc(top_genes)
    cat(sprintf("  TOP 15 by [%s]:\n", term))
    cat(sprintf("    %-50s %5s  Description\n", "Gene", "%var"))
    cat("    ", paste(rep("-", 85), collapse=""), "\n", sep="")
    for (i in seq_along(top_genes))
      cat(sprintf("    %-50s %4.1f%%  %s\n",
                  top_genes[i], top_vals[i], top_desc[i]))
    cat("\n")
  }

  # ── 4m. Save results ──────────────────────────────────────────────────────────

  # Annotate vp_df
  vp_ann             <- vp_df
  vp_ann$Description <- get_desc(vp_df$gene_id, n = 80)
  go_raw             <- annot[vp_df$gene_id, "GO Names"]
  vp_ann$GO_Names    <- ifelse(is.na(go_raw), "-", as.character(go_raw))

  # TSV — use safe column selection
  out_cols <- c("gene_id", ALL_TERMS, "dominant")
  out_cols <- out_cols[out_cols %in% colnames(vp_df)]
  tsv_path <- file.path(OUT_DIR, sprintf("varpart_results_%s.tsv", pfx))
  write.table(vp_df[, out_cols], tsv_path,
              sep = "\t", quote = FALSE, row.names = FALSE)

  # Per-dominant-term gene lists
  for (term in DOM_TERMS) {
    gl <- vp_df$gene_id[vp_df$dominant == term]
    writeLines(gl, file.path(OUT_DIR,
               sprintf("genes_%s_dominant_%s.txt",
                       gsub(":", "x", term), pfx)))
  }

  # Summary CSV
  csv_path <- file.path(OUT_DIR, sprintf("varpart_summary_%s.csv", pfx))
  write.csv(summary_df, csv_path, row.names = FALSE)

  # Excel workbook
  wb <- createWorkbook()

  addWorksheet(wb, "Summary")
  writeData(wb, "Summary", summary_df)

  ann_cols <- c("gene_id", ALL_TERMS, "dominant", "Description", "GO_Names")
  ann_cols <- ann_cols[ann_cols %in% colnames(vp_ann)]
  addWorksheet(wb, "All_genes")
  writeData(wb, "All_genes", vp_ann[, ann_cols])

  for (term in DOM_TERMS) {
    sn  <- gsub(":", "x", term)
    sub <- vp_ann[vp_ann$dominant == term, ann_cols]
    sub <- sub[order(-sub[[term]]), ]
    addWorksheet(wb, sn)
    writeData(wb, sn, sub)
  }

  ov_out <- vp_ann[vp_ann$gene_id %in% ov_IT, ann_cols]
  ov_out <- ov_out[order(-(ov_out$Island + ov_out$Treatment)), ]
  addWorksheet(wb, "Island_AND_Trt_10pct")
  writeData(wb, "Island_AND_Trt_10pct", ov_out)

  xlsx_path <- file.path(OUT_DIR, sprintf("VarPart_%s_results.xlsx", pfx))
  saveWorkbook(wb, xlsx_path, overwrite = TRUE)
  cat(sprintf("  Saved: %s\n  Saved: %s\n  Saved: %s\n\n",
              tsv_path, csv_path, xlsx_path))

  # ── 4n. Figures ───────────────────────────────────────────────────────────────
  trt_col    <- ifelse(is_drought, "#4DAF4A", "#1B9E77")
  fig_pal    <- PAL
  fig_pal["Treatment"] <- trt_col

  # Fig 1: Violin — Model A and Model B side by side
  vp_A_shared <- vp_A[shared, ]
  vp_B_shared <- vp_B[shared, ]

  pdf(file.path(OUT_DIR, sprintf("Fig_violin_%s.pdf", pfx)), 14, 5)
  pA <- plotVarPart(vp_A_shared, label.angle = 25,
                    col = fig_pal[c("Island","Treatment","Island:Treatment","Residuals")]) +
        ggtitle(sprintf("%s — Model A (Island axis)", label)) +
        theme(plot.title = element_text(size = 10))
  pB <- plotVarPart(vp_B_shared, label.angle = 25,
                    col = fig_pal[c("Niche","Treatment","Niche:Treatment","Residuals")]) +
        ggtitle(sprintf("%s — Model B (Niche axis)", label)) +
        theme(plot.title = element_text(size = 10))
  grid.arrange(pA, pB, ncol = 2)
  dev.off()

  # Fig 2: Bar — median per term (combined vp_df)
  bar_df      <- summary_df[summary_df$Term != "Residuals", ]
  bar_df$Term <- factor(bar_df$Term,
                        levels = bar_df$Term[order(-bar_df$Median_pct)])

  pdf(file.path(OUT_DIR, sprintf("Fig_bar_%s.pdf", pfx)), 6, 4)
  print(
    ggplot(bar_df, aes(x = Term, y = Median_pct, fill = Term)) +
      geom_col(width = 0.65, colour = "white") +
      geom_errorbar(aes(ymin = pmax(0, Median_pct - SD_pct/2),
                        ymax = Median_pct + SD_pct/2),
                    width = 0.25, colour = "grey30") +
      scale_fill_manual(values = fig_pal) +
      labs(title    = sprintf("Variance explained — %s", label),
           subtitle = sprintf("Island [Model A] = %.2f%%   Niche [Model B] = %.2f%%   Ratio = %s",
                              im, nm, ratio_str),
           x = NULL, y = "Median % variance") +
      theme_classic(base_size = 12) +
      theme(legend.position = "none",
            axis.text.x     = element_text(angle = 30, hjust = 1))
  )
  dev.off()

  # Fig 3: Dominant-term pie
  dom_pie      <- dom_tbl
  dom_pie$Term <- factor(dom_pie$Term,
                         levels = dom_pie$Term[order(-dom_pie$Genes)])
  pdf(file.path(OUT_DIR, sprintf("Fig_dominant_%s.pdf", pfx)), 5, 5)
  print(
    ggplot(dom_pie, aes(x = "", y = Genes, fill = Term)) +
      geom_col(width = 1, colour = "white") +
      coord_polar(theta = "y") +
      scale_fill_manual(values = fig_pal) +
      geom_text(aes(label = sprintf("%s\n%.1f%%", Term, Pct)),
                position = position_stack(vjust = 0.5),
                size = 3.2, colour = "white", fontface = "bold") +
      labs(title = sprintf("Dominant variance term — %s", label)) +
      theme_void(base_size = 11) + theme(legend.position = "none")
  )
  dev.off()

  # Fig 4: PCA — island-coloured vs niche-coloured
  pca_res         <- prcomp(t(expr_filt), scale. = FALSE)
  pca_df          <- as.data.frame(pca_res$x[, 1:3])
  pca_df$SampleID <- rownames(pca_df)
  pca_df          <- merge(pca_df,
                           meta[, c("SampleID","Island","Niche","Treatment")],
                           by = "SampleID")
  ve <- round(100 * summary(pca_res)$importance[2, 1:3], 1)

  p_isl <- ggplot(pca_df, aes(PC1, PC2, colour = Island, shape = Treatment)) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_colour_manual(values = c(Hawaii = "#E41A1C", Oahu = "#377EB8")) +
    labs(title = "Coloured by Island",
         x = sprintf("PC1 (%.1f%%)", ve[1]),
         y = sprintf("PC2 (%.1f%%)", ve[2])) +
    theme_classic(base_size = 11)

  p_nch <- ggplot(pca_df, aes(PC1, PC2, colour = Niche, shape = Treatment)) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_colour_manual(values = c(dry = "#FF7F00", wet = "#377EB8")) +
    labs(title = "Coloured by Niche",
         x = sprintf("PC1 (%.1f%%)", ve[1]),
         y = sprintf("PC2 (%.1f%%)", ve[2])) +
    theme_classic(base_size = 11)

  pdf(file.path(OUT_DIR, sprintf("Fig_PCA_%s.pdf", pfx)), 10, 4.5)
  grid.arrange(p_isl, p_nch, ncol = 2,
               top = sprintf("PCA — %s", label))
  dev.off()
  cat(sprintf("  Figures saved to %s/\n\n", OUT_DIR))

  # ── Return ────────────────────────────────────────────────────────────────────
  list(vp_df      = vp_df,
       vp_A       = vp_A,
       vp_B       = vp_B,
       summary_df = summary_df,
       ov_IT      = ov_IT,
       shared     = shared,
       pfx        = pfx,
       label      = label,
       im = im, nm = nm, tm = tm, it = it, nt = nt)
}

# =============================================================================
# 5.  RUN DROUGHT
# =============================================================================

res_D <- run_varpart("drought")

# =============================================================================
# 6.  RUN WATERLOGGING
# =============================================================================

res_WL <- run_varpart("WL")

# =============================================================================
# 7.  CROSS-STRESS COMPARISON
# =============================================================================

cat("##########################################################\n")
cat("## CROSS-STRESS COMPARISON\n")
cat("##########################################################\n\n")

ALL_TERMS <- c("Island","Niche","Treatment",
               "Island:Treatment","Niche:Treatment","Residuals")
DOM_TERMS <- setdiff(ALL_TERMS, "Residuals")

vp_d  <- res_D$vp_df
vp_wl <- res_WL$vp_df

# ── 7a. Median comparison table ───────────────────────────────────────────────
shared_terms <- intersect(ALL_TERMS,
                          intersect(colnames(vp_d), colnames(vp_wl)))

cross_df <- data.frame(
  Term        = shared_terms,
  Drought_pct = sapply(shared_terms,
                       function(t) round(median(vp_d[[t]],  na.rm=TRUE)*100, 3)),
  WL_pct      = sapply(shared_terms,
                       function(t) round(median(vp_wl[[t]], na.rm=TRUE)*100, 3)),
  stringsAsFactors = FALSE, row.names = NULL
)
cross_df$Delta     <- round(cross_df$WL_pct - cross_df$Drought_pct, 3)
cross_df$Direction <- ifelse(cross_df$Delta >  0.5, "up in WL",
                      ifelse(cross_df$Delta < -0.5, "down in WL", "stable"))

cat("Median % variance per term:\n")
print(cross_df)
cat(sprintf("\nH4 — Drought: Island=%.3f%%, Niche=%.3f%%  (ratio %s)\n",
            res_D$im, res_D$nm,
            ifelse(res_D$nm==0, "Inf", sprintf("%.2fx", res_D$im/res_D$nm))))
cat(sprintf("H4 — WL:     Island=%.3f%%, Niche=%.3f%%  (ratio %s)\n\n",
            res_WL$im, res_WL$nm,
            ifelse(res_WL$nm==0, "Inf", sprintf("%.2fx", res_WL$im/res_WL$nm))))

# ── 7b. Gene overlap by dominant term ─────────────────────────────────────────
shared_dom_terms <- intersect(DOM_TERMS,
                              intersect(colnames(vp_d), colnames(vp_wl)))

vp_d  <- add_dominant(vp_d,  shared_dom_terms)
vp_wl <- add_dominant(vp_wl, shared_dom_terms)

cat("GENE OVERLAP — dominant term across stresses:\n")
cat(sprintf("  %-25s  %6s  %6s  %6s  %s\n",
            "Term","D genes","WL genes","Shared","%"))
cat(paste(rep("-", 65), collapse=""), "\n")

overlap_list <- list()
for (term in shared_dom_terms) {
  d_set  <- vp_d$gene_id[vp_d$dominant   == term]
  wl_set <- vp_wl$gene_id[vp_wl$dominant == term]
  ov     <- intersect(d_set, wl_set)
  denom  <- min(length(d_set), length(wl_set))
  pct    <- if (denom > 0) round(length(ov)/denom*100, 1) else NA
  cat(sprintf("  %-25s  %6d  %6d  %6d  %.1f%%\n",
              term, length(d_set), length(wl_set), length(ov), pct))
  overlap_list[[term]] <- ov
}

isl_both <- overlap_list[["Island"]]
trt_both <- overlap_list[["Treatment"]]

cat(sprintf("\nIsland-dominant BOTH stresses:    %d genes\n", length(isl_both)))
cat(sprintf("Treatment-dominant BOTH stresses: %d genes (H1 backbone)\n\n",
            length(trt_both)))

# Save gene lists
writeLines(isl_both,
           file.path(OUT_DIR, "genes_Island_dominant_BOTH.txt"))
writeLines(trt_both,
           file.path(OUT_DIR, "genes_Treatment_dominant_BOTH.txt"))
for (term in shared_dom_terms) {
  writeLines(overlap_list[[term]],
             file.path(OUT_DIR,
             sprintf("genes_%s_dominant_BOTH.txt",
                     gsub(":", "x", term))))
}

# ── 7c. Annotated top-gene tables ─────────────────────────────────────────────
print_top_shared <- function(gene_set, vp_d, vp_wl, term, n = 20) {
  if (length(gene_set) == 0) return(invisible(NULL))
  d_vals  <- vp_d[match(gene_set, vp_d$gene_id), term]
  wl_vals <- vp_wl[match(gene_set, vp_wl$gene_id), term]
  avg     <- (d_vals + wl_vals) / 2
  ord     <- order(-avg)[seq_len(min(n, length(avg)))]
  cat(sprintf("Top %d %s-dominant genes in BOTH stresses:\n", n, term))
  cat(sprintf("  %-50s  %7s  %7s  Description\n", "Gene","D %","WL %"))
  cat("  ", paste(rep("-",100), collapse=""), "\n", sep="")
  for (i in ord)
    cat(sprintf("  %-50s  %6.1f%%  %6.1f%%  %s\n",
                gene_set[i],
                d_vals[i]*100, wl_vals[i]*100,
                get_desc(gene_set[i])))
  cat("\n")
}

print_top_shared(isl_both, vp_d, vp_wl, "Island")
print_top_shared(trt_both, vp_d, vp_wl, "Treatment")

# ── 7d. Cross-stress Excel workbook ───────────────────────────────────────────
make_both_df <- function(gene_set, vp_d, vp_wl, term) {
  if (length(gene_set) == 0) return(data.frame())
  d_sub  <- vp_d[vp_d$gene_id  %in% gene_set, ]
  wl_sub <- vp_wl[vp_wl$gene_id %in% gene_set, ]
  mg     <- merge(d_sub[, c("gene_id", term)],
                  wl_sub[, c("gene_id", term)],
                  by = "gene_id", suffixes = c("_D","_WL"))
  mg$avg          <- (mg[[paste0(term,"_D")]] + mg[[paste0(term,"_WL")]]) / 2
  mg$Description  <- get_desc(mg$gene_id)
  mg[order(-mg$avg), ]
}

wb_cs <- createWorkbook()
addWorksheet(wb_cs, "CrossStress_summary");  writeData(wb_cs, "CrossStress_summary",  cross_df)
addWorksheet(wb_cs, "Island_BOTH");          writeData(wb_cs, "Island_BOTH",          make_both_df(isl_both, vp_d, vp_wl, "Island"))
addWorksheet(wb_cs, "Treatment_BOTH");       writeData(wb_cs, "Treatment_BOTH",       make_both_df(trt_both, vp_d, vp_wl, "Treatment"))
saveWorkbook(wb_cs,
             file.path(OUT_DIR, "VarPart_CrossStress.xlsx"),
             overwrite = TRUE)

# ── 7e. Cross-stress figures ───────────────────────────────────────────────────

# Grouped bar
cs_long <- pivot_longer(
  cross_df[cross_df$Term != "Residuals", ],
  cols = c("Drought_pct","WL_pct"),
  names_to = "Stress", values_to = "Median_pct"
)
cs_long$Stress <- ifelse(cs_long$Stress == "Drought_pct",
                         "Drought", "Waterlogging")
cs_long$Term   <- factor(cs_long$Term, levels = c("Island","Niche","Treatment",
                                                   "Island:Treatment",
                                                   "Niche:Treatment"))
pdf(file.path(OUT_DIR, "Fig_cross_stress_bar.pdf"), 7, 4.5)
print(
  ggplot(cs_long, aes(x = Term, y = pmax(0, Median_pct),
                      fill = Stress, group = Stress)) +
    geom_col(position = position_dodge(0.75), width = 0.65,
             colour = "white") +
    scale_fill_manual(values = c(Drought = "#D95F02",
                                 Waterlogging = "#1B9E77")) +
    labs(title    = "Variance partitioning — Drought vs Waterlogging",
         subtitle = sprintf(
           "Island/Niche — Drought: %s   Waterlogging: %s",
           ifelse(res_D$nm==0,  "Inf", sprintf("%.2fx", res_D$im/res_D$nm)),
           ifelse(res_WL$nm==0, "Inf", sprintf("%.2fx", res_WL$im/res_WL$nm))),
         x = NULL, y = "Median % variance", fill = NULL) +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          legend.position = "top")
)
dev.off()

# Side-by-side violins (Model A only — Island axis headline figure)
vp_A_D_shared  <- res_D$vp_A[res_D$shared,  ]
vp_A_WL_shared <- res_WL$vp_A[res_WL$shared, ]

pdf(file.path(OUT_DIR, "Fig_violin_ModelA_both.pdf"), 14, 5)
pD  <- plotVarPart(vp_A_D_shared,  label.angle=25,
                   col = PAL[c("Island","Treatment","Island:Treatment","Residuals")]) +
       ggtitle("Drought — Model A (Island axis)")  +
       theme(plot.title = element_text(size=10))
pWL <- plotVarPart(vp_A_WL_shared, label.angle=25,
                   col = c(PAL[c("Island","Island:Treatment","Residuals")],
                           Treatment = "#1B9E77")) +
       ggtitle("Waterlogging — Model A (Island axis)") +
       theme(plot.title = element_text(size=10))
grid.arrange(pD, pWL, ncol=2,
             top="Variance Partitioning — Island axis (Model A)")
dev.off()

cat(sprintf("Cross-stress outputs saved to %s/\n\n", OUT_DIR))

# =============================================================================
# 8.  FILE LISTING + SESSION INFO
# =============================================================================

cat("==========================================================\n")
cat("OUTPUT FILES\n")
cat("==========================================================\n")
for (f in sort(list.files(OUT_DIR)))
  cat(sprintf("  %s\n", f))

cat("\n")
sessionInfo()
cat(sprintf("\nDone. All outputs in: %s/\n", OUT_DIR))
