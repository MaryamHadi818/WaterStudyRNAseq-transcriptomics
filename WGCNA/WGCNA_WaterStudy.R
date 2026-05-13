# =============================================================================
# WGCNA Analysis — Metrosideros WaterStudy RNA-seq
# Langfelder & Horvath (2008) WGCNA package
#
# Design: TWO SEPARATE NETWORKS
#   Network 1 — Drought   (C + D, all 4 taxa, n=44 samples)
#   Network 2 — Waterlogging (C + WL, all 4 taxa, n=41 samples)
#
# Each network:
#   1. Soft-power selection (scale-free topology)
#   2. Signed network construction (TOMtype = "signed")
#   3. Module detection (dynamic tree cut)
#   4. Module-trait correlations (Island, Niche, Treatment, Taxa)
#   5. Hub gene identification per module
#   6. Functional annotation of stress-relevant modules
#   7. Cross-network module comparison (drought vs WL)
#
# Author: Maryam Hadi
# Study:  Common-garden water stress experiment, 4 Metrosideros taxa
# =============================================================================

# =============================================================================
# 0.  USER SETTINGS
# =============================================================================
# ── Input files ───────────────────────────────────────────────────────────────
COUNT_D    <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/DvsC.L/DvsC.L.normalized_counts.txt"
COUNT_WL   <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/WLvsC.T/WLvsC.T.normalized_counts.txt"
META_D     <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/DvsC.removedflaggedS.xlsx"   # ← ADD THIS
META_WL    <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/WlvsC.removedflaggedS3.txt"
ANNOT_FILE <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/cleanproannotation.xlsx"


N_GENES    <- 5000    # top MAD genes (5000 recommended for stable modules with n~44)
N_HUB <- 10
N_CORES    <- 4       # parallel threads
OUT_DIR    <- "WGCNA_WaterStudy"

# WGCNA parameters
NETWORK_TYPE  <- "signed"       # signed: distinguishes positive/negative correlation
MIN_MOD_SIZE  <- 30             # minimum genes per module
MERGE_CUT     <- 0.25           # merge height (0.25 = r>0.75 to merge)
DEEP_SPLIT    <- 2              # tree-cutting sensitivity (2 = default)

# =============================================================================
# 1.  PACKAGES
# =============================================================================

# COMMENTED OUT — packages already installed
# BiocManager::install(c("impute", "preprocessCore", "GO.db", "AnnotationDbi"))
# install.packages("WGCNA")

suppressPackageStartupMessages({
  library(WGCNA)
  library(readxl)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
  library(gridExtra)
  library(RColorBrewer)
  library(pheatmap)
})

options(stringsAsFactors = FALSE)
allowWGCNAThreads(nThreads = N_CORES)
dir.create(OUT_DIR, showWarnings = FALSE)

cat("==========================================================\n")
cat("Metrosideros WaterStudy — WGCNA\n")
cat(sprintf("Output: %s/\n", OUT_DIR))
cat("==========================================================\n\n")

# =============================================================================
# 2.  LOAD ANNOTATION
# =============================================================================

cat("Loading annotation...\n")
annot           <- as.data.frame(read_excel(ANNOT_FILE))
colnames(annot)[1] <- "BlastHit"
rownames(annot) <- annot$SeqName

get_desc <- function(ids, n = 60) {
  x <- annot[ids, "Description"]
  x[is.na(x)] <- "-"
  substr(as.character(x), 1, n)
}
cat(sprintf("  %d genes annotated\n\n", nrow(annot)))

## =============================================================================
# 3.  DROUGHT METADATA
# =============================================================================

cat("Loading drought metadata...\n")
meta_D <- as.data.frame(read_excel(META_D))
rownames(meta_D) <- meta_D$SampleID

# Add derived variables
meta_D$Niche     <- ifelse(meta_D$Taxa %in% c("I","T"), "dry", "wet")
meta_D$Island    <- ifelse(meta_D$Island == "H", "Hawaii", "Oahu")
meta_D$Treatment <- factor(meta_D$Treatment, levels = c("C","D"))
meta_D$Island    <- factor(meta_D$Island,    levels = c("Hawaii","Oahu"))
meta_D$Niche     <- factor(meta_D$Niche,     levels = c("dry","wet"))
meta_D$Taxa      <- factor(meta_D$Taxa,      levels = c("I","G","L","T"))

cat(sprintf("  Drought metadata: %d samples\n", nrow(meta_D)))
print(table(meta_D$Taxa, meta_D$Treatment))

# =============================================================================
# 4.  WATERLOGGING METADATA
# =============================================================================

meta_WL <- read.table(META_WL, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
meta_WL$Niche     <- ifelse(meta_WL$Taxa %in% c("I","T"), "dry", "wet")
meta_WL$Island    <- ifelse(meta_WL$Island == "H", "Hawaii", "Oahu")
meta_WL$Treatment <- factor(meta_WL$Treatment, levels = c("C","WL"))
meta_WL$Island    <- factor(meta_WL$Island,    levels = c("Hawaii","Oahu"))
meta_WL$Niche     <- factor(meta_WL$Niche,     levels = c("dry","wet"))
meta_WL$Taxa      <- factor(meta_WL$Taxa,      levels = c("I","G","L","T"))
rownames(meta_WL) <- meta_WL$SampleID

cat(sprintf("\nWL metadata: %d samples\n", nrow(meta_WL)))
print(table(meta_WL$Taxa, meta_WL$Treatment))

# =============================================================================
# 5.  CORE WGCNA FUNCTION
# =============================================================================

run_wgcna <- function(count_file, meta, analysis, trt_level) {

  cat("\n##############################################################\n")
  cat(sprintf("## WGCNA: %s\n", toupper(analysis)))
  cat("##############################################################\n\n")

  pfx <- ifelse(analysis == "drought", "D", "WL")

  # 5a. Load count matrix
  cat("  Loading count matrix...\n")
  counts_raw <- read.table(count_file, sep="\t", header=TRUE,
                           row.names=1, check.names=FALSE)
  keep       <- meta$SampleID
  counts_sub <- counts_raw[, keep]
  nonzero    <- colSums(counts_sub) > 0
  counts_sub <- counts_sub[, nonzero]
  meta_sub   <- meta[colnames(counts_sub), ]
  cat(sprintf("    Matrix: %d genes x %d samples (after removing zero columns)\n",
              nrow(counts_sub), ncol(counts_sub)))

  # 5b. Log2 transform
  expr_log <- log2(counts_sub + 1)

  # 5c. MAD filter
  cat(sprintf("  Filtering to top %d genes by MAD...\n", N_GENES))
  row_mad    <- apply(expr_log, 1, function(x) median(abs(x - median(x))))
  keep_genes <- names(sort(row_mad, decreasing=TRUE)[seq_len(N_GENES)])
  expr_filt  <- t(expr_log[keep_genes, ])
  cat(sprintf("    %d genes x %d samples (transposed for WGCNA)\n",
              ncol(expr_filt), nrow(expr_filt)))

  # 5d. Quality check
  cat("  Checking sample quality...\n")
  gsg <- goodSamplesGenes(expr_filt, verbose=0)
  if (!gsg$allOK) {
    cat(sprintf("    Removing %d bad genes and %d bad samples\n",
                sum(!gsg$goodGenes), sum(!gsg$goodSamples)))
    expr_filt <- expr_filt[gsg$goodSamples, gsg$goodGenes]
  } else {
    cat("    All samples and genes passed quality check\n")
  }

  # 5e. Soft power
  cat("  Selecting soft-thresholding power (scale-free topology)...\n")
  powers <- c(1:20)
  sft    <- pickSoftThreshold(expr_filt, powerVector=powers,
                              networkType=NETWORK_TYPE, verbose=0)
  rsq     <- -sign(sft$fitIndices[,3]) * sft$fitIndices[,2]
  meank   <- sft$fitIndices[,5]
  ok_pow  <- powers[rsq >= 0.85]
  soft_pw <- if (length(ok_pow) > 0) min(ok_pow) else powers[which.max(rsq)]
  cat(sprintf("    Selected soft power: beta = %d  (R2 = %.3f, mean k = %.1f)\n",
              soft_pw, rsq[soft_pw], meank[soft_pw]))
  print(sft$fitIndices)

  pdf(file.path(OUT_DIR, sprintf("Fig_softpower_%s.pdf", pfx)), 10, 4)
  par(mfrow=c(1,2))
  plot(powers, rsq, type="b", pch=19, col="steelblue",
       xlab="Soft power", ylab="Scale-free R2",
       main=sprintf("Scale-free topology - %s", toupper(analysis)))
  abline(h=0.85, col="red", lty=2)
  plot(powers, meank, type="b", pch=19, col="darkorange",
       xlab="Soft power", ylab="Mean connectivity")
  abline(v=soft_pw, col="red", lty=2)
  dev.off()

  # 5f. Network construction
  cat("  Building signed co-expression network...\n")
  cat(sprintf("    networkType=%s, softPower=%d, minModuleSize=%d, mergeCutHeight=%.2f\n",
              NETWORK_TYPE, soft_pw, MIN_MOD_SIZE, MERGE_CUT))
  bwnet <- blockwiseModules(
    expr_filt,
    power=soft_pw, networkType=NETWORK_TYPE, TOMType=NETWORK_TYPE,
    minModuleSize=MIN_MOD_SIZE, mergeCutHeight=MERGE_CUT,
    deepSplit=DEEP_SPLIT, numericLabels=FALSE,
    pamRespectsDendro=FALSE, saveTOMs=FALSE,
    verbose=0, nThreads=N_CORES
  )
  modules          <- bwnet$colors
  module_eigengenes <- bwnet$MEs
  n_modules <- length(unique(modules)) - 1
  n_grey    <- sum(modules == "grey")
  cat(sprintf("    Modules detected: %d (+ grey = unassigned)\n", n_modules))
  cat(sprintf("    Grey (unassigned) genes: %d (%.1f%%)\n",
              n_grey, n_grey/length(modules)*100))
  mod_sizes <- sort(table(modules), decreasing=TRUE)
  cat("    Module sizes:\n")
  for (i in seq_len(min(15, nrow(mod_sizes))))
    cat(sprintf("      %-20s %d genes\n", names(mod_sizes)[i], mod_sizes[i]))

  # 5g. Dendrogram
  pdf(file.path(OUT_DIR, sprintf("Fig_dendrogram_%s.pdf", pfx)), 12, 6)
  plotDendroAndColors(bwnet$dendrograms[[1]],
    modules[bwnet$blockGenes[[1]]], "Module colours",
    dendroLabels=FALSE, hang=0.03, addGuide=TRUE, guideHang=0.05,
    main=sprintf("Gene dendrogram - %s", toupper(analysis)))
  dev.off()

  # 5h. Module-trait correlations
  cat("  Computing module-trait correlations...\n")
  traits <- data.frame(
    Treatment = as.numeric(meta_sub$Treatment) - 1,
    Island    = ifelse(meta_sub$Island == "Hawaii", 1, 0),
    Niche     = ifelse(meta_sub$Niche  == "dry",    1, 0),
    Taxon_I   = as.numeric(meta_sub$Taxa == "I"),
    Taxon_G   = as.numeric(meta_sub$Taxa == "G"),
    Taxon_L   = as.numeric(meta_sub$Taxa == "L"),
    Taxon_T   = as.numeric(meta_sub$Taxa == "T"),
    row.names = rownames(meta_sub)
  )
  traits <- traits[rownames(module_eigengenes), ]
  n_samp         <- nrow(module_eigengenes)
  mod_trait_cor  <- cor(module_eigengenes, traits, use="pairwise.complete.obs")
  mod_trait_pval <- corPvalueStudent(mod_trait_cor, n_samp)
  cor_df         <- as.data.frame(mod_trait_cor);  cor_df$Module  <- rownames(cor_df)
  pval_df        <- as.data.frame(mod_trait_pval); pval_df$Module <- rownames(pval_df)
  sig_mods <- rownames(mod_trait_cor)[
    apply(mod_trait_pval[, c("Treatment","Island","Niche")], 1, min) < 0.05]
  cat(sprintf("    Modules with p<0.05 for Treatment, Island, or Niche: %d\n",
              length(sig_mods)))

  pdf(file.path(OUT_DIR, sprintf("Fig_module_trait_heatmap_%s.pdf", pfx)), 10, 12)
  textMatrix <- paste0(round(mod_trait_cor, 2), "\n(",
                       signif(mod_trait_pval, 1), ")")
  dim(textMatrix) <- dim(mod_trait_cor)
  par(mar=c(6,12,3,3))
  labeledHeatmap(Matrix=mod_trait_cor, xLabels=colnames(traits),
    yLabels=rownames(mod_trait_cor), ySymbols=rownames(mod_trait_cor),
    colorLabels=FALSE, colors=blueWhiteRed(50), textMatrix=textMatrix,
    setStdMargins=FALSE, cex.text=0.5, zlim=c(-1,1),
    main=sprintf("Module-trait correlations - %s", toupper(analysis)))
  dev.off()

  # 5i. Compute kME and build gene_df, then extract hub genes
  cat("  Computing kME and identifying hub genes...\n")

  # Step 1: compute kME
  kME <- signedKME(expr_filt, module_eigengenes)
  colnames(kME) <- sub("^kME", "", colnames(kME))

  # Step 2: build gene_df with kME stored per gene (avoids R rowname-drop bug)
  gene_df <- data.frame(Gene=names(modules), Module=modules,
                        Description=get_desc(names(modules)),
                        stringsAsFactors=FALSE)
  for (mod in unique(modules)) {
    if (mod == "grey" || !mod %in% colnames(kME)) next
    kme_col_name <- paste0("kME_", mod)
    gene_df[[kme_col_name]] <- NA
    gns <- names(modules)[modules == mod]
    gns <- gns[gns %in% rownames(kME)]
    if (length(gns) > 0)
      gene_df[gene_df$Gene %in% gns, kme_col_name] <- kME[gns, mod]
  }
  cat(sprintf("    gene_df: %d genes, %d columns\n", nrow(gene_df), ncol(gene_df)))

  # Step 3: extract hub genes from gene_df
  kme_mod_cols <- grep("^kME_", colnames(gene_df), value=TRUE)
  hub_list <- list()
  for (kme_col in kme_mod_cols) {
    mod    <- sub("^kME_", "", kme_col)
    if (mod == "grey") next
    sub_df <- gene_df[gene_df$Module == mod & !is.na(gene_df[[kme_col]]),
                      c("Gene", kme_col, "Description")]
    colnames(sub_df)[2] <- "kME"
    sub_df <- sub_df[order(-sub_df$kME), ]
    if (nrow(sub_df) == 0) next
    n_top  <- min(10, nrow(sub_df))
    top_df <- sub_df[seq_len(n_top), ]
    hub_list[[mod]] <- data.frame(
      Module=rep(mod, n_top), Gene=top_df$Gene,
      kME=round(top_df$kME, 4), Description=top_df$Description,
      stringsAsFactors=FALSE, row.names=NULL)
  }
  hub_df <- if (length(hub_list)==0) {
    data.frame(Module=character(), Gene=character(),
               kME=numeric(), Description=character())
  } else { do.call(rbind, hub_list) }
  rownames(hub_df) <- NULL
  cat(sprintf("    Hub genes: %d across %d modules\n",
              nrow(hub_df), length(hub_list)))
  for (mod in names(hub_list))
    cat(sprintf("      %-12s  kME=%.3f  %s\n", mod,
                hub_list[[mod]]$kME[1],
                substr(hub_list[[mod]]$Description[1], 1, 55)))

  # 5j. Module classification
  terms_no_resid <- c("Treatment","Island","Niche",
                      "Island:Treatment","Niche:Treatment")
  classify_module <- function(cor_row, pval_row) {
    toi <- c("Treatment","Island","Niche")
    sig <- pval_row[toi] < 0.05
    if (!any(sig, na.rm=TRUE)) return("Not significant")
    dom <- toi[which.max(abs(cor_row[toi[sig]]))]
    sprintf("%s (%s)", dom, ifelse(cor_row[dom] > 0, "positive","negative"))
  }
  module_class <- apply(
    cbind(mod_trait_cor[, c("Treatment","Island","Niche")],
          mod_trait_pval[, c("Treatment","Island","Niche")]),
    1, function(row) classify_module(row[1:3], row[4:6]))
  mod_summary <- data.frame(
    Module        = rownames(mod_trait_cor),
    Size          = as.integer(table(modules)[sub("^ME","",rownames(mod_trait_cor))]),
    Class         = module_class,
    Cor_Treatment = round(mod_trait_cor[,"Treatment"], 3),
    P_Treatment   = signif(mod_trait_pval[,"Treatment"], 3),
    Cor_Island    = round(mod_trait_cor[,"Island"], 3),
    P_Island      = signif(mod_trait_pval[,"Island"], 3),
    Cor_Niche     = round(mod_trait_cor[,"Niche"], 3),
    P_Niche       = signif(mod_trait_pval[,"Niche"], 3),
    stringsAsFactors=FALSE)
  cat("\n  MODULE CLASSIFICATION:\n")
  for (i in seq_len(nrow(mod_summary))) {
    r <- mod_summary[i,]
    if (r$Module == "MEgrey") next
    cat(sprintf("    %-20s %5d  %-35s  %+.3f  %+.3f  %+.3f\n",
                r$Module, r$Size, r$Class,
                r$Cor_Treatment, r$Cor_Island, r$Cor_Niche))
  }

  # 5k. Eigengene plots for key modules
  key_mods <- mod_summary$Module[
    mod_summary$Module != "MEgrey" &
    (abs(mod_summary$Cor_Treatment) > 0.5 |
     abs(mod_summary$Cor_Island)    > 0.5 |
     abs(mod_summary$Cor_Niche)     > 0.5)]
  key_mods <- key_mods[!is.na(key_mods)]
  if (length(key_mods) > 0) {
    n_key  <- min(length(key_mods), 9)
    n_cols <- min(3, n_key)
    n_rows <- ceiling(n_key / n_cols)
    col_map <- c(Hawaii="#E41A1C", Oahu="#377EB8")
    pch_map <- c(C=16, D=17, WL=17)
    trt_labels <- levels(meta_sub$Treatment)
    pdf(file.path(OUT_DIR, sprintf("Fig_eigengene_key_modules_%s.pdf", pfx)),
        width=5*n_cols+1.5, height=4*n_rows)
    layout(matrix(c(seq_len(n_key),
                    rep(n_key+1, n_rows*n_cols-n_key+n_rows),
                    rep(n_key+1, n_rows)),
                  nrow=n_rows, ncol=n_cols+1),
           widths=c(rep(5, n_cols), 1.5))
    par(mar=c(4,4,3.5,1))
    for (i in seq_len(n_key)) {
      me       <- key_mods[i]
      mod_name <- sub("^ME","",me)
      me_vals  <- module_eigengenes[, me]
      island_col <- col_map[as.character(meta_sub$Island)]
      trt_pch    <- pch_map[as.character(meta_sub$Treatment)]
      taxon_order <- order(meta_sub$Taxa, meta_sub$Treatment)
      taxa_ordered <- as.character(meta_sub$Taxa[taxon_order])
      rle_taxa <- rle(taxa_ordered)
      ends <- cumsum(rle_taxa$lengths)
      mids <- ends - rle_taxa$lengths/2 + 0.5
      plot(seq_along(me_vals), me_vals[taxon_order],
           col=island_col[taxon_order], pch=trt_pch[taxon_order], cex=1.6,
           xlab="Samples (grouped by taxon)", ylab="Module eigengene",
           main=sprintf("%s module\nIsl r=%+.2f  Trt r=%+.2f  Niche r=%+.2f",
                        mod_name,
                        mod_summary$Cor_Island[mod_summary$Module==me],
                        mod_summary$Cor_Treatment[mod_summary$Module==me],
                        mod_summary$Cor_Niche[mod_summary$Module==me]),
           cex.main=0.82, xaxt="n")
      abline(h=0, lty=2, col="grey60")
      axis(1, at=mids, labels=rle_taxa$values, tick=FALSE, cex.axis=0.9)
      abline(v=ends[-length(ends)]+0.5, col="grey80", lty=3)
    }
    par(mar=c(0,0,0,0)); plot.new()
    legend("center", bty="n", title=expression(bold("Island")),
           legend=c("Hawaii","Oahu"), col=c("#E41A1C","#377EB8"),
           pch=16, pt.cex=1.6, cex=0.95, y.intersp=1.3)
    legend("bottom", bty="n", title=expression(bold("Treatment")),
           legend=c("Control", ifelse(pfx=="D","Drought","Waterlogging")),
           col="grey30", pch=c(16,17), pt.cex=1.6, cex=0.95, y.intersp=1.3)
    dev.off()
  }

  # 5l. Save results
  vp_ann          <- gene_df
  go_raw          <- annot[gene_df$Gene, "GO Names"]
  vp_ann$GO_Names <- ifelse(is.na(go_raw), "-", as.character(go_raw))
  tsv_path <- file.path(OUT_DIR, sprintf("varpart_results_%s.tsv", pfx))
  write.table(gene_df[, c("Gene","Module")], tsv_path,
              sep="\t", quote=FALSE, row.names=FALSE)
  for (mod in unique(modules)) {
    gl <- names(modules)[modules == mod]
    writeLines(gl, file.path(OUT_DIR,
               sprintf("genes_module_%s_%s.txt", mod, pfx)))
  }
  wb <- createWorkbook()
  addWorksheet(wb, "Module_summary"); writeData(wb, "Module_summary", mod_summary)
  addWorksheet(wb, "Gene_modules");   writeData(wb, "Gene_modules",   gene_df)
  addWorksheet(wb, "Hub_genes");      writeData(wb, "Hub_genes",      hub_df)
  addWorksheet(wb, "ModTrait_cor");   writeData(wb, "ModTrait_cor",   cor_df)
  addWorksheet(wb, "ModTrait_pval");  writeData(wb, "ModTrait_pval",  pval_df)
  xlsx_path <- file.path(OUT_DIR, sprintf("WGCNA_%s_results.xlsx", pfx))
  saveWorkbook(wb, xlsx_path, overwrite=TRUE)
  cat(sprintf("  Saved: %s\n", xlsx_path))

  list(modules=modules, MEs=module_eigengenes, kME=kME,
       mod_summary=mod_summary, hub_df=hub_df, traits=traits,
       meta=meta_sub, expr=expr_filt, soft_pw=soft_pw, pfx=pfx)
}  # closes run_wgcna()

res_D <- run_wgcna(COUNT_D, meta_D, "drought", "D")

# =============================================================================
# 7.  RUN WATERLOGGING NETWORK
# =============================================================================

res_WL <- run_wgcna(COUNT_WL, meta_WL, "waterlogging", "WL")

# =============================================================================
# 8.  CROSS-NETWORK MODULE COMPARISON
# =============================================================================

cat("\n##############################################################\n")
cat("## CROSS-NETWORK MODULE COMPARISON\n")
cat("##############################################################\n\n")

# ── 8a. Module preservation ──────────────────────────────────────────────────
# Tests whether drought modules are preserved in the WL network
cat("Running module preservation (drought -> WL)...\n")
cat("(This may take 5-15 minutes)\n")

# Find genes in BOTH networks
genes_D  <- names(res_D$modules)
genes_WL <- names(res_WL$modules)
shared_genes <- intersect(genes_D, genes_WL)
cat(sprintf("  Shared genes in both networks: %d\n", length(shared_genes)))

# Prepare multi-set expression data
multi_expr <- list(
  Drought     = list(data = res_D$expr[,  shared_genes]),
  Waterlogging= list(data = res_WL$expr[, shared_genes])
)
multi_color <- list(
  Drought      = res_D$modules[shared_genes],
  Waterlogging = res_WL$modules[shared_genes]
)

pres <- modulePreservation(
  multiData   = multi_expr,
  multiColor  = multi_color,
  dataIsExpr  = TRUE,
  referenceNetworks = 1,
  nPermutations     = 200,
  randomSeed        = 1,
  networkType       = NETWORK_TYPE,
  verbose           = 0
)

# Extract Z-summary statistics (Zsummary > 10 = strongly preserved)
# Reference = drought, test = WL
zsummary <- pres$preservation$Z$ref.Drought$inColumnsAlsoPresentIn.Waterlogging
zsummary_df <- data.frame(
  Module      = rownames(zsummary),
  Zsummary    = round(zsummary$Zsummary.pres, 3),
  Zdensity    = round(zsummary$Zdensity.pres, 3),
  Zconnectivity = round(zsummary$Zconnectivity.pres, 3),
  ModuleSize  = as.integer(table(res_D$modules[shared_genes])[rownames(zsummary)]),
  stringsAsFactors = FALSE
)
zsummary_df$Preserved <- ifelse(zsummary_df$Zsummary > 10, "Strongly",
                          ifelse(zsummary_df$Zsummary > 2, "Moderately",
                                 "Not preserved"))
zsummary_df <- zsummary_df[order(-zsummary_df$Zsummary), ]

cat("\nMODULE PRESERVATION (Drought -> Waterlogging):\n")
cat(sprintf("  %-20s %10s %10s %-16s\n",
            "Module","Zsummary","ModSize","Status"))
cat(paste(rep("-", 62), collapse = ""), "\n")
for (i in seq_len(nrow(zsummary_df))) {
  r <- zsummary_df[i, ]
  if (r$Module %in% c("gold","grey")) next
  cat(sprintf("  %-20s %+9.2f  %9d  %s\n",
              r$Module, r$Zsummary, r$ModuleSize, r$Preserved))
}

# Preservation figure
pdf(file.path(OUT_DIR, "Fig_module_preservation.pdf"), 8, 6)
par(mar = c(5, 5, 4, 2))
plot(log10(zsummary_df$ModuleSize + 1),
     zsummary_df$Zsummary,
     col = if(exists("moduleColor")) moduleColor(zsummary_df$Module) else "steelblue",
     pch = 19, cex = 1.5,
     xlab = "log10(Module size)",
     ylab = "Zsummary (preservation score)",
     main = "Module preservation: Drought → Waterlogging",
     ylim = c(min(zsummary_df$Zsummary, -2), max(zsummary_df$Zsummary, 15)))
abline(h = c(2, 10), lty = 2, col = c("blue","red"))
text(log10(zsummary_df$ModuleSize + 1), zsummary_df$Zsummary,
     labels = zsummary_df$Module, cex = 0.65, pos = 3)
text(par("usr")[1] + 0.05, c(2, 10), c("Moderate","Strong"),
     col = c("blue","red"), adj = 0, cex = 0.8)
dev.off()

write.table(zsummary_df,
            file.path(OUT_DIR, "module_preservation_D_to_WL.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ── 8b. Gene overlap between drought and WL modules ──────────────────────────
cat("\nGene overlap between drought and WL modules:\n")

mods_D   <- unique(res_D$modules[res_D$modules  != "grey"])
mods_WL  <- unique(res_WL$modules[res_WL$modules != "grey"])

overlap_mat <- matrix(0, nrow = length(mods_D), ncol = length(mods_WL),
                      dimnames = list(mods_D, mods_WL))
for (md in mods_D) {
  genes_md <- names(res_D$modules)[res_D$modules == md]
  for (mw in mods_WL) {
    genes_mw <- names(res_WL$modules)[res_WL$modules == mw]
    overlap_mat[md, mw] <- length(intersect(genes_md, genes_mw))
  }
  }
write.csv(overlap_mat,
          file.path(OUT_DIR, "module_overlap_D_vs_WL.csv"))

# ── 8c. Save cross-network comparison Excel ───────────────────────────────────
wb_cross <- createWorkbook()
addWorksheet(wb_cross, "Module_preservation")
writeData(wb_cross, "Module_preservation", zsummary_df)
addWorksheet(wb_cross, "Drought_modules")
writeData(wb_cross, "Drought_modules", res_D$mod_summary)
addWorksheet(wb_cross, "WL_modules")
writeData(wb_cross, "WL_modules", res_WL$mod_summary)
addWorksheet(wb_cross, "Drought_hubs")
writeData(wb_cross, "Drought_hubs", res_D$hub_df)
addWorksheet(wb_cross, "WL_hubs")
writeData(wb_cross, "WL_hubs", res_WL$hub_df)
saveWorkbook(wb_cross,
             file.path(OUT_DIR, "WGCNA_CrossNetwork_results.xlsx"),
             overwrite = TRUE)

# =============================================================================
# 9.  KEY FINDINGS SUMMARY
# =============================================================================

cat("\n##############################################################\n")
cat("## SUMMARY OF WGCNA RESULTS\n")
cat("##############################################################\n\n")

cat(sprintf("Drought network:\n"))
cat(sprintf("  Soft power β = %d\n", res_D$soft_pw))
cat(sprintf("  Modules: %d (+ grey)\n",
            length(unique(res_D$modules)) - 1))
d_trt_mods <- res_D$mod_summary$Module[
  res_D$mod_summary$P_Treatment < 0.05 & res_D$mod_summary$Module != "MEgrey"]
d_isl_mods <- res_D$mod_summary$Module[
  res_D$mod_summary$P_Island < 0.05 & res_D$mod_summary$Module != "MEgrey"]
d_nch_mods <- res_D$mod_summary$Module[
  res_D$mod_summary$P_Niche < 0.05 & res_D$mod_summary$Module != "MEgrey"]
cat(sprintf("  Treatment-correlated (p<0.05): %d modules\n", length(d_trt_mods)))
cat(sprintf("  Island-correlated (p<0.05):    %d modules\n", length(d_isl_mods)))
cat(sprintf("  Niche-correlated (p<0.05):     %d modules\n", length(d_nch_mods)))

cat(sprintf("\nWaterlogging network:\n"))
cat(sprintf("  Soft power β = %d\n", res_WL$soft_pw))
cat(sprintf("  Modules: %d (+ grey)\n",
            length(unique(res_WL$modules)) - 1))
wl_trt_mods <- res_WL$mod_summary$Module[
  res_WL$mod_summary$P_Treatment < 0.05 & res_WL$mod_summary$Module != "MEgrey"]
wl_isl_mods <- res_WL$mod_summary$Module[
  res_WL$mod_summary$P_Island < 0.05 & res_WL$mod_summary$Module != "MEgrey"]
wl_nch_mods <- res_WL$mod_summary$Module[
  res_WL$mod_summary$P_Niche < 0.05 & res_WL$mod_summary$Module != "MEgrey"]
cat(sprintf("  Treatment-correlated (p<0.05): %d modules\n", length(wl_trt_mods)))
cat(sprintf("  Island-correlated (p<0.05):    %d modules\n", length(wl_isl_mods)))
cat(sprintf("  Niche-correlated (p<0.05):     %d modules\n", length(wl_nch_mods)))

strongly_preserved <- zsummary_df$Module[
  !is.na(zsummary_df$Zsummary) &
  zsummary_df$Zsummary > 10 &
  !zsummary_df$Module %in% c("gold","grey")]
cat(sprintf("\nDrought modules strongly preserved in WL (Zsummary>10): %d\n",
            length(strongly_preserved)))
if (length(strongly_preserved) > 0)
  cat(sprintf("  %s\n", paste(strongly_preserved, collapse = ", ")))

# =============================================================================
# 10. FILE LISTING + SESSION INFO
# =============================================================================

cat("\n==========================================================\n")
cat("OUTPUT FILES\n")
cat("==========================================================\n")
for (f in sort(list.files(OUT_DIR)))
  cat(sprintf("  %s\n", f))

cat("\n")
sessionInfo()
cat(sprintf("\nDone. All outputs in: %s/\n", OUT_DIR))

