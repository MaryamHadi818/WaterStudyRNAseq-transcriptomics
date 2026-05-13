# =============================================================================
# WGCNA Hub Gene Extraction + Full Annotation
# Metrosideros WaterStudy
#
# This script:
#   1. Reads WGCNA_D_results.xlsx and WGCNA_WL_results.xlsx
#   2. Extracts top 10 hub genes per module (by kME = module membership)
#   3. Annotates with Description, GO terms, InterPro, KEGG from annotation file
#   4. Saves one Excel workbook per network with:
#        - Sheet per module (hub genes + full annotation)
#        - Summary sheet (all modules, top hub genes, module correlations)
#        - GO profile sheet (GO categories per module)
#
# Why this works when the original script failed:
#   signedKME() in R drops rownames when you subset a data.frame by character
#   vector, so names(sort(kme_vals)) returns NULL. The fix: use the
#   Gene_modules sheet which already has kME values stored with gene IDs.
#
# Author: Maryam Hadi
# =============================================================================

# =============================================================================
# 0.  SETTINGS
# =============================================================================

WGCNA_D_FILE    <- "WGCNA_WaterStudy/WGCNA_D_results.xlsx"
WGCNA_WL_FILE   <- "WGCNA_WaterStudy/WGCNA_WL_results.xlsx"
ANNOT_FILE      <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/cleanproannotation.xlsx"
OUT_DIR         <- "WGCNA_WaterStudy"

N_HUB           <- Inf    # top hub genes per module
MIN_KME         <- 0.60  # minimum kME to report as hub (connectivity filter)

# =============================================================================
# 1.  PACKAGES
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(tidyr)
})

dir.create(OUT_DIR, showWarnings = FALSE)

# =============================================================================
# 2.  LOAD ANNOTATION
# =============================================================================

cat("Loading annotation...\n")
annot <- as.data.frame(read_excel(ANNOT_FILE))

# Fix the unnamed first column (OmicsBox BLAST-hit boolean)
colnames(annot)[1] <- "BlastHit"
rownames(annot)    <- annot$SeqName

# Identify key annotation columns
# Adjust these names if your file uses different headers
col_desc  <- "Description"
col_go_id <- "GO IDs"
col_go_nm <- "GO Names"
col_ipr   <- "InterPro IDs"
col_ec    <- "Enzyme Codes"

cat(sprintf("  Annotation: %d genes\n", nrow(annot)))
cat(sprintf("  Columns: %s\n\n",
            paste(colnames(annot), collapse = ", ")))

# Helper: look up annotation for a vector of gene IDs
annotate_genes <- function(gene_ids) {
  out <- data.frame(
    Gene        = gene_ids,
    Description = as.character(annot[gene_ids, col_desc]),
    GO_IDs      = as.character(annot[gene_ids, col_go_id]),
    GO_Names    = as.character(annot[gene_ids, col_go_nm]),
    InterPro    = as.character(annot[gene_ids, col_ipr]),
    Enzyme_Codes= as.character(annot[gene_ids, col_ec]),
    stringsAsFactors = FALSE
  )
  # Replace NA strings
  out[out == "NA"] <- "-"
  out
}

# =============================================================================
# 3.  CORE EXTRACTION FUNCTION
# =============================================================================

extract_hub_genes <- function(wgcna_file, label) {

  cat(sprintf("Processing %s...\n", label))

  # Load WGCNA results
  gene_df  <- read_excel(wgcna_file, sheet = "Gene_modules")
  mod_summ <- read_excel(wgcna_file, sheet = "Module_summary")
  cor_df   <- read_excel(wgcna_file, sheet = "ModTrait_cor")
  pval_df  <- read_excel(wgcna_file, sheet = "ModTrait_pval")

  gene_df  <- as.data.frame(gene_df)
  mod_summ <- as.data.frame(mod_summ)
  cor_df   <- as.data.frame(cor_df)
  pval_df  <- as.data.frame(pval_df)

  # kME columns for modules (exclude trait kME columns)
  trait_kme_cols <- c("kME_Treatment","kME_Island","kME_Niche",
                      "kME_TaxonI","kME_TaxonG","kME_TaxonL","kME_TaxonT")
  kme_mod_cols   <- setdiff(colnames(gene_df)[startsWith(colnames(gene_df), "kME_")],
                            trait_kme_cols)

  cat(sprintf("  Modules found: %d\n", length(kme_mod_cols)))
  cat(sprintf("  Module kME columns: %s\n",
              paste(kme_mod_cols, collapse = ", ")))

  # Get unique non-grey modules
  modules <- sub("^kME_", "", kme_mod_cols)
  modules <- modules[modules != "grey"]

  # ── Per-module hub extraction ─────────────────────────────────────────────
  all_hubs    <- list()
  hub_summary <- list()

  for (mod in modules) {
    kme_col <- paste0("kME_", mod)
    if (!kme_col %in% colnames(gene_df)) {
      cat(sprintf("  WARNING: %s not found in Gene_modules — skipping\n", kme_col))
      next
    }

    # Genes in this module with non-NA kME
    mod_genes <- gene_df[gene_df$Module == mod & !is.na(gene_df[[kme_col]]),
                         c("Gene", kme_col)]
    colnames(mod_genes)[2] <- "kME"
    mod_genes <- mod_genes[order(-mod_genes$kME), ]

    # Apply minimum kME filter
    mod_genes_filtered <- mod_genes[mod_genes$kME >= MIN_KME, ]
    n_total  <- nrow(mod_genes)
    n_high   <- nrow(mod_genes_filtered)

    cat(sprintf("  Module %-15s  total=%4d  kME>=%.2f: %4d\n",
                mod, n_total, MIN_KME, n_high))

    # Top N hub genes
    top_n   <- min(N_HUB, nrow(mod_genes))
    top_hub <- mod_genes[seq_len(top_n), ]

    # Get module correlations from ModTrait
    me_name <- paste0("ME", mod)
    if (me_name %in% cor_df$Module) {
      cor_row  <- cor_df[cor_df$Module   == me_name, ]
      pval_row <- pval_df[pval_df$Module == me_name, ]
    } else {
      cor_row  <- data.frame(Treatment=NA, Island=NA, Niche=NA)
      pval_row <- data.frame(Treatment=NA, Island=NA, Niche=NA)
    }

    # Annotate hub genes
    ann    <- annotate_genes(top_hub$Gene)
    hub_df <- cbind(top_hub, ann[, -1])   # drop duplicate Gene column

    # Add module metadata
    hub_df$Module        <- mod
    hub_df$Module_size   <- n_total
    hub_df$Cor_Treatment <- round(as.numeric(cor_row$Treatment), 3)
    hub_df$Cor_Island    <- round(as.numeric(cor_row$Island),    3)
    hub_df$Cor_Niche     <- round(as.numeric(cor_row$Niche),     3)
    hub_df$P_Treatment   <- signif(as.numeric(pval_row$Treatment), 3)
    hub_df$P_Island      <- signif(as.numeric(pval_row$Island),    3)
    hub_df$P_Niche       <- signif(as.numeric(pval_row$Niche),     3)

    # Dominant signal classification
    cors  <- c(Treatment = as.numeric(cor_row$Treatment),
               Island    = as.numeric(cor_row$Island),
               Niche     = as.numeric(cor_row$Niche))
    pvals <- c(Treatment = as.numeric(pval_row$Treatment),
               Island    = as.numeric(pval_row$Island),
               Niche     = as.numeric(pval_row$Niche))
    sig_terms <- names(cors)[!is.na(pvals) & pvals < 0.05]
    if (length(sig_terms) > 0) {
      dom     <- sig_terms[which.max(abs(cors[sig_terms]))]
      dir_str <- ifelse(cors[dom] > 0, "positive", "negative")
      hub_df$Dominant_signal <- sprintf("%s (%s)", dom, dir_str)
    } else {
      hub_df$Dominant_signal <- "Not significant"
    }

    # Reorder columns for readability
    hub_df <- hub_df[, c("Module","Module_size","Dominant_signal",
                          "Cor_Treatment","P_Treatment",
                          "Cor_Island","P_Island",
                          "Cor_Niche","P_Niche",
                          "Gene","kME",
                          "Description","GO_IDs","GO_Names",
                          "InterPro","Enzyme_Codes")]

    all_hubs[[mod]]    <- hub_df
    hub_summary[[mod]] <- hub_df[1, ]   # top hub gene as summary
  }

  # ── GO profile: count annotated GO categories per module ──────────────────
  go_profile_list <- list()
  for (mod in modules) {
    kme_col   <- paste0("kME_", mod)
    if (!kme_col %in% colnames(gene_df)) next
    mod_genes_all <- gene_df[gene_df$Module == mod & !is.na(gene_df[[kme_col]]), "Gene"]
    ann_all       <- annotate_genes(mod_genes_all)
    n_total       <- length(mod_genes_all)

    # Count genes with GO annotation
    has_go <- sum(ann_all$GO_Names != "-" & !is.na(ann_all$GO_Names))

    # Keyword-based functional buckets (on GO names)
    go_text <- tolower(paste(ann_all$GO_Names, collapse = " "))
    desc_text <- tolower(paste(ann_all$Description, collapse = " "))
    combined  <- paste(go_text, desc_text)

    bucket_counts <- sapply(list(
      Photosynthesis          = "photosyn|thylakoid|chlorophyll|calvin|light.harv",
      Cell_wall               = "cell wall|cellulose|xyloglucan|pectin|lignin|laccase",
      Transport               = "transport|channel|aquaporin|carrier|permease",
      Hormone_signaling       = "abscisic|jasmon|ethylene|auxin|brassinost|gibberell",
      Transcription_factor    = "transcription factor|\\bnac\\b|\\bmyb\\b|\\bwrky\\b|\\bbzip\\b|\\berf\\b|zinc finger",
      Kinase_signaling        = "kinase|phosphatase|receptor.like",
      Secondary_metabolism    = "flavon|phenylprop|terpen|carotenoid|glucosyltrans|cyp[0-9]",
      Stress_defense          = "heat shock|chaperon|dehydrin|disease resist|pathogen|defense",
      Lipid_fatty_acid        = "lipid|fatty acid|acyl|phospholip|desaturase|lipoxygenase",
      Proteolysis_ubiquitin   = "protease|ubiquit|f.box|ring finger|proteasom",
      Ribosome_translation    = "ribosom|translation|\\beif\\b",
      RNA_splicing            = "splic|spliceosome|rna process",
      Autophagy_vesicle       = "autophag|vesicle|golgi|endosom",
      Redox_ROS               = "peroxidas|superoxide|glutathione|thioredoxin|metallothionein",
      Carbohydrate_sugar      = "sucrose|starch|trehalos|hexokin|glycolys",
      Cytoskeleton            = "actin|tubuli|kinesin|myosin|microtub"
    ), function(pat) sum(grepl(pat, combined)))

    go_profile_list[[mod]] <- data.frame(
      Module            = mod,
      Module_size       = n_total,
      Genes_with_GO     = has_go,
      Pct_with_GO       = round(has_go/n_total*100, 1),
      as.data.frame(t(bucket_counts)),
      stringsAsFactors  = FALSE
    )
  }
  go_profile <- do.call(rbind, go_profile_list)
  rownames(go_profile) <- NULL

  # ── Build Excel workbook ───────────────────────────────────────────────────
  wb <- createWorkbook()

  # Style helpers
  hdr_style <- createStyle(fontColour = "#FFFFFF", fgFill = "#1F3864",
                            textDecoration = "Bold", halign = "CENTER",
                            border = "Bottom", borderColour = "#FFFFFF")
  alt_style  <- createStyle(fgFill = "#EBF3FB")
  bold_style <- createStyle(textDecoration = "Bold")
  pct_style  <- createStyle(numFmt = "0.000")

  # ── Sheet 1: Hub gene summary (all modules in one sheet) ──────────────────
  addWorksheet(wb, "Hub_summary")
  summary_combined <- do.call(rbind, hub_summary)
  rownames(summary_combined) <- NULL
  writeData(wb, "Hub_summary", summary_combined, headerStyle = hdr_style)
  addStyle(wb, "Hub_summary", hdr_style, rows = 1,
           cols = 1:ncol(summary_combined), gridExpand = TRUE)
  setColWidths(wb, "Hub_summary",
               cols = 1:ncol(summary_combined), widths = "auto")

  # ── Sheet 2: GO functional profile ────────────────────────────────────────
  addWorksheet(wb, "GO_profile")
  writeData(wb, "GO_profile", go_profile, headerStyle = hdr_style)
  addStyle(wb, "GO_profile", hdr_style, rows = 1,
           cols = 1:ncol(go_profile), gridExpand = TRUE)
  setColWidths(wb, "GO_profile",
               cols = 1:ncol(go_profile), widths = "auto")

  # ── One sheet per module (full hub annotation) ────────────────────────────
  for (mod in modules) {
    if (!mod %in% names(all_hubs)) next
    hub_data <- all_hubs[[mod]]

    # Sheet name: module name (max 31 chars for Excel)
    sn <- substr(mod, 1, 31)
    addWorksheet(wb, sn, tabColour = mod)   # colour-coded tabs!
    writeData(wb, sn, hub_data, headerStyle = hdr_style)
    addStyle(wb, sn, hdr_style, rows = 1,
             cols = 1:ncol(hub_data), gridExpand = TRUE)

    # Alternating row colours
    if (nrow(hub_data) >= 2) {
      alt_rows <- seq(3, nrow(hub_data) + 1, by = 2)
      if (length(alt_rows) > 0)
        addStyle(wb, sn, alt_style, rows = alt_rows,
                 cols = 1:ncol(hub_data), gridExpand = TRUE)
    }

    # Bold the kME column
    kme_col_idx <- which(colnames(hub_data) == "kME")
    if (length(kme_col_idx) > 0)
      addStyle(wb, sn, bold_style,
               rows = 2:(nrow(hub_data) + 1),
               cols = kme_col_idx, gridExpand = TRUE)

    setColWidths(wb, sn, cols = 1:ncol(hub_data), widths = "auto")

    # Freeze top row
    freezePane(wb, sn, firstRow = TRUE)
  }

  # ── Sheet: Full gene list per module (all genes, not just top 10) ─────────
  addWorksheet(wb, "All_genes_annotated")
  all_gene_rows <- list()
  for (mod in modules) {
    kme_col <- paste0("kME_", mod)
    if (!kme_col %in% colnames(gene_df)) next
    mod_all <- gene_df[gene_df$Module == mod & !is.na(gene_df[[kme_col]]),
                       c("Gene", kme_col)]
    colnames(mod_all)[2] <- "kME"
    mod_all <- mod_all[order(-mod_all$kME), ]
    ann_all <- annotate_genes(mod_all$Gene)
    mod_all <- cbind(data.frame(Module = mod, stringsAsFactors=FALSE),
                     mod_all, ann_all[,-1])
    all_gene_rows[[mod]] <- mod_all
  }
  all_genes_df <- do.call(rbind, all_gene_rows)
  rownames(all_genes_df) <- NULL
  writeData(wb, "All_genes_annotated", all_genes_df, headerStyle = hdr_style)
  addStyle(wb, "All_genes_annotated", hdr_style, rows = 1,
           cols = 1:ncol(all_genes_df), gridExpand = TRUE)
  setColWidths(wb, "All_genes_annotated",
               cols = 1:ncol(all_genes_df), widths = "auto")
  freezePane(wb, "All_genes_annotated", firstRow = TRUE)

  # ── Save ──────────────────────────────────────────────────────────────────
  pfx      <- ifelse(grepl("_D_", wgcna_file), "D", "WL")
  out_path <- file.path(OUT_DIR,
                        sprintf("WGCNA_%s_hub_genes_annotated.xlsx", pfx))
  saveWorkbook(wb, out_path, overwrite = TRUE)
  cat(sprintf("  Saved: %s\n", out_path))
  cat(sprintf("  Sheets: Hub_summary | GO_profile | %s | All_genes_annotated\n\n",
              paste(modules, collapse=" | ")))

  invisible(list(hubs = all_hubs, go_profile = go_profile,
                 all_genes = all_genes_df))
}

# =============================================================================
# 4.  RUN FOR DROUGHT AND WATERLOGGING
# =============================================================================

res_hub_D  <- extract_hub_genes(WGCNA_D_FILE,  "Drought")
res_hub_WL <- extract_hub_genes(WGCNA_WL_FILE, "Waterlogging")

# =============================================================================
# 5.  CROSS-NETWORK HUB COMPARISON
# =============================================================================

cat("Building cross-network hub comparison...\n")

d_hubs  <- res_hub_D$hubs
wl_hubs <- res_hub_WL$hubs

# Find modules present in both networks and compare top hub genes
common_mods <- intersect(names(d_hubs), names(wl_hubs))
cat(sprintf("  Modules in both networks: %s\n",
            paste(common_mods, collapse=", ")))

cross_rows <- list()
for (mod in names(d_hubs)) {
  top_d  <- d_hubs[[mod]]$Gene[1]
  top_wl <- if (mod %in% names(wl_hubs)) wl_hubs[[mod]]$Gene[1] else NA
  cross_rows[[mod]] <- data.frame(
    Module         = mod,
    D_top_hub      = top_d,
    D_desc         = d_hubs[[mod]]$Description[1],
    D_kME          = d_hubs[[mod]]$kME[1],
    D_Cor_Island   = d_hubs[[mod]]$Cor_Island[1],
    D_Cor_Trt      = d_hubs[[mod]]$Cor_Treatment[1],
    D_Dominant     = d_hubs[[mod]]$Dominant_signal[1],
    WL_top_hub     = top_wl,
    WL_desc        = if (mod %in% names(wl_hubs)) wl_hubs[[mod]]$Description[1] else "-",
    WL_kME         = if (mod %in% names(wl_hubs)) wl_hubs[[mod]]$kME[1] else NA,
    WL_Cor_Island  = if (mod %in% names(wl_hubs)) wl_hubs[[mod]]$Cor_Island[1] else NA,
    WL_Cor_Trt     = if (mod %in% names(wl_hubs)) wl_hubs[[mod]]$Cor_Treatment[1] else NA,
    WL_Dominant    = if (mod %in% names(wl_hubs)) wl_hubs[[mod]]$Dominant_signal[1] else "-",
    Same_top_hub   = !is.na(top_wl) && top_d == top_wl,
    stringsAsFactors = FALSE
  )
}
cross_df <- do.call(rbind, cross_rows)
rownames(cross_df) <- NULL

cat("\n  TOP HUB GENE COMPARISON (Drought vs WL):\n")
cat(sprintf("  %-12s  %-20s  %-20s  %s\n",
            "Module","D top hub","WL top hub","Same?"))
cat(paste(rep("-",75), collapse=""), "\n")
for (i in seq_len(nrow(cross_df))) {
  r <- cross_df[i,]
  cat(sprintf("  %-12s  %-20s  %-20s  %s\n",
              r$Module,
              substr(r$D_desc,1,20),
              substr(r$WL_desc,1,20),
              ifelse(isTRUE(r$Same_top_hub), "YES", "")))
}

# Save cross comparison
wb_cross <- createWorkbook()
hdr <- createStyle(fontColour="#FFFFFF", fgFill="#1F3864",
                   textDecoration="Bold")
addWorksheet(wb_cross, "Cross_network_comparison")
writeData(wb_cross, "Cross_network_comparison", cross_df)
addStyle(wb_cross, "Cross_network_comparison", hdr,
         rows=1, cols=1:ncol(cross_df), gridExpand=TRUE)
setColWidths(wb_cross, "Cross_network_comparison",
             cols=1:ncol(cross_df), widths="auto")

# GO profiles side by side
go_d  <- res_hub_D$go_profile;  go_d$Network  <- "Drought"
go_wl <- res_hub_WL$go_profile; go_wl$Network <- "WL"
go_combined <- rbind(go_d, go_wl)
addWorksheet(wb_cross, "GO_profiles_both")
writeData(wb_cross, "GO_profiles_both", go_combined)

out_cross <- file.path(OUT_DIR, "WGCNA_hub_cross_network.xlsx")
saveWorkbook(wb_cross, out_cross, overwrite=TRUE)
cat(sprintf("\nCross-network comparison saved: %s\n", out_cross))

# =============================================================================
# 6.  CONSOLE SUMMARY
# =============================================================================

cat("\n============================================================\n")
cat("HUB GENE SUMMARY — DROUGHT NETWORK\n")
cat("============================================================\n")
for (mod in names(d_hubs)) {
  h <- d_hubs[[mod]]
  cat(sprintf("\n  %s module (n=%d, %s)\n",
              toupper(mod), h$Module_size[1], h$Dominant_signal[1]))
  cat(sprintf("    Isl r=%+.2f  Trt r=%+.2f  Niche r=%+.2f\n",
              h$Cor_Island[1], h$Cor_Treatment[1], h$Cor_Niche[1]))
  cat("    Top hub genes:\n")
  for (i in seq_len(nrow(h)))
    cat(sprintf("      [%2d] kME=%.3f  %-45s  %s\n",
                i, h$kME[i],
                substr(h$Gene[i], 1, 45),
                substr(h$Description[i], 1, 55)))
}

cat("\n============================================================\n")
cat("HUB GENE SUMMARY — WATERLOGGING NETWORK\n")
cat("============================================================\n")
for (mod in names(wl_hubs)) {
  h <- wl_hubs[[mod]]
  cat(sprintf("\n  %s module (n=%d, %s)\n",
              toupper(mod), h$Module_size[1], h$Dominant_signal[1]))
  cat(sprintf("    Isl r=%+.2f  Trt r=%+.2f  Niche r=%+.2f\n",
              h$Cor_Island[1], h$Cor_Treatment[1], h$Cor_Niche[1]))
  cat("    Top hub genes:\n")
  for (i in seq_len(nrow(h)))
    cat(sprintf("      [%2d] kME=%.3f  %-45s  %s\n",
                i, h$kME[i],
                substr(h$Gene[i], 1, 45),
                substr(h$Description[i], 1, 55)))
}

cat("\n============================================================\n")
cat("OUTPUT FILES\n")
cat("============================================================\n")
cat(sprintf("  WGCNA_D_hub_genes_annotated.xlsx\n"))
cat(sprintf("  WGCNA_WL_hub_genes_annotated.xlsx\n"))
cat(sprintf("  WGCNA_hub_cross_network.xlsx\n"))
cat("\nSheets in each annotated file:\n")
cat("  Hub_summary         — top hub gene per module, all correlations\n")
cat("  GO_profile          — functional category counts per module\n")
cat("  <module>            — one tab per module (coloured), full hub annotation\n")
cat("  All_genes_annotated — all 5000 genes with module + full annotation\n")
cat("\nDone.\n")
