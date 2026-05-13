# =============================================================================
# Per-Module Gene Network Visualization — Metrosideros WaterStudy WGCNA
#
# Extracts the TOM (Topological Overlap Matrix) from WGCNA and builds
# publication-quality network plots for every module using igraph.
#
# Output per module:
#   - PDF network plot (hub genes labelled, edge weight = TOM)
#   - TSV edge list (gene1, gene2, weight) for Cytoscape import
#   - TSV node list (gene, kME, description) for Cytoscape import
#
# Two ways to run:
#   A. RE-RUN WGCNA saving the TOM (recommended — most accurate)
#   B. RECONSTRUCT TOM from saved expression data (faster if WGCNA already done)
#
# Author: Maryam Hadi
# =============================================================================

# =============================================================================
# 0.  SETTINGS
# =============================================================================

# Path to WGCNA results Excel (from your existing run)
WGCNA_D_FILE  <- "WGCNA_WaterStudy/WGCNA_D_results.xlsx"
WGCNA_WL_FILE <- "WGCNA_WaterStudy/WGCNA_WL_results.xlsx"

# Count matrices and metadata (same as WGCNA main script)
COUNT_D    <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/DvsC.L/DvsC.L.normalized_counts.txt"
COUNT_WL   <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/WLvsC.T/WLvsC.T.normalized_counts.txt"
META_D     <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/DvsC.removedflaggedS.xlsx"
META_WL    <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/WlvsC.removedflaggedS3.txt"
ANNOT_FILE <- "/Users/maryam/Downloads/Waterstudy/withoutoutliers/cleanproannotation.xlsx"

OUT_DIR    <- "WGCNA_WaterStudy/Networks"

# Network parameters
N_GENES     <- 5000      # must match your WGCNA run
SOFT_POWER_D  <- 11      # from your WGCNA output
SOFT_POWER_WL <- 9       # update after running WL WGCNA — check soft power plot

# Per-module network parameters
TOP_HUB_N     <- 30      # max genes to show per module (top by kME)
TOM_THRESHOLD <- 0.05    # minimum TOM to draw an edge (increase to reduce clutter)
LABEL_TOP_N   <- 10      # label only the top N hub genes by name

# =============================================================================
# 1.  PACKAGES
# =============================================================================

# Install if needed:
# install.packages(c("igraph", "ggraph", "tidygraph", "openxlsx",
#                    "readxl", "dplyr", "RColorBrewer", "ggplot2"))
# BiocManager::install(c("WGCNA", "BiocParallel"))

suppressPackageStartupMessages({
  library(WGCNA)
  library(igraph)
  library(ggraph)
  library(tidygraph)
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(ggplot2)
  library(RColorBrewer)
})

options(stringsAsFactors = FALSE)
allowWGCNAThreads(4)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 2.  LOAD ANNOTATION
# =============================================================================

cat("Loading annotation...\n")
annot           <- as.data.frame(read_excel(ANNOT_FILE))
colnames(annot)[1] <- "BlastHit"
rownames(annot) <- annot$SeqName

get_desc <- function(ids, n = 50) {
  x <- annot[ids, "Description"]
  x[is.na(x)] <- "-"
  # Shorten for network labels
  x <- substr(as.character(x), 1, n)
  # Clean up common verbose prefixes
  x <- gsub("^Probable |^Putative |^Uncharacterized protein|^hypothetical protein", "", x, ignore.case = TRUE)
  trimws(x)
}

# short label for network nodes (gene name or short description)
get_label <- function(ids) {
  desc <- get_desc(ids, n = 30)
  # If description is "-" or empty, use gene ID
  label <- ifelse(desc == "-" | desc == "", ids, desc)
  label
}

# =============================================================================
# 3.  CORE FUNCTION: prepare_expression()
# =============================================================================

prepare_expression <- function(count_file, meta_file, is_excel_meta = TRUE,
                                trt_level = "D", n_genes = N_GENES) {
  counts_raw <- read.table(count_file, sep = "\t", header = TRUE,
                           row.names = 1, check.names = FALSE)
  meta <- if (is_excel_meta) as.data.frame(read_excel(meta_file)) else
                             read.table(meta_file, sep = "\t", header = TRUE,
                                        stringsAsFactors = FALSE)
  rownames(meta) <- meta$SampleID
  keep       <- meta$SampleID
  counts_sub <- counts_raw[, keep]
  nonzero    <- colSums(counts_sub) > 0
  counts_sub <- counts_sub[, nonzero]
  expr_log   <- log2(counts_sub + 1)
  row_mad    <- apply(expr_log, 1, function(x) median(abs(x - median(x))))
  keep_genes <- names(sort(row_mad, decreasing = TRUE)[seq_len(n_genes)])
  expr_filt  <- t(expr_log[keep_genes, ])
  gsg        <- goodSamplesGenes(expr_filt, verbose = 0)
  if (!gsg$allOK) expr_filt <- expr_filt[gsg$goodSamples, gsg$goodGenes]
  cat(sprintf("  Expression matrix: %d genes x %d samples\n",
              ncol(expr_filt), nrow(expr_filt)))
  expr_filt
}

# =============================================================================
# 4.  CORE FUNCTION: build_networks()
# =============================================================================

build_networks <- function(expr_filt, wgcna_file, soft_pw, analysis_label, pfx) {

  cat(sprintf("\n=== Building networks: %s ===\n", analysis_label))

  # ── 4a. Load module assignments from existing WGCNA run ───────────────────
  gene_df  <- as.data.frame(read_excel(wgcna_file, sheet = "Gene_modules"))
  hub_summ <- as.data.frame(read_excel(wgcna_file, sheet = "Hub_genes"))
  mod_summ <- as.data.frame(read_excel(wgcna_file, sheet = "Module_summary"))

  # Get kME columns
  kme_cols <- grep("^kME_", colnames(gene_df), value = TRUE)
  kme_cols <- setdiff(kme_cols,
                      c("kME_Treatment","kME_Island","kME_Niche",
                        "kME_TaxonI","kME_TaxonG","kME_TaxonL","kME_TaxonT"))
  modules  <- sub("^kME_", "", kme_cols)
  modules  <- modules[modules != "grey"]

  cat(sprintf("  Modules to network: %s\n", paste(modules, collapse = ", ")))

  # ── 4b. Recompute TOM from expression data ────────────────────────────────
  # TOM is not saved by default in blockwiseModules — recompute from adjacency
  cat("  Computing adjacency matrix...\n")

  # Only use genes that are in non-grey modules
  nonGrey_genes <- gene_df$Gene[gene_df$Module != "grey"]
  nonGrey_genes <- intersect(nonGrey_genes, colnames(expr_filt))

  expr_mod <- expr_filt[, nonGrey_genes]

  cat("  Computing TOM (this takes 2-5 minutes)...\n")
  t0  <- proc.time()
  adj <- adjacency(expr_mod, power = soft_pw, type = "signed")
  TOM <- TOMsimilarity(adj, TOMType = "signed")
  rownames(TOM) <- colnames(TOM) <- nonGrey_genes
  cat(sprintf("  TOM computed in %.0fs\n", (proc.time()-t0)["elapsed"]))

  # ── 4c. Per-module network ────────────────────────────────────────────────
  all_edges <- list()
  all_nodes <- list()

  for (mod in modules) {

    kme_col   <- paste0("kME_", mod)
    if (!kme_col %in% colnames(gene_df)) next

    # Top genes by kME
    mod_genes_df <- gene_df[gene_df$Module == mod & !is.na(gene_df[[kme_col]]), ]
    mod_genes_df <- mod_genes_df[order(-mod_genes_df[[kme_col]]), ]
    top_genes    <- mod_genes_df$Gene[seq_len(min(TOP_HUB_N, nrow(mod_genes_df)))]
    top_genes    <- intersect(top_genes, nonGrey_genes)

    if (length(top_genes) < 3) {
      cat(sprintf("  Module %-12s: skipped (only %d genes in TOM)\n",
                  mod, length(top_genes)))
      next
    }

    # Extract TOM submatrix
    tom_sub <- TOM[top_genes, top_genes]

    # Build igraph from TOM
    g <- graph_from_adjacency_matrix(
      tom_sub,
      mode    = "undirected",
      weighted = TRUE,
      diag    = FALSE
    )

    # Remove weak edges
    g <- delete_edges(g, which(E(g)$weight < TOM_THRESHOLD))

    # Remove isolated nodes
    g <- delete_vertices(g, which(degree(g) == 0))

    n_nodes <- vcount(g)
    n_edges <- ecount(g)

    if (n_nodes < 3) {
      cat(sprintf("  Module %-12s: skipped after threshold (only %d nodes)\n",
                  mod, n_nodes))
      next
    }

    cat(sprintf("  Module %-12s: %d nodes, %d edges (TOM>%.3f)\n",
                mod, n_nodes, n_edges, TOM_THRESHOLD))

    # Node attributes
    gene_names <- V(g)$name
    kme_vals   <- mod_genes_df[[kme_col]][match(gene_names, mod_genes_df$Gene)]
    kme_vals   <- ifelse(is.na(kme_vals), 0.5, kme_vals)
    desc_vals  <- get_desc(gene_names)
    label_vals <- get_label(gene_names)

    V(g)$kME         <- kme_vals
    V(g)$description <- desc_vals
    V(g)$label       <- label_vals
    V(g)$module      <- mod

    # Module correlations for title
    me_name <- paste0("ME", mod)
    mod_row <- mod_summ[mod_summ$Module == me_name, ]
    isl_r   <- if (nrow(mod_row) > 0) round(mod_row$Cor_Island[1], 2) else NA
    trt_r   <- if (nrow(mod_row) > 0) round(mod_row$Cor_Treatment[1], 2) else NA
    nch_r   <- if (nrow(mod_row) > 0) round(mod_row$Cor_Niche[1], 2) else NA

    # ── PLOT ────────────────────────────────────────────────────────────────
    g_tidy <- as_tbl_graph(g)

    # Module colour
    wgcna_colors <- c(
      "turquoise"   = "#00CED1",
      "blue"        = "#0000FF",
      "brown"       = "#8B4513",
      "yellow"      = "#FFFF00",
      "green"       = "#00FF00",
      "red"         = "#FF0000",
      "black"       = "#000000",
      "pink"        = "#FF69B4",
      "magenta"     = "#FF00FF",
      "purple"      = "#9400D3",
      "greenyellow" = "#ADFF2F",
      "tan"         = "#D2B48C",
      "salmon"      = "#FA8072",
      "cyan"        = "#00FFFF",
      "midnightblue"= "#191970",
      "lightcyan"   = "#E0FFFF",
      "grey60"      = "#999999",
      "lightgreen"  = "#90EE90",
      "lightyellow" = "#FFFFE0",
      "royalblue"   = "#4169E1",
      "darkred"     = "#8B0000",
      "darkgreen"   = "#006400",
      "darkturquoise"= "#00CED1",
      "darkgrey"    = "#A9A9A9",
      "orange"      = "#FFA500",
      "darkorange"  = "#FF8C00",
      "white"       = "#FFFFFF",
      "skyblue"     = "#87CEEB",
      "saddlebrown" = "#8B4513",
      "steelblue"   = "#4682B4",
      "paleturquoise"= "#AFEEEE",
      "violet"      = "#EE82EE",
      "orangered"   = "#FF4500",
      "darkolivegreen"="#556B2F",
      "sienna3"     = "#CD6839",
      "plum1"       = "#FFBBFF",
      "grey"        = "#BEBEBE"
    )
    
    mod_col <- if (mod %in% names(wgcna_colors)) {
      unname(wgcna_colors[[mod]])
    } else {
      # Fallback: try R's built-in color name system
      tryCatch(
        paste0("#", paste(as.hexmode(col2rgb(mod)), collapse="")),
        error = function(e) "#888888"
      )
    }
    

    # Label only top LABEL_TOP_N genes
    top_label_genes <- mod_genes_df$Gene[seq_len(min(LABEL_TOP_N, nrow(mod_genes_df)))]

    p_net <- ggraph(g_tidy, layout = "fr") +     # Fruchterman-Reingold layout
      geom_edge_link(
        aes(alpha = weight, width = weight),
        colour = mod_col,
        show.legend = FALSE
      ) +
      scale_edge_alpha(range = c(0.1, 0.7)) +
      scale_edge_width(range = c(0.2, 1.5)) +
      geom_node_point(
        aes(size = kME, colour = kME),
        show.legend = TRUE
      ) +
      scale_colour_gradient(
        low  = "grey80",
        high = mod_col,
        name = "kME",
        limits = c(0.5, 1.0)
      ) +
      scale_size_continuous(
        range = c(2, 8),
        name  = "kME",
        guide = "none"
      ) +
      geom_node_label(
        aes(label = ifelse(name %in% top_label_genes, label, "")),
        size          = 2.5,
        colour        = "black",
        fill          = "white",
        alpha         = 0.85,
        label.padding = unit(0.15, "lines"),
        label.size    = 0.2,
        repel         = TRUE,
        max.overlaps  = 20
      ) +
      labs(
        title    = sprintf("%s module — %s  (n=%d genes shown)",
                           toupper(mod), analysis_label, n_nodes),
        subtitle = sprintf("Isl r=%+.2f  |  Trt r=%+.2f  |  Niche r=%+.2f  |  edges: TOM>%.3f",
                           isl_r, trt_r, nch_r, TOM_THRESHOLD),
        caption  = sprintf("Node size/colour = kME (module membership).  Edge width/opacity = TOM (topological overlap).  Top %d hub genes labelled.",
                           LABEL_TOP_N)
      ) +
      theme_graph(
        base_family = "sans",
        background  = "white"
      ) +
      theme(
        plot.title    = element_text(size = 14, face = "bold", colour = "grey10"),
        plot.subtitle = element_text(size = 10, colour = "grey30"),
        plot.caption  = element_text(size = 8,  colour = "grey50"),
        legend.position = "right"
      )

    pdf_path <- file.path(OUT_DIR,
                          sprintf("Network_%s_%s.pdf", toupper(mod), pfx))
    pdf(pdf_path, width = 12, height = 9)
    print(p_net)
    dev.off()
    cat(sprintf("    Saved: %s\n", pdf_path))

    # ── EXPORT edge and node lists for Cytoscape ─────────────────────────────
    # Edge list
    el <- as.data.frame(get.edgelist(g))
    colnames(el) <- c("Gene1", "Gene2")
    el$Weight     <- E(g)$weight
    el$Module     <- mod
    el$Analysis   <- analysis_label

    # Node list
    nl <- data.frame(
      Gene        = V(g)$name,
      kME         = round(V(g)$kME, 4),
      Module      = mod,
      Analysis    = analysis_label,
      Description = V(g)$description,
      stringsAsFactors = FALSE
    )

    # Save per-module TSVs
    write.table(el, file.path(OUT_DIR, sprintf("Edges_%s_%s.tsv", toupper(mod), pfx)),
                sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(nl, file.path(OUT_DIR, sprintf("Nodes_%s_%s.tsv", toupper(mod), pfx)),
                sep = "\t", quote = FALSE, row.names = FALSE)

    all_edges[[mod]] <- el
    all_nodes[[mod]] <- nl
  }

  # ── 4d. Save combined Cytoscape files ────────────────────────────────────
  if (length(all_edges) > 0) {
    combined_edges <- do.call(rbind, all_edges)
    combined_nodes <- do.call(rbind, all_nodes)

    write.table(combined_edges,
                file.path(OUT_DIR, sprintf("All_edges_%s.tsv", pfx)),
                sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(combined_nodes,
                file.path(OUT_DIR, sprintf("All_nodes_%s.tsv", pfx)),
                sep = "\t", quote = FALSE, row.names = FALSE)

    cat(sprintf("\n  Combined edge list: %d edges across %d modules\n",
                nrow(combined_edges), length(all_edges)))
    cat(sprintf("  Combined node list: %d genes across %d modules\n",
                nrow(combined_nodes), length(all_nodes)))
    cat(sprintf("  Saved to: %s/\n", OUT_DIR))
  }

  invisible(list(TOM = TOM, edges = all_edges, nodes = all_nodes))
}

# =============================================================================
# 5.  RUN DROUGHT
# =============================================================================

cat("\n### DROUGHT NETWORK ###\n")
expr_D <- prepare_expression(
  count_file    = COUNT_D,
  meta_file     = META_D,
  is_excel_meta = TRUE,
  trt_level     = "D"
)

res_net_D <- build_networks(
  expr_filt     = expr_D,
  wgcna_file    = WGCNA_D_FILE,
  soft_pw       = SOFT_POWER_D,
  analysis_label= "Drought",
  pfx           = "D"
)

# =============================================================================
# 6.  RUN WATERLOGGING
# =============================================================================

cat("\n### WATERLOGGING NETWORK ###\n")
expr_WL <- prepare_expression(
  count_file    = COUNT_WL,
  meta_file     = META_WL,
  is_excel_meta = FALSE,
  trt_level     = "WL"
)

res_net_WL <- build_networks(
  expr_filt     = expr_WL,
  wgcna_file    = WGCNA_WL_FILE,
  soft_pw       = SOFT_POWER_WL,
  analysis_label= "Waterlogging",
  pfx           = "WL"
)

# =============================================================================
# 7.  COMBINED ISLAND MODULE COMPARISON PLOT
# =============================================================================
# Side-by-side network of drought GREEN (Oahu-high) vs WL RED (Oahu-high)
# to visually demonstrate shared hub gene identity

cat("\n### Building cross-stress island module comparison ###\n")

# This plot requires both TOM matrices to be available
make_comparison_plot <- function(res_D, res_WL, gene_df_D, gene_df_WL) {

  # Find shared genes between drought green and WL red top hubs
  d_green  <- gene_df_D[gene_df_D$Module == "green", ]
  d_green  <- d_green[order(-d_green$kME_green), ]
  top_d    <- d_green$Gene[seq_len(min(20, nrow(d_green)))]

  wl_red   <- gene_df_WL[gene_df_WL$Module == "red", ]
  if ("kME_red" %in% colnames(wl_red)) {
    wl_red <- wl_red[order(-wl_red$kME_red), ]
    top_wl <- wl_red$Gene[seq_len(min(20, nrow(wl_red)))]
  } else {
    cat("  kME_red column not found — skipping comparison plot\n")
    return(invisible(NULL))
  }

  shared <- intersect(top_d, top_wl)
  cat(sprintf("  Shared top-20 hub genes between drought GREEN and WL RED: %d\n",
              length(shared)))

  if (length(shared) < 3) {
    cat("  Fewer than 3 shared genes — skipping comparison plot\n")
    return(invisible(NULL))
  }

  # Extract submatrices
  shared_in_D  <- intersect(shared, rownames(res_D$TOM))
  shared_in_WL <- intersect(shared, rownames(res_WL$TOM))
  shared_both  <- intersect(shared_in_D, shared_in_WL)

  if (length(shared_both) < 3) return(invisible(NULL))

  tom_d  <- res_D$TOM[shared_both, shared_both]
  tom_wl <- res_WL$TOM[shared_both, shared_both]

  make_g <- function(tom, threshold = 0.02) {
    g <- graph_from_adjacency_matrix(tom, mode = "undirected",
                                     weighted = TRUE, diag = FALSE)
    delete_edges(g, which(E(g)$weight < threshold))
  }

  g_d  <- make_g(tom_d)
  g_wl <- make_g(tom_wl)

  V(g_d)$label  <- get_label(V(g_d)$name)
  V(g_wl)$label <- get_label(V(g_wl)$name)

  layout_fixed <- layout_with_fr(g_d)  # same layout for both

  pdf(file.path(OUT_DIR, "Network_comparison_island_DroughtGreen_vs_WLRed.pdf"),
      width = 16, height = 8)
  par(mfrow = c(1, 2))

  plot(g_d,
       layout       = layout_fixed,
       vertex.label = V(g_d)$label,
       vertex.label.cex = 0.65,
       vertex.label.color = "black",
       vertex.color = "#27AE60",
       vertex.size  = 12,
       edge.width   = E(g_d)$weight * 10,
       edge.color   = adjustcolor("#27AE60", alpha.f = 0.5),
       main         = "Drought GREEN module (Oahu-high, Island r=−0.97)\nTop 20 hub genes",
       margin       = 0)

  plot(g_wl,
       layout       = layout_fixed,
       vertex.label = V(g_wl)$label,
       vertex.label.cex = 0.65,
       vertex.label.color = "black",
       vertex.color = "#C0392B",
       vertex.size  = 12,
       edge.width   = E(g_wl)$weight * 10,
       edge.color   = adjustcolor("#C0392B", alpha.f = 0.5),
       main         = "WL RED module (Oahu-high, Island r=−0.965)\nSame hub genes — same layout",
       margin       = 0)

  mtext("Same node positions — same genes — under drought and waterlogging",
        side = 1, line = -1, outer = TRUE, cex = 1.1, col = "grey30")
  dev.off()

  cat(sprintf("  Comparison plot saved: Network_comparison_island_DroughtGreen_vs_WLRed.pdf\n"))
}

gene_df_D  <- as.data.frame(read_excel(WGCNA_D_FILE,  sheet = "Gene_modules"))
gene_df_WL <- as.data.frame(read_excel(WGCNA_WL_FILE, sheet = "Gene_modules"))
make_comparison_plot(res_net_D, res_net_WL, gene_df_D, gene_df_WL)

# =============================================================================
# 8.  HOW TO IMPORT INTO CYTOSCAPE
# =============================================================================

cat("\n=================================================================\n")
cat("CYTOSCAPE IMPORT INSTRUCTIONS\n")
cat("=================================================================\n")
cat("The TSV files in", OUT_DIR, "can be imported into Cytoscape:\n\n")
cat("1. Open Cytoscape\n")
cat("2. File → Import → Network from File → select All_edges_D.tsv\n")
cat("   - Column 1 (Gene1) = Source node\n")
cat("   - Column 2 (Gene2) = Target node\n")
cat("   - Column 3 (Weight) = Edge attribute\n")
cat("3. File → Import → Table from File → select All_nodes_D.tsv\n")
cat("   - Import as Node Table\n")
cat("   - Map kME to node size/colour\n")
cat("4. Apply a layout: Layout → Prefuse Force Directed → weight=Weight\n")
cat("5. Filter by module: Apps → Filter → Column Filter → Module == green\n\n")
cat("For per-module networks: use Edges_GREEN_D.tsv + Nodes_GREEN_D.tsv\n")

# =============================================================================
# 9.  OUTPUT SUMMARY
# =============================================================================

cat("\n=================================================================\n")
cat("OUTPUT FILES IN:", OUT_DIR, "\n")
cat("=================================================================\n")
for (f in sort(list.files(OUT_DIR)))
  cat(sprintf("  %s\n", f))

cat("\nDone.\n")
