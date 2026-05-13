# WaterStudyRNAseq-transcriptomics

Downstream transcriptomic analyses for the *Metrosideros polymorpha* water-stress RNA-seq manuscript (*New Phytologist*, in prep). Covers variance partitioning and WGCNA co-expression network analysis across the 2×2 island × niche design (4 taxa: G, I, L, T; treatments: Control, Drought, Waterlogging).

## Study design
| Factor | Levels |
|--------|--------|
| Island | Hawaiʻi (G, I) · Oʻahu (L, T) |
| Niche  | Dry (G, L) · Wet (I, T) |
| Treatment | Control · Drought · Waterlogging |
| Samples | 72 total (S1–S72, excl. S2, S9, S65) |

## Repository structure

```
WaterStudyRNAseq-transcriptomics/
├── variance_partitioning/
│   └── varpart_WaterStudy_final.R        # Central manuscript analysis (H4)
└── WGCNA/
    ├── WGCNA_WaterStudy.R                # Main network construction (step 1)
    ├── WGCNA_hub_annotation.R            # Hub gene extraction + annotation (step 2)
    └── WGCNA_networks.R                  # Network visualization + Cytoscape export (step 3)
```

---

## variance_partitioning/

### `varpart_WaterStudy_final.R`
**Package:** `variancePartition` (Hoffman & Schadt 2016)

Partitions transcriptome-wide variance into Island, Niche, Treatment, and their interactions using a two-model approach required by the 2×2 design:
- **Model A:** `~ (1|Island) + (1|Treatment) + (1|Island:Treatment)`
- **Model B:** `~ (1|Niche) + (1|Treatment) + (1|Niche:Treatment)`

Runs Drought and Waterlogging networks separately, then cross-stress comparison.

**Key results (H4 — Island > Niche):**
| Stress | Island % | Niche % | Ratio |
|--------|----------|---------|-------|
| Drought | 7.18 | 2.30 | 3.12× |
| Waterlogging | 4.24 | 2.71 | 1.57× |

**Input files:**
```
DvsC.L.normalized_counts.txt      # top 8,000 MAD genes
WLvsC.T.normalized_counts.txt
DvsC.removedflaggedS.xlsx          # metadata with Island/Niche/Treatment
WlvsC.removedflaggedS3.txt
cleanproannotation.xlsx
```

**Output directory:** `VarPart_WaterStudy/`

---

## WGCNA/

Run scripts in order: `WGCNA_WaterStudy.R` → `WGCNA_hub_annotation.R` → `WGCNA_networks.R`

### `WGCNA_WaterStudy.R` — Step 1: Network construction
**Package:** `WGCNA` (Langfelder & Horvath 2008)

Builds **two signed co-expression networks** on top 5,000 MAD genes:
- **Network 1 — Drought:** C + D samples, all 4 taxa (n = 44)
- **Network 2 — Waterlogging:** C + WL samples, all 4 taxa (n = 41)

Per network: soft-power selection → TOM construction → dynamic tree cut → module-trait correlations (Island, Niche, Treatment, Taxon) → hub gene identification.

Key parameters: `networkType = "signed"`, `minModuleSize = 30`, `mergeCutHeight = 0.25`

**Output:** `WGCNA_WaterStudy/WGCNA_D_results.xlsx`, `WGCNA_WL_results.xlsx`

### `WGCNA_hub_annotation.R` — Step 2: Hub gene annotation
Reads WGCNA result workbooks, extracts top hub genes per module (kME ≥ 0.60), and annotates with Description, GO terms, InterPro IDs, and Enzyme Codes from `cleanproannotation.xlsx`.

Outputs one Excel workbook per network with:
- Per-module sheets (hub genes + full annotation)
- Summary sheet (all modules, top hubs, trait correlations)
- GO profile sheet

### `WGCNA_networks.R` — Step 3: Network visualization
Reconstructs TOM from saved expression data and builds publication-quality network plots using `igraph`. Per module outputs:
- PDF network plot (hub genes labelled, edge weight = TOM)
- TSV edge list for Cytoscape import
- TSV node list (gene, kME, description) for Cytoscape import

Parameters: `TOP_HUB_N = 30`, `TOM_THRESHOLD = 0.05`, `LABEL_TOP_N = 10`

**Output directory:** `WGCNA_WaterStudy/Networks/`

---

## Usage

```r
# Step 1 — Variance partitioning
source("variance_partitioning/varpart_WaterStudy_final.R")

# Step 2 — WGCNA networks
source("WGCNA/WGCNA_WaterStudy.R")        # ~30–60 min

# Step 3 — Annotate hub genes
source("WGCNA/WGCNA_hub_annotation.R")

# Step 4 — Network plots + Cytoscape export
source("WGCNA/WGCNA_networks.R")
```

## Dependencies

| Package | Source | Purpose |
|---------|--------|---------|
| `variancePartition` | Bioconductor | Variance partitioning |
| `BiocParallel` | Bioconductor | Parallel execution |
| `WGCNA` | CRAN | Co-expression networks |
| `igraph` + `ggraph` + `tidygraph` | CRAN | Network visualization |
| `readxl` / `openxlsx` | CRAN | Excel I/O |
| `ggplot2` / `pheatmap` | CRAN | Figures |

```r
BiocManager::install(c("variancePartition", "BiocParallel",
                        "impute", "preprocessCore", "GO.db"))
install.packages(c("WGCNA", "igraph", "ggraph", "tidygraph",
                   "readxl", "openxlsx", "ggplot2", "pheatmap",
                   "dplyr", "tidyr", "gridExtra", "RColorBrewer"))
```
