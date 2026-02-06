############################################################
# APP mouse models — Reproducibility script
# Export all supplementary tables from cached outputs
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(stringr)
  library(openxlsx)
})

############################################################
# 0. USER CONFIGURATION
############################################################
# User must define where the cached outputs are located.
# Example (Linux/Mac):
#   export APP_DATA_DIR="/path/to/APP_Paper"
# Example (Windows):
#   Sys.setenv(APP_DATA_DIR="D:/APP_Paper")

DATA_ROOT <- Sys.getenv("APP_DATA_DIR")

if (DATA_ROOT == "") {
  stop(
    "APP_DATA_DIR environment variable not set.\n",
    "Please point it to the folder containing APP_Bulk and APP_Sc."
  )
}

BASE_BULK <- file.path(DATA_ROOT, "APP_Bulk")
BASE_SC   <- file.path(DATA_ROOT, "APP_Sc")

OUT_DIR  <- file.path(getwd(), "SUPPLEMENTARY_EXPORT")
CSV_DIR  <- file.path(OUT_DIR, "CSV")
XLSX_OUT <- file.path(OUT_DIR, "Supplementary_Tables_APPpaper.xlsx")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(CSV_DIR,  showWarnings = FALSE, recursive = TRUE)

PADJ_THR <- 0.05
LFC_THR  <- 0.26

regions  <- c("ACC","CA1","DG")
biotypes <- c("coding","lnc")

############################################################
# 1. HELPERS
############################################################

`%||%` <- function(a,b) if(!is.null(a)) a else b

stop_file <- function(p) {
  if (!file.exists(p)) stop("Missing file: ", p)
}

add_sig_cols <- function(df) {
  df %>%
    mutate(
      signif = !is.na(padj) & !is.na(log2FoldChange) &
        padj < PADJ_THR & abs(log2FoldChange) > LFC_THR,
      direction = case_when(
        signif & log2FoldChange > 0 ~ "UP",
        signif & log2FoldChange < 0 ~ "DOWN",
        TRUE ~ "NS"
      )
    )
}

############################################################
# 2. BULK LOADER
############################################################

DATE_TAG <- "01_09_2025"

bulk_cache_dir <- function(region, biotype) {
  
  root_map <- c(ACC="PFC", CA1="CA1", DG="DG")
  root <- root_map[[region]]
  
  if (biotype=="coding") {
    file.path(BASE_BULK,
              "DEA",
              paste0("geneCounts_", root, "_", DATE_TAG),
              "CombinedCache",
              paste0(region, "_", DATE_TAG))
  } else {
    file.path(BASE_BULK,
              "DEA",
              paste0("geneCounts_", root, "_", DATE_TAG, "_lncRNAs"),
              "CombinedCache",
              paste0(region, "_", DATE_TAG, "_lncRNAs"))
  }
}

load_bulk_region <- function(region, biotype) {
  cache_dir <- bulk_cache_dir(region, biotype)
  
  rd <- function(f) readRDS(file.path(cache_dir,f))
  
  list(
    coldata = rd("coldata.rds"),
    results = list(
      APP_1.5 = rd("res_APP_1.5_vs_WT_1.5.rds"),
      APP_4   = rd("res_APP_4_vs_WT_4.rds"),
      APP_8   = rd("res_APP_8_vs_WT_8.rds")
    )
  )
}

############################################################
# 3. FIGURE 1 — DEG COUNTS
############################################################

deg_counts <- function(df) {
  tibble(
    n_total = sum(df$signif),
    n_up    = sum(df$direction=="UP"),
    n_down  = sum(df$direction=="DOWN")
  )
}

fig1_counts <- list()

for (r in regions) {
  for (b in biotypes) {
    
    obj <- load_bulk_region(r,b)
    
    for (tp in names(obj$results)) {
      df <- obj$results[[tp]] %>% add_sig_cols()
      
      fig1_counts[[paste(r,b,tp)]] <-
        deg_counts(df) %>%
        mutate(Region=r, Biotype=b, time=tp)
    }
  }
}

fig1_counts_df <- bind_rows(fig1_counts)

############################################################
# 4. FIGURE 2 — REGION OVERLAP
############################################################

get_any_set <- function(region, biotype) {
  obj <- load_bulk_region(region, biotype)
  
  unique(unlist(lapply(obj$results, function(df)
    df %>% add_sig_cols() %>% filter(signif) %>% pull(ens_gene)
  )))
}

sets_coding <- setNames(lapply(regions, get_any_set, "coding"), regions)

overlap_stats3 <- function(sets_named) {
  A <- sets_named$ACC; B <- sets_named$CA1; C <- sets_named$DG
  tibble(
    total_ACC = length(A),
    total_CA1 = length(B),
    total_DG  = length(C),
    triple_overlap = length(Reduce(intersect, list(A,B,C)))
  )
}

fig2_overlap <- overlap_stats3(sets_coding)

############################################################
# 5. FIGURE 3 — scRNA × WGCNA enrichment
############################################################

read_enrich_region <- function(region) {
  read_csv(file.path(BASE_SC,
                     paste0("Results_",region),
                     "WGCNA_enrichment_by_model_celltype.csv"),
           show_col_types = FALSE) %>%
    mutate(Region=region)
}

sc_enrich_all <- bind_rows(lapply(regions, read_enrich_region))

############################################################
# 6. EXPORT
############################################################

wb <- createWorkbook()

addWorksheet(wb,"Fig1_DEG_counts")
writeData(wb,"Fig1_DEG_counts",fig1_counts_df)

addWorksheet(wb,"Fig2_overlap")
writeData(wb,"Fig2_overlap",fig2_overlap)

addWorksheet(wb,"Fig3_scxWGCNA")
writeData(wb,"Fig3_scxWGCNA",sc_enrich_all)

saveWorkbook(wb, XLSX_OUT, overwrite = TRUE)

message("Export complete: ", XLSX_OUT)
