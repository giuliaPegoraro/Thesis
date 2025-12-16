########################################################################
#
#  Plot top-10 enriched terms from LINCS TSEA/DSEA results
#
#  - Reads TSEA/DSEA CSVs produced by the CMAP/LINCS pipeline
#  - Standardizes column names and identifies p-adjust and q-value columns
#  - Computes GeneCount from GeneRatio (or falls back to count)
#  - Extracts top 10 terms ranked by q-value (then padj, then description)
#  - Produces barplots: x = GeneCount, y = term, fill = -log10(q-value)
#  - Saves plots as PNGs and the corresponding top10 tables as CSV
#
#  Expected inputs (relative to in_dir):
#    CMAP.S2.LINCS.TSEA.BP.csv
#    CMAP.S2.LINCS.TSEA.MF.csv
#    CMAP.S2.LINCS.TSEA.CC.csv
#    CMAP.S2.LINCS.TSEA.KEGG.csv
#    CMAP.S2.LINCS.DSEA.BP.csv
#    CMAP.S2.LINCS.DSEA.MF.csv
#    CMAP.S2.LINCS.DSEA.CC.csv
#    CMAP.S2.LINCS.DSEA.KEGG.csv
#
########################################################################

# ---- packages ----
pkgs <- c("tidyverse", "janitor", "readr", "ggplot2")

# install any missing packages on the fly (can be disabled on HPC/locked envs)
to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install, dependencies = TRUE)

# load packages quietly
invisible(lapply(pkgs, library, character.only = TRUE))

# ---- inputs ----

# Root input folder (where the TSEA/DSEA CSVs live)
in_dir  <- "."        # "." = current working directory

# Output folder for figures (created if missing)
out_dir <- "LINCS_figures"
dir.create(out_dir, showWarnings = FALSE)

# Named list of all input files (TSEA/DSEA x GO/KEGG)
files <- list(
  TSEA_BP   = file.path(in_dir, "CMAP.S2.LINCS.TSEA.BP.csv"),
  TSEA_MF   = file.path(in_dir, "CMAP.S2.LINCS.TSEA.MF.csv"),
  TSEA_CC   = file.path(in_dir, "CMAP.S2.LINCS.TSEA.CC.csv"),
  TSEA_KEGG = file.path(in_dir, "CMAP.S2.LINCS.TSEA.KEGG.csv"),
  DSEA_BP   = file.path(in_dir, "CMAP.S2.LINCS.DSEA.BP.csv"),
  DSEA_MF   = file.path(in_dir, "CMAP.S2.LINCS.DSEA.MF.csv"),
  DSEA_CC   = file.path(in_dir, "CMAP.S2.LINCS.DSEA.CC.csv"),
  DSEA_KEGG = file.path(in_dir, "CMAP.S2.LINCS.DSEA.KEGG.csv")
)

# ---- helper: read + standardize + compute GeneCount + top10 ----

read_top10 <- function(path) {
  # Read CSV and convert column names to snake_case (description, gene_ratio, etc.)
  df <- read_csv(path, show_col_types = FALSE) %>% 
    clean_names()
  
  # --- normalize description column name ---
  # After clean_names(), "Description" -> "description", "term" -> "term"
  # If 'description' is missing, try to map alternative names.
  if (!"description" %in% names(df)) {
    if ("Description" %in% names(df)) df <- df %>% rename(description = Description)
    if ("term" %in% names(df))       df <- df %>% rename(description = term)
  }
  
  # --- normalize gene_ratio column name ---
  # After clean_names(), "GeneRatio" -> "gene_ratio".
  if (!"gene_ratio" %in% names(df)) {
    if ("GeneRatio" %in% names(df)) df <- df %>% rename(gene_ratio = GeneRatio)
  }
  
  # --- robust detection of p-adjusted / p-value column ---
  # Try a range of common names (after clean_names()).
  padj_col <- dplyr::first(
    intersect(
      names(df),
      c(
        "p_adjust", "p_adjusted", "padj", "p_adjustment", "p_adjust_bh",
        "p_adjust_fdr", "p_adjusted_fdr", "p_adjusted_bh", "p_adjusted",
        "p_adjustment_bh", "p_adjustment_fdr", "pvalue"
      )
    )
  )
  # Also support the common 'p.adjust' name if present (clean_names may keep it)
  if (is.null(padj_col) && "p.adjust" %in% names(df)) padj_col <- "p.adjust"
  
  if (is.null(padj_col)) {
    stop("Couldn't find a p-adjust/pvalue column in: ", path)
  }
  
  # --- detect q-value column, or fall back to padj ---
  q_col <- dplyr::first(intersect(names(df), c("qvalue", "q_value", "q")))
  
  df <- df %>%
    mutate(
      padj = .data[[padj_col]],
      # If q-value column not found, use padj as a proxy
      qval = if (!is.null(q_col)) .data[[q_col]] else padj
    )
  
  # --- derive GeneCount from GeneRatio (numerator before "/") ---
  # If gene_ratio missing / NA, set placeholder and try alternative later.
  if (!"gene_ratio" %in% names(df) || all(is.na(df$gene_ratio))) {
    df <- df %>% mutate(gene_ratio = NA_character_)
  }
  
  df <- df %>%
    mutate(
      GeneCount = suppressWarnings(
        as.numeric(sub("/.*", "", gene_ratio))
      )
    )
  
  # If GeneCount couldn't be parsed, but a 'count' column exists, use that.
  if (all(is.na(df$GeneCount)) && "count" %in% names(df)) {
    df <- df %>% mutate(GeneCount = count)
  }
  
  # --- rank and select the top 10 terms ---
  # Ordering: first by qval, then by padj, then alphabetically by description.
  df %>%
    arrange(qval, padj, description) %>%
    slice_head(n = 10) %>%
    dplyr::select(description, GeneCount, qval, padj, gene_ratio, everything())
}

# Apply read_top10() to each file; 'tops' is a named list of top10 data.frames
tops <- lapply(files, read_top10)

# ---- plotting function: x = GeneCount, fill = q-value ----

plot_top10 <- function(df, title) {
  df %>%
    mutate(
      # Avoid -Inf when taking log10(qval) by flooring at a tiny value
      qval = pmax(qval, 1e-300),
      # Use description as factor ordered from top to bottom in the plot
      term = factor(description, levels = rev(description))
    ) %>%
    ggplot(aes(x = GeneCount, y = term, fill = -log10(qval))) +
    geom_col() +
    scale_fill_viridis_c(name = "-log10(q-value)", option = "B") +
    labs(x = "Gene count", y = NULL, title = title) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title.position = "plot",
      panel.grid.minor   = element_blank()
    )
}

# ---- build and save plots ----

# Human-readable titles for each panel, matched by names(tops)
titles <- c(
  TSEA_BP   = "TSEA – GO: Biological Process (targets)",
  TSEA_MF   = "TSEA – GO: Molecular Function (targets)",
  TSEA_CC   = "TSEA – GO: Cellular Component (targets)",
  TSEA_KEGG = "TSEA – KEGG Pathways (targets)",
  DSEA_BP   = "DSEA – GO: Biological Process (drugs)",
  DSEA_MF   = "DSEA – GO: Molecular Function (drugs)",
  DSEA_CC   = "DSEA – GO: Cellular Component (drugs)",
  DSEA_KEGG = "DSEA – KEGG Pathways (drugs)"
)

# Iterate over each result type (TSEA/DSEA x ontology), build plot, save PNG
invisible(Map(function(nm, df) {
  p <- plot_top10(df, titles[[nm]])
  ggsave(
    filename = file.path(out_dir, paste0(nm, "_top10_by_qvalue_geneCount.png")),
    plot     = p,
    width    = 8,
    height   = 5,
    dpi      = 300
  )
}, names(tops), tops))

# ---- optional: export the top10 tables used in the plots ----

# Create subdirectory for the tables
dir.create(file.path(out_dir, "tables"), showWarnings = FALSE)

# Save each top10 data.frame as a CSV alongside the plots
invisible(lapply(names(tops), function(nm) {
  readr::write_csv(
    tops[[nm]],
    file.path(out_dir, "tables", paste0(nm, "_top10_table.csv"))
  )
}))
