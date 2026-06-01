#!/usr/bin/env Rscript
# Circular phylogenetic tree colored by taxon + proteins-per-species bar chart
# Usage: Rscript tree_plot.R <treefile> <diamond.tsv> <mmseqs.tsv>
#        [--taxa t1,t2,...] [--colors c1,c2,...] [--outgroup ID] [-o prefix]

suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
  library(htmlwidgets)
  library(plotly)
})

# ─── DEFAULTS (edit these) ────────────────────────────────────────────────────
DEFAULT_TAXA <- c(
  "Arthropoda", "Chelicerata", "Arachnida", "Acari",
  "Mandibulata", "Insecta", "Endopterygota", "Lepidoptera",
  "Coleoptera", "Hymenoptera", "Diptera", "Drosophila"
)
DEFAULT_COLORS <- c(
  "#2C3E50", "#2980B9", "#3498DB", "#AED6F1",
  "#1E8449", "#27AE60", "#F39C12", "#9B59B6",
  "#6E2C00", "#F1C40F", "#E67E22", "#A04000"
)
DEFAULT_OUTGROUP <- "NP_612450.2"  # replace with your Homo sapiens protein ID
# ──────────────────────────────────────────────────────────────────────────────

# ─── ARGUMENT PARSING ─────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  cat("Usage: Rscript tree_plot.R <treefile> <diamond.tsv> <mmseqs.tsv>",
      "[--taxa t1,t2,...] [--colors c1,c2,...] [--outgroup ID] [-o prefix]\n")
  quit(status = 1)
}

treefile    <- args[1]
diamond_tsv <- args[2]
mmseqs_tsv  <- args[3]
taxa_list   <- DEFAULT_TAXA
color_list  <- DEFAULT_COLORS
outgroup_id <- DEFAULT_OUTGROUP
out_prefix  <- NULL

i <- 4
while (i <= length(args)) {
  flag <- args[i]
  if      (flag == "--taxa")     { taxa_list   <- strsplit(args[i+1], ",")[[1]]; i <- i+2
  } else if (flag == "--colors") { color_list  <- strsplit(args[i+1], ",")[[1]]; i <- i+2
  } else if (flag == "--outgroup"){ outgroup_id <- args[i+1];                    i <- i+2
  } else if (flag == "-o")       { out_prefix  <- args[i+1];                    i <- i+2
  } else { i <- i+1 }
}

# pad colors if fewer than taxa
if (length(color_list) < length(taxa_list)) {
  color_list <- c(color_list,
                  hcl.colors(length(taxa_list) - length(color_list), palette = "Dark 3"))
}

if (is.null(out_prefix)) {
  out_prefix <- tools::file_path_sans_ext(treefile)
}

cat("[>>] Treefile:    ", treefile,    "\n")
cat("[>>] DIAMOND tsv: ", diamond_tsv, "\n")
cat("[>>] MMSeqs tsv:  ", mmseqs_tsv,  "\n")
cat("[>>] Outgroup:    ", outgroup_id, "\n")
cat("[>>] Output:      ", out_prefix,  "\n")
cat("[>>] Taxa:        ", paste(taxa_list,  collapse = ", "), "\n")
cat("[>>] Colors:      ", paste(color_list, collapse = ", "), "\n\n")

# ─── LOAD + ROOT TREE ─────────────────────────────────────────────────────────
tree <- read.tree(treefile)

if (outgroup_id %in% tree$tip.label) {
  tree <- root(tree, outgroup = outgroup_id, resolve.root = TRUE)
  cat("[  ] Tree rooted on:", outgroup_id, "\n")
} else {
  cat("[WARN] Outgroup '", outgroup_id, "' not found in tree — proceeding unrooted\n")
}

tip_ids <- tree$tip.label
cat("[  ] Tips in tree:", length(tip_ids), "\n")

# ─── LOAD TSVs ────────────────────────────────────────────────────────────────
read_tsv_cols <- function(filepath, id_col, lineage_col) {
  df <- read.delim(filepath, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, quote = "")
  df <- df[, c(id_col, lineage_col)]
  colnames(df) <- c("protein_id", "lineage")
  df[!is.na(df$protein_id) & df$protein_id != "", ]
}

cat("[  ] Loading DIAMOND tsv...\n")
diamond_df <- read_tsv_cols(diamond_tsv, id_col = 8, lineage_col = 19)

cat("[  ] Loading MMSeqs tsv...\n")
mmseqs_df  <- read_tsv_cols(mmseqs_tsv,  id_col = 8, lineage_col = 17)

# diamond primary, mmseqs fallback
combined_df <- bind_rows(diamond_df, mmseqs_df) %>%
  distinct(protein_id, .keep_all = TRUE)

# ─── ASSIGN TAXON + SPECIES TO EACH TIP ───────────────────────────────────────
assign_taxon <- function(lineage, taxa) {
  if (is.na(lineage) || lineage == "") return(NA_character_)
  parts   <- trimws(strsplit(lineage, ";")[[1]])
  matches <- which(parts %in% taxa)
  if (length(matches) == 0) return(NA_character_)
  parts[max(matches)]
}

tip_df <- data.frame(protein_id = tip_ids, stringsAsFactors = FALSE) %>%
  left_join(combined_df, by = "protein_id")

tip_df$taxon   <- sapply(tip_df$lineage, assign_taxon, taxa = taxa_list)
# species = everything after the last semicolon (mirrors your original label code)
tip_df$species <- sub(".*;\\s*", "", tip_df$lineage)
tip_df$species[is.na(tip_df$lineage) | tip_df$lineage == ""] <- NA

unmatched <- tip_df$protein_id[is.na(tip_df$taxon)]
if (length(unmatched) > 0) {
  cat("[WARN]", length(unmatched), "tip(s) with no taxon match (gray):\n")
  cat("      ", paste(head(unmatched, 10), collapse = ", "),
      if (length(unmatched) > 10) "... (truncated)" else "", "\n")
}

taxon_colors               <- setNames(color_list[seq_along(taxa_list)], taxa_list)
taxon_colors["Unassigned"] <- "#AAAAAA"
tip_df$taxon_label         <- ifelse(is.na(tip_df$taxon), "Unassigned", tip_df$taxon)

# ─── CIRCULAR TREE ────────────────────────────────────────────────────────────
cat("[  ] Building circular tree...\n")

tree_plot <- ggtree(tree, layout = "circular", linewidth = 0.3) %<+% tip_df +
  geom_tiplab(
    aes(color = taxon_label,
        label = paste0(label, " [", species, "]")),
    size = 1.5, show.legend = FALSE
  ) +
  geom_tippoint(aes(color = taxon_label), size = 0.8) +
  scale_color_manual(
    name   = "Taxon",
    values = taxon_colors,
    breaks = c(taxa_list, "Unassigned"),
    labels = c(taxa_list, "Unassigned")
  ) +
  theme(
    legend.position  = "right",
    legend.title     = element_text(size = 10),
    legend.text      = element_text(size = 8),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

# PDF
pdf_path <- paste0(out_prefix, ".pdf")
ggsave(pdf_path, plot = tree_plot, width = 14, height = 14, device = "pdf")
cat("[OK] Tree PDF →", pdf_path, "\n")

# SVG (vector, full quality, embedded in a minimal HTML wrapper)
svg_path  <- paste0(out_prefix, "_tree.svg")
html_path <- paste0(out_prefix, "_tree.html")
ggsave(svg_path, plot = tree_plot, width = 14, height = 14, device = "svg")
# wrap SVG in HTML so it opens cleanly in any browser
svg_content <- paste(readLines(svg_path), collapse = "\n")
writeLines(
  c("<!DOCTYPE html><html><head><meta charset='utf-8'>",
    "<style>body{margin:0;background:#fff;}",
    "svg{width:100vw;height:100vh;}</style></head><body>",
    svg_content,
    "</body></html>"),
  con = html_path
)
cat("[OK] Tree SVG  →", svg_path,  "\n")
cat("[OK] Tree HTML →", html_path, "\n")

# ─── BAR CHART: distribution of protein counts per species, one bar per taxon ─
cat("[  ] Building bar chart...\n")

# count proteins per species per taxon
bar_df <- tip_df %>%
  filter(!is.na(species), !is.na(taxon)) %>%
  group_by(taxon, species) %>%
  summarise(n_proteins = n(), .groups = "drop")

if (nrow(bar_df) == 0) {
  cat("[WARN] No data for bar chart — skipping.\n")
} else {
  # compute per-taxon mean for the bar height
  mean_df <- bar_df %>%
    group_by(taxon) %>%
    summarise(mean_proteins = mean(n_proteins), .groups = "drop")

  bar_plot <- ggplot() +
    # bar = mean proteins per species within taxon
    geom_col(data  = mean_df,
             aes(x = taxon, y = mean_proteins, fill = taxon),
             alpha = 0.6, width = 0.6) +
    # jittered points = individual species
    geom_jitter(data  = bar_df,
                aes(x = taxon, y = n_proteins, color = taxon),
                width = 0.15, size = 1.5, alpha = 0.8) +
    # mean crossbar on top
    stat_summary(data = bar_df,
                 aes(x = taxon, y = n_proteins),
                 fun = mean, geom = "crossbar",
                 width = 0.5, linewidth = 0.4, color = "black") +
    scale_fill_manual(values  = taxon_colors, guide = "none") +
    scale_color_manual(values = taxon_colors, guide = "none") +
    labs(x = "Taxon", y = "Proteins per species") +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.x     = element_text(angle = 40, hjust = 1, size = 8),
      plot.background = element_rect(fill = "white", color = NA)
    )

  bar_pdf  <- paste0(out_prefix, "_taxa_barchart.pdf")
  bar_svg  <- paste0(out_prefix, "_taxa_barchart.svg")
  bar_html <- paste0(out_prefix, "_taxa_barchart.html")

  ggsave(bar_pdf, plot = bar_plot,
         width = max(8, length(taxa_list) * 1.2), height = 6, device = "pdf")
  cat("[OK] Bar chart PDF  →", bar_pdf, "\n")

  ggsave(bar_svg, plot = bar_plot,
         width = max(8, length(taxa_list) * 1.2), height = 6, device = "svg")
  svg_bar <- paste(readLines(bar_svg), collapse = "\n")
  writeLines(
    c("<!DOCTYPE html><html><head><meta charset='utf-8'>",
      "<style>body{margin:0;background:#fff;}",
      "svg{width:100vw;height:100vh;}</style></head><body>",
      svg_bar,
      "</body></html>"),
    con = bar_html
  )
  cat("[OK] Bar chart SVG  →", bar_svg,  "\n")
  cat("[OK] Bar chart HTML →", bar_html, "\n")
}

cat("\n[OK] All done.\n")