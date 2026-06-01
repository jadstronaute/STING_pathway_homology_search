#!/usr/bin/env Rscript
# Circular phylogenetic tree colored by hierarchical taxon + proteins-per-species chart
# Usage: Rscript tree_plot.R <treefile> <diamond.tsv> <mmseqs.tsv>
#        [--taxa t1,t2,...] [--colors c1,c2,...] [--outgroup ID] [-o prefix]

suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
})

# ─── DEFAULTS ─────────────────────────────────────────────────────────────────
DEFAULT_TAXA <- c(
  "Arthropoda", "Chelicerata", "Arachnida", "Acari",
  "Mandibulata", "Insecta", "Endopterygota",
  "Lepidoptera", "Coleoptera", "Hymenoptera", "Diptera", "Drosophila"
)
DEFAULT_COLORS <- c(
  "#2C3E50", "#2980B9", "#3498DB", "#AED6F1",
  "#1E8449", "#27AE60", "#52BE80",
  "#9B59B6", "#6E2C00", "#F1C40F", "#E67E22", "#A04000"
)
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
outgroup_id <- NULL   # NULL = auto-detect from Homo sapiens in tsv
out_prefix  <- NULL

i <- 4
while (i <= length(args)) {
  flag <- args[i]
  if      (flag == "--taxa")      { taxa_list   <- strsplit(args[i+1], ",")[[1]]; i <- i+2
  } else if (flag == "--colors")  { color_list  <- strsplit(args[i+1], ",")[[1]]; i <- i+2
  } else if (flag == "--outgroup"){ outgroup_id <- args[i+1];                     i <- i+2
  } else if (flag == "-o")        { out_prefix  <- args[i+1];                     i <- i+2
  } else { i <- i+1 }
}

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
cat("[>>] Output:      ", out_prefix,  "\n")
cat("[>>] Taxa:        ", paste(taxa_list,  collapse = ", "), "\n\n")

# ─── LOAD TSVs ────────────────────────────────────────────────────────────────
# Reads protein_id (col 8) and lineage (col 19 for DIAMOND, col 17 for MMSeqs)
# Also reads col 2 for protein_id matching to tip labels
read_tsv_safe <- function(filepath, id_col, lineage_col) {
  df <- read.delim(filepath, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, quote = "")
  df <- df[, c(id_col, lineage_col)]
  colnames(df) <- c("protein_id", "lineage")
  df[!is.na(df$protein_id) & df$protein_id != "", ]
}

cat("[  ] Loading DIAMOND tsv...\n")
diamond_df <- read_tsv_safe(diamond_tsv, id_col = 8, lineage_col = 19)
cat("[  ] Loading MMSeqs tsv...\n")
mmseqs_df  <- read_tsv_safe(mmseqs_tsv,  id_col = 8, lineage_col = 17)

# diamond primary, mmseqs fallback
combined_df <- bind_rows(diamond_df, mmseqs_df) %>%
  distinct(protein_id, .keep_all = TRUE)

# ─── FIND OUTGROUP FROM TSV ───────────────────────────────────────────────────
# Read raw lines to find Homo sapiens — works regardless of column structure
find_homo_sapiens_id <- function(filepath, id_col) {
  df <- read.delim(filepath, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, quote = "")
  hits <- df[grepl("Homo sapiens", apply(df, 1, paste, collapse = " "), ignore.case = TRUE), ]
  if (nrow(hits) == 0) return(NULL)
  unique(hits[[id_col]])
}

if (is.null(outgroup_id)) {
  cat("[  ] Searching for Homo sapiens in TSVs...\n")
  hs_ids <- unique(c(
    find_homo_sapiens_id(diamond_tsv, id_col = 8),
    find_homo_sapiens_id(mmseqs_tsv,  id_col = 8)
  ))
  if (length(hs_ids) == 0) {
    cat("[WARN] No Homo sapiens found in TSVs — tree will not be rooted\n")
  } else {
    cat("[  ] Homo sapiens protein ID(s) found:", paste(hs_ids, collapse = ", "), "\n")
    outgroup_id <- hs_ids  # may be multiple; ape::root handles a vector
  }
}

# ─── LOAD + ROOT TREE ─────────────────────────────────────────────────────────
tree <- read.tree(treefile)

if (!is.null(outgroup_id)) {
  og_in_tree <- outgroup_id[outgroup_id %in% tree$tip.label]
  if (length(og_in_tree) == 0) {
    cat("[WARN] Homo sapiens ID(s) not found among tree tips — skipping rooting\n")
    cat("       IDs searched:", paste(outgroup_id, collapse = ", "), "\n")
  } else {
    tree <- root(tree, outgroup = og_in_tree, resolve.root = TRUE)
    cat("[  ] Tree rooted on:", paste(og_in_tree, collapse = ", "), "\n")
  }
}

tip_ids <- tree$tip.label
cat("[  ] Tips in tree:", length(tip_ids), "\n")

# ─── TAXON ASSIGNMENT ─────────────────────────────────────────────────────────
# Step 1: for each tip, find the deepest (rightmost) taxa_list match in lineage
assign_deepest <- function(lineage, taxa) {
  if (is.na(lineage) || lineage == "") return(NA_character_)
  parts   <- trimws(strsplit(lineage, ";")[[1]])
  matches <- which(parts %in% taxa)
  if (length(matches) == 0) return(NA_character_)
  parts[max(matches)]
}

tip_df <- data.frame(protein_id = tip_ids, stringsAsFactors = FALSE) %>%
  left_join(combined_df, by = "protein_id")

tip_df$deepest_match <- sapply(tip_df$lineage, assign_deepest, taxa = taxa_list)
tip_df$species       <- sub(".*;\\s*", "", tip_df$lineage)
tip_df$species[is.na(tip_df$lineage) | tip_df$lineage == ""] <- NA

# Step 2: determine which taxa actually have finer sub-taxa represented in data
# i.e. if Drosophila appears as a deepest_match in at least one tip,
# then any tip whose deepest_match is a PARENT of Drosophila in its lineage
# should become "Other <parent>"

# Build a parent map from the lineage data:
# for each pair (A, B) where A appears before B in a lineage and both are in
# taxa_list, A is a parent of B in this dataset
all_lineages <- combined_df$lineage[!is.na(combined_df$lineage)]
parent_map   <- list()  # parent_map[["Diptera"]] = c("Insecta", "Arthropoda", ...)

for (lin in all_lineages) {
  parts   <- trimws(strsplit(lin, ";")[[1]])
  matches <- parts[parts %in% taxa_list]
  if (length(matches) < 2) next
  # every earlier match is a parent of every later one
  for (j in seq_along(matches)) {
    child <- matches[j]
    if (j > 1) {
      parents <- matches[seq_len(j - 1)]
      parent_map[[child]] <- unique(c(parent_map[[child]], parents))
    }
  }
}

# taxa that appear as deepest_match in at least one tip
active_taxa <- unique(tip_df$deepest_match)
active_taxa <- active_taxa[!is.na(active_taxa)]

# for each tip: if its deepest_match is a PARENT of any active finer taxon,
# relabel it "Other <deepest_match>"
relabel <- function(deepest, parent_map, active_taxa) {
  if (is.na(deepest)) return(NA_character_)
  # check if any active taxon has deepest as one of its parents
  has_active_child <- any(sapply(active_taxa, function(child) {
    child != deepest && deepest %in% parent_map[[child]]
  }))
  if (has_active_child) return(paste0("Other ", deepest))
  return(deepest)
}

tip_df$taxon_label <- sapply(tip_df$deepest_match, relabel,
                             parent_map  = parent_map,
                             active_taxa = active_taxa)
tip_df$taxon_label[is.na(tip_df$taxon_label)] <- "Unassigned"

# ─── BUILD COLOR MAP ──────────────────────────────────────────────────────────
lighten_color <- function(hex, factor = 0.45) {
  v <- col2rgb(hex) / 255
  v <- v + (1 - v) * factor
  rgb(v[1], v[2], v[3])
}

taxon_colors <- setNames(color_list[seq_along(taxa_list)], taxa_list)
for (i in seq_along(taxa_list)) {
  taxon_colors[paste0("Other ", taxa_list[i])] <- lighten_color(color_list[i])
}
taxon_colors["Unassigned"] <- "#AAAAAA"

# legend: explicit taxa + their "Other" sibling, only if present in data
present_labels <- unique(tip_df$taxon_label)
legend_order   <- c(
  as.vector(rbind(taxa_list, paste0("Other ", taxa_list))),
  "Unassigned"
)
legend_order <- legend_order[legend_order %in% present_labels]

cat("[  ] Taxon label summary:\n")
print(sort(table(tip_df$taxon_label), decreasing = TRUE))

# ─── CIRCULAR TREE ────────────────────────────────────────────────────────────
cat("\n[  ] Building circular tree...\n")

tree_plot <- ggtree(tree, layout = "circular", linewidth = 0.3) %<+% tip_df +
  geom_tiplab(
    aes(color = taxon_label,
        label  = paste0(label, " [", species, "]")),
    size = 1.2,          # smaller than before in SVG/PDF
    show.legend = FALSE
  ) +
  geom_tippoint(aes(color = taxon_label), size = 0.6) +
  scale_color_manual(
    name   = "Taxon",
    values = taxon_colors,
    breaks = legend_order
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

# SVG (used directly and also embedded in HTML)
svg_path <- paste0(out_prefix, "_tree.svg")
ggsave(svg_path, plot = tree_plot, width = 14, height = 14, device = "svg")
cat("[OK] Tree SVG →", svg_path, "\n")

# HTML: pan/zoom via svg-pan-zoom, text size locked in CSS (does not scale)
html_path   <- paste0(out_prefix, "_tree.html")
svg_content <- paste(readLines(svg_path), collapse = "\n")

writeLines(paste0(
'<!DOCTYPE html>
<html>
<head>
  <meta charset="utf-8">
  <style>
    body { margin: 0; overflow: hidden; background: #fff; }
    #container { width: 100vw; height: 100vh; }
    #container svg { width: 100%; height: 100%; }
    /* text stays at a fixed pixel size — immune to svg-pan-zoom scaling */
    #container svg text {
      font-size: 5px !important;
      vector-effect: non-scaling-stroke;
    }
  </style>
</head>
<body>
  <div id="container">', svg_content, '</div>
  <script src="https://cdn.jsdelivr.net/npm/svg-pan-zoom@3.6.1/dist/svg-pan-zoom.min.js"></script>
  <script>
    window.addEventListener("load", function () {
      var svg = document.querySelector("#container svg");
      svg.setAttribute("id", "the-svg");
      svgPanZoom("#the-svg", {
        zoomEnabled: true,
        panEnabled:  true,
        controlIconsEnabled: true,
        fit:    true,
        center: true,
        minZoom: 0.3,
        maxZoom: 50
      });
    });
  </script>
</body>
</html>'), con = html_path)
cat("[OK] Tree HTML →", html_path, "\n")

# ─── BAR CHART ────────────────────────────────────────────────────────────────
cat("[  ] Building bar chart...\n")

bar_df <- tip_df %>%
  filter(!is.na(species), taxon_label != "Unassigned") %>%
  group_by(taxon = taxon_label, species) %>%
  summarise(n_proteins = n(), .groups = "drop")

if (nrow(bar_df) == 0) {
  cat("[WARN] No data for bar chart — skipping.\n")
} else {
  mean_df      <- bar_df %>%
    group_by(taxon) %>%
    summarise(mean_proteins = mean(n_proteins), .groups = "drop")

  taxon_order  <- legend_order[legend_order %in% bar_df$taxon]
  bar_df$taxon <- factor(bar_df$taxon,  levels = taxon_order)
  mean_df$taxon<- factor(mean_df$taxon, levels = taxon_order)

  bar_plot <- ggplot() +
    geom_col(data = mean_df,
             aes(x = taxon, y = mean_proteins, fill = taxon),
             alpha = 0.55, width = 0.6) +
    geom_jitter(data = bar_df,
                aes(x = taxon, y = n_proteins, color = taxon),
                width = 0.15, size = 1.5, alpha = 0.8) +
    stat_summary(data = bar_df,
                 aes(x = taxon, y = n_proteins),
                 fun = mean, geom = "crossbar",
                 width = 0.5, linewidth = 0.4, color = "black") +
    scale_fill_manual(values  = taxon_colors, guide = "none") +
    scale_color_manual(values = taxon_colors, guide = "none") +
    labs(x = NULL, y = "Proteins per species") +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.x     = element_text(angle = 45, hjust = 1, size = 7),
      plot.background = element_rect(fill = "white", color = NA)
    )

  bar_pdf  <- paste0(out_prefix, "_taxa_barchart.pdf")
  bar_svg  <- paste0(out_prefix, "_taxa_barchart.svg")
  bar_html <- paste0(out_prefix, "_taxa_barchart.html")

  ggsave(bar_pdf, plot = bar_plot,
         width = max(8, length(taxon_order) * 1.1), height = 6, device = "pdf")
  cat("[OK] Bar chart PDF →", bar_pdf, "\n")

  ggsave(bar_svg, plot = bar_plot,
         width = max(8, length(taxon_order) * 1.1), height = 6, device = "svg")

  svg_bar <- paste(readLines(bar_svg), collapse = "\n")
  writeLines(
    paste0('<!DOCTYPE html><html><head><meta charset="utf-8">',
           '<style>body{margin:0;background:#fff;}',
           'svg{width:100vw;height:100vh;}</style></head><body>',
           svg_bar, '</body></html>'),
    con = bar_html)
  cat("[OK] Bar chart SVG →", bar_svg,  "\n")
  cat("[OK] Bar chart HTML →", bar_html, "\n")
}

cat("\n[OK] All done.\n")