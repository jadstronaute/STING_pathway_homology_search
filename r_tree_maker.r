#!/usr/bin/env Rscript
# Circular phylogenetic tree colored by taxon, + proteins-per-species bar chart
# Usage: Rscript tree_plot.R <treefile> <diamond.tsv> <mmseqs.tsv> [--taxa t1,t2,...] 
#        [--colors c1,c2,...] [-o output_prefix]

suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
  library(htmlwidgets)
  library(plotly)
})

# ─── DEFAULT TAXA + COLORS (edit these lists before running) ──────────────────
DEFAULT_TAXA   <- c("Arthropoda", "Chelicerata", "Arachnida", "Acari",
                    "Mandibulata", "Insecta", "Endopterygota", "Lepidoptera",
                    "Coleoptera", "Hymenoptera","Diptera", "Drosophila")
DEFAULT_COLORS <- c("#2C3E50", "#2980B9", "#3498DB", "#AED6F1", 
                    "#1E8449", "#27AE60", "#F39C12", "#9B59B6", 
                    "#6E2C00", "#F1C40F", "#E67E22", "#A04000")
# ──────────────────────────────────────────────────────────────────────────────

# ─── ARGUMENT PARSING ─────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  cat("Usage: Rscript tree_plot.R <treefile> <diamond.tsv> <mmseqs.tsv>",
      "[--taxa t1,t2,...] [--colors c1,c2,...] [-o prefix]\n")
  quit(status = 1)
}

treefile    <- args[1]
diamond_tsv <- args[2]
mmseqs_tsv  <- args[3]

# parse optional flags
taxa_list   <- DEFAULT_TAXA
color_list  <- DEFAULT_COLORS
out_prefix  <- NULL

i <- 4
while (i <= length(args)) {
  if (args[i] == "--taxa") {
    taxa_list <- strsplit(args[i + 1], ",")[[1]]
    i <- i + 2
  } else if (args[i] == "--colors") {
    color_list <- strsplit(args[i + 1], ",")[[1]]
    i <- i + 2
  } else if (args[i] == "-o") {
    out_prefix <- args[i + 1]
    i <- i + 2
  } else {
    i <- i + 1
  }
}

# if more taxa than colors, pad with extra distinct colors
if (length(taxa_list) > length(color_list)) {
  extra <- length(taxa_list) - length(color_list)
  color_list <- c(color_list, hcl.colors(extra, palette = "Dark 3"))
}

# derive output prefix from treefile name if not specified
if (is.null(out_prefix)) {
  out_prefix <- tools::file_path_sans_ext(treefile)
}

cat("[>>] Treefile:    ", treefile,    "\n")
cat("[>>] DIAMOND tsv: ", diamond_tsv, "\n")
cat("[>>] MMSeqs tsv:  ", mmseqs_tsv,  "\n")
cat("[>>] Output:      ", out_prefix,  "\n")
cat("[>>] Taxa:        ", paste(taxa_list,  collapse = ", "), "\n")
cat("[>>] Colors:      ", paste(color_list, collapse = ", "), "\n\n")

# ─── LOAD TREE ────────────────────────────────────────────────────────────────
tree <- read.tree(treefile)
tip_ids <- tree$tip.label
cat("[  ] Tips in tree:", length(tip_ids), "\n")

# ─── LOAD TSVs ────────────────────────────────────────────────────────────────
# col 8  = protein ID (1-based), col 19 = lineage (DIAMOND)
# col 8  = protein ID (1-based), col 17 = lineage (MMSeqs)
read_tsv_cols <- function(filepath, id_col, lineage_col) {
  df <- read.delim(filepath, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, quote = "")
  # keep only the two columns we need, rename for consistency
  df <- df[, c(id_col, lineage_col)]
  colnames(df) <- c("protein_id", "lineage")
  df <- df[!is.na(df$protein_id) & df$protein_id != "", ]
  df
}

cat("[  ] Loading DIAMOND tsv...\n")
diamond_df <- read_tsv_cols(diamond_tsv, id_col = 8, lineage_col = 19)

cat("[  ] Loading MMSeqs tsv...\n")
mmseqs_df  <- read_tsv_cols(mmseqs_tsv,  id_col = 8, lineage_col = 17)

# merge: diamond is primary, mmseqs is fallback
combined_df <- bind_rows(diamond_df, mmseqs_df) %>%
  distinct(protein_id, .keep_all = TRUE)

# ─── ASSIGN TAXON TO EACH TIP ─────────────────────────────────────────────────
# For each protein, scan its lineage string and find the DEEPEST (furthest right)
# match among the taxa list. Unmatched tips are flagged NA.
assign_taxon <- function(lineage, taxa) {
  if (is.na(lineage) || lineage == "") return(NA_character_)
  parts   <- strsplit(lineage, ";")[[1]]
  parts   <- trimws(parts)
  # find all matches and take the one at the highest index (deepest)
  matches <- which(parts %in% taxa)
  if (length(matches) == 0) return(NA_character_)
  parts[max(matches)]
}

tip_df <- data.frame(protein_id = tip_ids, stringsAsFactors = FALSE)
tip_df <- left_join(tip_df, combined_df, by = "protein_id")

tip_df$taxon <- sapply(tip_df$lineage, assign_taxon, taxa = taxa_list)

# report unmatched
unmatched <- tip_df$protein_id[is.na(tip_df$taxon)]
if (length(unmatched) > 0) {
  cat("[WARN]", length(unmatched), "tip(s) could not be assigned a taxon (will be gray):\n")
  cat("      ", paste(head(unmatched, 10), collapse = ", "),
      if (length(unmatched) > 10) "... (truncated)" else "", "\n")
}

# build named color vector; NA gets gray
taxon_colors <- setNames(color_list[seq_along(taxa_list)], taxa_list)
taxon_colors["NA"] <- "#AAAAAA"

tip_df$taxon_label <- ifelse(is.na(tip_df$taxon), "NA", tip_df$taxon)
tip_df$color       <- taxon_colors[tip_df$taxon_label]

# ─── CIRCULAR TREE ────────────────────────────────────────────────────────────
cat("[  ] Building circular tree...\n")

# attach tip metadata for ggtree
tree_plot <- ggtree(tree, layout = "circular", size = 0.3) %<+% tip_df +
  geom_tiplab(aes(color = taxon_label, label = paste0(label, " [", sub(".*;\\s*", "", lineage), "]")), size = 1.5, show.legend = FALSE) +
  geom_tippoint(aes(color = taxon_label), size = 0.8) +
  scale_color_manual(
    name   = "Taxon",
    values = taxon_colors,
    breaks = c(taxa_list, "NA"),
    labels = c(taxa_list, "Unassigned")
  ) +
  theme(
    legend.position  = "right",
    legend.title     = element_text(size = 10),
    legend.text      = element_text(size = 8),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

# save PDF
pdf_path <- paste0(out_prefix, ".pdf")
ggsave(pdf_path, plot = tree_plot, width = 14, height = 14, device = "pdf")
cat("[OK] Tree PDF saved to:", pdf_path, "\n")

# save HTML via plotly
html_path  <- paste0(out_prefix, "_tree.html")
tree_plotly <- ggplotly(tree_plot)
saveWidget(tree_plotly, file = html_path, selfcontained = TRUE)
cat("[OK] Tree HTML saved to:", html_path, "\n")

# ─── BAR CHART: proteins per species per taxon ────────────────────────────────
cat("[  ] Building bar chart...\n")

# extract species = last element of lineage string
tip_df$species <- sapply(tip_df$lineage, function(lin) {
  if (is.na(lin) || lin == "") return(NA_character_)
  parts <- trimws(strsplit(lin, ";")[[1]])
  tail(parts[parts != ""], 1)
})

bar_df <- tip_df %>%
  filter(!is.na(species) & !is.na(taxon)) %>%
  group_by(taxon, species) %>%
  summarise(n_proteins = n(), .groups = "drop") %>%
  arrange(taxon, desc(n_proteins))

bar_plot <- ggplot(bar_df, aes(x = reorder(species, n_proteins),
                                y = n_proteins, fill = taxon)) +
  geom_col(show.legend = TRUE) +
  scale_fill_manual(name = "Taxon", values = taxon_colors) +
  coord_flip() +
  facet_wrap(~taxon, scales = "free_y", ncol = 2) +
  labs(x = "Species", y = "Number of proteins") +
  theme_minimal(base_size = 9) +
  theme(
    strip.text       = element_text(face = "bold"),
    legend.position  = "none",
    plot.background  = element_rect(fill = "white", color = NA)
  )

# save bar chart PDF
bar_pdf_path <- paste0(out_prefix, "_taxa_barchart.pdf")
ggsave(bar_pdf_path, plot = bar_plot,
       width = 12, height = 2.5 * length(taxa_list), device = "pdf")
cat("[OK] Bar chart PDF saved to:", bar_pdf_path, "\n")

# save bar chart HTML
bar_html_path <- paste0(out_prefix, "_taxa_barchart.html")
saveWidget(ggplotly(bar_plot), file = bar_html_path, selfcontained = TRUE)
cat("[OK] Bar chart HTML saved to:", bar_html_path, "\n\n")

cat("[OK] All done.\n")
