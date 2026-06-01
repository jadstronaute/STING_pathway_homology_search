#!/usr/bin/env Rscript
# Circular phylogenetic tree colored by taxon + proteins-per-species bar chart
# Usage: Rscript tree_plot.R <treefile> <diamond.tsv> <mmseqs.tsv>
#        [--taxa t1,t2,...] [--colors c1,c2,...] [--outgroup ID] [-o prefix]

suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
  library(htmltools)
  library(base64enc)
  library(htmlwidgets)
  library(plotly)
})

# ─── DEFAULTS (edit these) ────────────────────────────────────────────────────
DEFAULT_TAXA <- c(
  "Arthropoda", "Chelicerata", "Arachnida",
  "Acari", "Mandibulata", "Insecta",
  "Endopterygota", "Lepidoptera", "Coleoptera",
  "Hymenoptera", "Diptera", "Drosophila"
)
DEFAULT_COLORS <- c(
  "#2C3E50", "#2980B9", "#3498DB", "#AED6F1",
  "#1E8449", "#27AE60", "#F39C12", "#9B59B6",
  "#6E2C00", "#F1C40F", "#E67E22", "#A04000"
)
DEFAULT_OUTGROUP <- "NP_000507.1"  # replace with your Homo sapiens protein ID
# ──────────────────────────────────────────────────────────────────────────────

# ─── ARGUMENT PARSING ─────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  cat("Usage: Rscript tree_plot.R <treefile> <diamond.tsv> <mmseqs.tsv>",
      "[--taxa t1,t2,...] [--colors c1,c2,...] [--outgroup ID] [-o prefix]\n")
  quit(status = 1)
}

treefile     <- args[1]
diamond_tsv  <- args[2]
mmseqs_tsv   <- args[3]
taxa_list    <- DEFAULT_TAXA
color_list   <- DEFAULT_COLORS
outgroup_id  <- DEFAULT_OUTGROUP
out_prefix   <- NULL

i <- 4
while (i <= length(args)) {
  flag <- args[i]
  if (flag == "--taxa")     { taxa_list   <- strsplit(args[i+1], ",")[[1]]; i <- i+2
  } else if (flag == "--colors")   { color_list  <- strsplit(args[i+1], ",")[[1]]; i <- i+2
  } else if (flag == "--outgroup") { outgroup_id <- args[i+1];                     i <- i+2
  } else if (flag == "-o")         { out_prefix  <- args[i+1];                     i <- i+2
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
  cat("[WARN] Outgroup '", outgroup_id, "' not found in tree — skipping rooting\n")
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

# ─── ASSIGN TAXON TO EACH TIP ─────────────────────────────────────────────────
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
tip_df$species <- sapply(tip_df$lineage, function(lin) {
  if (is.na(lin) || lin == "") return(NA_character_)
  parts <- trimws(strsplit(lin, ";")[[1]])
  tail(parts[parts != ""], 1)
})

unmatched <- tip_df$protein_id[is.na(tip_df$taxon)]
if (length(unmatched) > 0) {
  cat("[WARN]", length(unmatched), "tip(s) with no taxon match (gray):\n")
  cat("      ", paste(head(unmatched, 10), collapse = ", "),
      if (length(unmatched) > 10) "... (truncated)" else "", "\n")
}

taxon_colors             <- setNames(color_list[seq_along(taxa_list)], taxa_list)
taxon_colors["Unassigned"] <- "#AAAAAA"
tip_df$taxon_label       <- ifelse(is.na(tip_df$taxon), "Unassigned", tip_df$taxon)

# ─── CIRCULAR TREE ────────────────────────────────────────────────────────────
cat("[  ] Building circular tree...\n")

tree_plot <- ggtree(tree, layout = "circular", linewidth = 0.3) %<+% tip_df +
  geom_tiplab(aes(color = taxon_label), size = 1.5, show.legend = FALSE) +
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

# HTML: embed as base64 PNG (plotly cannot handle ggtree objects)
tree_tmp  <- paste0(out_prefix, "_tree_tmp.png")
html_path <- paste0(out_prefix, "_tree.html")
ggsave(tree_tmp, plot = tree_plot, width = 14, height = 14, dpi = 150)
save_html(
  tags$html(tags$body(
    tags$img(src   = dataURI(file = tree_tmp, mime = "image/png"),
             style = "max-width:100%;height:auto;")
  )),
  file = html_path
)
file.remove(tree_tmp)
cat("[OK] Tree HTML →", html_path, "\n")

# ─── BAR CHART ────────────────────────────────────────────────────────────────
cat("[  ] Building bar chart...\n")

bar_df <- tip_df %>%
  filter(!is.na(species), !is.na(taxon)) %>%
  group_by(taxon, species) %>%
  summarise(n_proteins = n(), .groups = "drop") %>%
  arrange(taxon, desc(n_proteins))

if (nrow(bar_df) == 0) {
  cat("[WARN] No data for bar chart — skipping.\n")
} else {
  bar_plot <- ggplot(bar_df,
                     aes(x = reorder(species, n_proteins),
                         y = n_proteins, fill = taxon)) +
    geom_col() +
    scale_fill_manual(name = "Taxon", values = taxon_colors) +
    coord_flip() +
    facet_wrap(~taxon, scales = "free_y", ncol = 2) +
    labs(x = "Species", y = "Number of proteins") +
    theme_minimal(base_size = 9) +
    theme(
      strip.text      = element_text(face = "bold"),
      legend.position = "none",
      plot.background = element_rect(fill = "white", color = NA)
    )

  bar_pdf  <- paste0(out_prefix, "_taxa_barchart.pdf")
  bar_html <- paste0(out_prefix, "_taxa_barchart.html")

  ggsave(bar_pdf, plot = bar_plot,
         width = 12, height = max(6, 2.5 * length(taxa_list)), device = "pdf")
  cat("[OK] Bar chart PDF →", bar_pdf, "\n")

  saveWidget(ggplotly(bar_plot), file = bar_html, selfcontained = TRUE)
  cat("[OK] Bar chart HTML →", bar_html, "\n")
}

cat("\n[OK] All done.\n")