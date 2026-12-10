# ==============================================================================
# Figure 5: Sequence-level characterisation of response-associated epitopes
#
# For each of the three peptide groups (Flagellins, EBV, Bacteroidales) this
# script:
#   1. Combines David's peptide lists selected by the model with all
#      significant peptides from the enrichment analysis.
#   2. Writes the combined table + peptide-level (and, for Flagellins,
#      protein-level) FASTA files used for the CLC alignments.
#   3. Builds a styled summary table of the manually selected peptides
#      (from the CLC alignment) and exports it as a vector PDF.
#
# It then builds the protein-alignment figures for Flagellins (5d) and EBNA-1
# (5h), each combining the aligned protein backbone(s) with the mapped
# peptides.
# ==============================================================================

library(base64enc)
library(Biostrings)
library(chromote)
library(ggmsa)
library(ggplot2)
library(gt)
library(jsonlite)
library(msa)
library(stringr)
library(tibble)
library(tidyr)
library(dplyr)

# ==============================================================================
# SETUP -- one-time environment configuration
# ==============================================================================
# `chromote` (used internally by gt_to_pdf(), below) needs a Chromium-based
# browser binary. On a server without a system-wide install, point this at a
# standalone "chrome-headless-shell" binary instead (see
# https://googlechromelabs.github.io/chrome-for-testing/). Remove this line
# entirely on a machine where Chrome/Chromium is already on the PATH.
Sys.setenv(
  CHROMOTE_CHROME = "/lisc/home/user/huebner/chrome-headless-shell-linux64/chrome-headless-shell"
)

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================
# ------------------------------------------------------------------------------
# gt_to_pdf() -- render a gt table to a vector PDF, sized to fit the table
# ------------------------------------------------------------------------------
gt_to_pdf <- function(gt_obj, file, width_in = NULL, height_in = NULL,
                      margin_in = 0.05) {
  render_scale <- attr(gt_obj, "render_scale")
  html_file <- tempfile(fileext = ".html")
  gt::gtsave(gt_obj, html_file)

  session <- ChromoteSession$new()
  on.exit(session$close(), add = TRUE)

  session$Page$navigate(paste0("file://", html_file))
  session$Page$loadEventFired()

  # Measure the actual rendered table (CSS px) so the PDF page fits it
  # exactly, with no extra blank paper and no page break.
  dims_json <- session$Runtime$evaluate('
    (function() {
      var r = document.querySelector("table").getBoundingClientRect();
      return JSON.stringify({w: r.width, h: r.height});
    })()
  ')
  dims <- fromJSON(dims_json$result$value)
  px_to_in <- function(px) px / 96 # CSS px -> inches, Chrome default

  if (is.null(width_in))  width_in  <- px_to_in(dims$w) * render_scale
  if (is.null(height_in)) height_in <- px_to_in(dims$h) * render_scale

  result <- session$Page$printToPDF(
    printBackground = TRUE,
    paperWidth  = width_in + margin_in * 2,
    paperHeight = height_in + margin_in * 2,
    marginTop = margin_in, marginBottom = margin_in,
    marginLeft = margin_in, marginRight = margin_in,
    scale = render_scale
  )

  writeBin(base64decode(result$data), file)
  invisible(file)
}

# ------------------------------------------------------------------------------
# build_peptide_table() -- styled peptide-summary gt table (Figures 5b/5f/5j)
# ------------------------------------------------------------------------------
# Domains are fixed so a given value maps to the same colour in every figure 
# panel. Values outside a domain are clamped to the end colour rather than 
# rendered as NA.
PCT_DOMAIN   <- c(0, 100) # R / NR response percentages
RATIO_DOMAIN <- c(1, 4) # R:NR ratio

# Colourblind-friendly sequential orange (ColorBrewer "Oranges"), stopping
# short of the darkest tint so the bold black cell text stays legible.
PCT_PALETTE   <- c("#FFF5EB", "#FDD0A2", "#FD8D3C", "#D94801", "#7F2704")
RATIO_PALETTE <- c("#F2F0F7", "#9E9AC8", "#8467B0")

# scales::col_numeric() returns NA for out-of-domain values; clamp first.
clamped_color <- function(palette, domain) {
  f <- scales::col_numeric(palette = palette, domain = domain)
  function(x) f(pmin(pmax(x, domain[1]), domain[2]))
}

# `df` must already contain the standardised columns `Peptide ID`, `Length`,
# `Start`, R, NR, Ratio, `P-value`, plus one identifying column (species or
# protein name) named by `id_col`.
build_peptide_table <- function(df, id_col, font_size_pt = 12, font_family = "Arial",
                                padding_v_px = 2, padding_h_px = 4,
                                pct_domain = PCT_DOMAIN,
                                ratio_domain = RATIO_DOMAIN) {

  BORDER_PX <- 0.5
  HEADER_DIVIDER_PX <- BORDER_PX
  HEADER_DIVIDER_COLOR <- "#B3B3B3"

  render_scale <- if (BORDER_PX < 1) BORDER_PX else 1
  css_font_size_pt <- font_size_pt / render_scale
  css_padding_v_px <- padding_v_px / render_scale
  css_padding_h_px <- padding_h_px / render_scale
  css_border_px <- max(BORDER_PX / render_scale, 1)
  css_header_divider_px <- HEADER_DIVIDER_PX / render_scale
  font_size_css <- paste0(css_font_size_pt, "pt")

  tbl <- df %>%
    gt() %>%
    opt_table_font(font = font_family) %>%
    tab_spanner(
      label = "Peptide details",
      columns = c(`Peptide ID`, all_of(id_col), `Length`, `Start`)
    ) %>%
    tab_spanner(
      label = html("Antibody responses (%)"),
      columns = c(R, NR, Ratio, `P-value`)
    ) %>%
    fmt_number(columns = c(R, NR, Ratio), decimals = 1) %>%
    fmt_number(columns = `P-value`, decimals = 3) %>%
    tab_style(
      style = cell_text(weight = "bold"),
      locations = cells_body(columns = c(R, NR, Ratio, `P-value`))
    ) %>%
    # Fixed white -> orange scale, identical domain for R and NR
    data_color(
      columns = R,
      fn = clamped_color(PCT_PALETTE, pct_domain),
      autocolor_text = FALSE
    ) %>%
    data_color(
      columns = NR,
      fn = clamped_color(PCT_PALETTE, pct_domain),
      autocolor_text = FALSE
    ) %>%
    # Purple scale for the R:NR ratio
    data_color(
      columns = Ratio,
      fn = clamped_color(RATIO_PALETTE, ratio_domain),
      autocolor_text = FALSE
    ) %>%
    tab_style(
      style = list(cell_fill(color = "#d9d9d9"), cell_text(weight = "bold")),
      locations = list(cells_column_spanners(), cells_column_labels())
    ) %>%
    cols_align(
      align = "center",
      columns = c(Length, `Start`, R, NR, Ratio, `P-value`)
    ) %>%
    tab_options(
      table.font.size = font_size_css,
      column_labels.font.weight = "bold",
      heading.border.bottom.style = "none",
      table.border.top.style = "none",
      data_row.padding = px(2),
      column_labels.padding = px(3),
      heading.padding = px(3),
      footnotes.padding = px(2),
      source_notes.padding = px(2),
      table.additional_css = sprintf(
        "
        body {
          margin: 0 !important;
          padding: 0 !important;
        }
        *:has(.gt_table) {
          padding: 0 !important;
          margin: 0 !important;
          overflow: visible !important;
        }
        .gt_table, .gt_table * {
          -webkit-print-color-adjust: exact !important;
          print-color-adjust: exact !important;
        }
        .gt_table {
          font-family: %1$s, sans-serif !important;
          font-size: %2$s !important;
          border-collapse: collapse !important;
          margin: 0 !important;
        }
        .gt_table th,
        .gt_table td {
          font-family: %1$s, sans-serif !important;
          font-size: %2$s !important;
          line-height: 1.2 !important;
          padding-top: %3$gpx !important;
          padding-bottom: %3$gpx !important;
          padding-left: %4$gpx !important;
          padding-right: %4$gpx !important;
          white-space: nowrap !important;
          border: %5$gpx solid #B3B3B3 !important;
        }
        .gt_table th.gt_column_spanner_outer {
          padding: 0 !important;
          margin: 0 !important;
          box-shadow: inset 0 -%6$gpx 0 0 %7$s !important;
        }
        .gt_column_spanner {
          padding: 0 !important;
          margin: 0 !important;
          border: none !important;
        }
      ",
        font_family, font_size_css, css_padding_v_px, css_padding_h_px,
        css_border_px, css_header_divider_px, HEADER_DIVIDER_COLOR
      )
    )

  attr(tbl, "render_scale") <- render_scale
  tbl
}

# ------------------------------------------------------------------------------
# build_peptide_set() -- combine curated + enrichment peptides, write files
# ------------------------------------------------------------------------------
# Combines a previously curated peptide subset with newly significant
# peptides from the enrichment analysis (kept if p_raw <= p_threshold, or if
# already present in the curated subset), then writes the combined table and
# its peptide-level FASTA (and, optionally, a protein-level FASTA) to disk.
build_peptide_set <- function(known_subset, enrich_subset, p_threshold,
                              out_prefix, write_protein_fasta = FALSE,
                              tax_lookup = pep_tax) {

  known_sel <- known_subset %>%
    select(feature = oligo, aa_seq) %>%
    mutate(from_david = TRUE)

  enrich_sel <- enrich_subset %>%
    filter(p_raw <= p_threshold | feature %in% known_sel$feature)

  pep_set <- enrich_sel %>%
    full_join(known_sel, by = c("feature", "aa_seq")) %>%
    mutate(aa_seq = gsub("\\s*\\(\\d+/\\d+\\)", "", aa_seq)) %>%
    left_join(tax_lookup, by = "feature") %>%
    mutate(species_new = coalesce(mag_species, species)) %>%
    arrange(p_raw)

  write.csv(pep_set, paste0(out_prefix, ".csv"), row.names = FALSE)

  writeLines(
    pep_set %>%
      select(feature, aa_seq) %>%
      mutate(fasta = paste0(">", feature, "\n", aa_seq)) %>%
      pull(fasta),
    paste0(out_prefix, ".fasta")
  )

  if (write_protein_fasta) {
    writeLines(
      pep_set %>%
        select(species, prot_name, full_aa_seq) %>%
        distinct() %>%
        mutate(fasta = paste0(">", prot_name, "\n", full_aa_seq)) %>%
        pull(fasta),
      paste0(out_prefix, "_protein.fasta")
    )
  }

  pep_set
}

# ------------------------------------------------------------------------------
# align_peptide_set() -- align a peptide FASTA
# ------------------------------------------------------------------------------
align_peptide_set <- function(fasta_path, method = "ClustalOmega") {
  seqs <- readAAStringSet(fasta_path)
  aln  <- msa(seqs, method = method)
  as(aln, "AAStringSet")
}

# ------------------------------------------------------------------------------
# plot_msa() -- sort (and optionally subset) an alignment, then plot one
# version (full or cropped, depending on whether crop_start/crop_end are
# supplied)
# ------------------------------------------------------------------------------
plot_msa <- function(aln, id_order, pdf_path,
                     crop_start = NULL, crop_end = NULL,
                     include_ids = NULL,
                     show_logo = TRUE, show_consensus = FALSE,
                     seq_name = TRUE, show_x_labels = TRUE,
                     color = "Shapely_AA", font = "helvetical",
                     char_width = 0.5, coord_ratio = 1,
                     axis_text_size = 6,
                     width = 12, height = 6) {

  if (!is.null(include_ids)) {
    missing_include <- setdiff(include_ids, names(aln))
    if (length(missing_include) > 0) {
      warning("include_ids not found in alignment, dropped: ",
              paste(missing_include, collapse = ", "))
    }
    aln <- aln[names(aln) %in% include_ids]
  }

  ord <- id_order[id_order %in% names(aln)]
  missing <- setdiff(id_order, names(aln))
  if (length(missing) > 0) {
    warning("IDs not found in alignment, dropped: ", paste(missing, collapse = ", "))
  }
  aln_sorted <- aln[ord]

  p <- ggmsa(aln_sorted,
             start = crop_start, end = crop_end,
             color = color,
             font = font,
             char_width = char_width,
             seq_name = seq_name) +
    coord_fixed(ratio = coord_ratio) +
    theme(axis.text = element_text(size = axis_text_size))

  if (!seq_name) {
    p <- p + theme(axis.text.y = element_blank(),
                    axis.ticks.y = element_blank())
  }

  if (!show_x_labels) {
    p <- p + theme(axis.text.x = element_blank(),
                    axis.ticks.x = element_blank())
  }

  if (show_logo)      p <- p + geom_seqlogo(color = color)
  if (show_consensus) p <- p + geom_msaBar()

  ggsave(pdf_path, p, width = width, height = height)

  p
}

# ==============================================================================
# 1. Load input data
# ==============================================================================
# Peptides previously flagged by David as responder-/nonresponder-associated
pep_r  <- read.csv("data/raw/lmm50_min3_responder_associated_balance_peptides_full_metadata.csv")
pep_nr <- read.csv("data/raw/lmm50_min3_nonresponder_associated_balance_peptides_full_metadata.csv")
# Peptides from the enrichment analysis
pep_enrich <- read.csv("results/R_T0_vs_NR_T0/POP_framework/single_peptide.csv", row.names = 1)

# Taxonomic assignment per peptide, from its top BLAST hit against the MAG catalogue
pep_tax <- read.csv("data/raw/new_peptide_top_blast_hit.csv", na.strings = c("", "NA")) %>%
  select(feature = peptide, mag_family, mag_genus, mag_species) %>%
  distinct()

# ==============================================================================
# 2. Combine peptide sets and write CSV + FASTA files
# ==============================================================================
pep_flag <- build_peptide_set(
  known_subset  = pep_r %>% filter(is_bac_flagella == TRUE),
  enrich_subset = pep_enrich %>% filter(is_bac_flagella == TRUE),
  p_threshold = 0.05,
  out_prefix = "results/alignments/pep_flag",
  write_protein_fasta = TRUE
)

pep_ebv <- build_peptide_set(
  known_subset  = pep_r %>% filter(is_EBV == TRUE),
  enrich_subset = pep_enrich %>% filter(is_EBV == TRUE),
  p_threshold = 0.1,
  out_prefix = "results/alignments/pep_ebv"
)

pep_bac <- build_peptide_set(
  known_subset  = pep_nr %>% filter(order == "Bacteroidales"),
  enrich_subset = pep_enrich %>% filter(order == "Bacteroidales"),
  p_threshold = 0.05,
  out_prefix = "results/alignments/pep_bac"
)

# ==============================================================================
# FIGURE 5b / 5f / 5j -- peptide summary tables (as PDF)
# ==============================================================================
# ------------------------------------------------------------------------------
# Figure 5b: Flagellins -- sorted by species, then protein length, then start
# ------------------------------------------------------------------------------
pep_flag_print <- pep_flag %>%
  mutate(
    # Species = gsub(" (ex Arizal et al. 2022)", "", species, fixed = TRUE),
    Species = species_new,
    `Peptide ID` = gsub("agilent", "a", feature, fixed = TRUE),
    # 0-based library-design offset -> 1-based residue number
    Start = pos + 1
  ) %>%
  arrange(Species, len_seq, pos) %>%
  select(
    `Peptide ID`,
    Species,
    Length = len_seq,
    Start,
    R = percent1,
    NR = percent2,
    Ratio = ratio,
    `P-value` = p_raw
  )

tbl_flag <- build_peptide_table(
  pep_flag_print, id_col = "Species",
  font_size_pt = 5, padding_v_px = 0.05, padding_h_px = 2
)
gt_to_pdf(tbl_flag, "results/alignments/figure_5b.pdf")

# ------------------------------------------------------------------------------
# Figure 5f: EBV -- sorted by start position (matches Figure 5h ordering)
# ------------------------------------------------------------------------------
pep_ebv_print <- pep_ebv %>%
  mutate(
    `Peptide ID` = gsub("agilent", "a", feature, fixed = TRUE),
    `Peptide ID` = gsub("twist", "t", `Peptide ID`, fixed = TRUE),
    # 0-based library-design offset -> 1-based residue number
    Start = pos + 1
  ) %>%
  arrange(pos, `Peptide ID`) %>%
  select(
    `Peptide ID`,
    Protein = uniblast_protein_name,
    Length = len_seq,
    Start,
    R = percent1,
    NR = percent2,
    Ratio = ratio,
    `P-value` = p_raw
  )

tbl_ebv <- build_peptide_table(
  pep_ebv_print, id_col = "Protein",
  font_size_pt = 5, padding_v_px = 0.05, padding_h_px = 2
)
gt_to_pdf(tbl_ebv, "results/alignments/figure_5f.pdf")

# ------------------------------------------------------------------------------
# Figure 5j: Bacteroidales -- kept in the manually curated alignment order
# ------------------------------------------------------------------------------
# These were selected from the msa alignment further down based on which
# sequences aligned visually (results/alignments/figure_5k_supp.pdf).
pep_nams_bac <- c(
  "a_64147", "a_92686", "a_174704", "a_200833", "a_204343", "a_88956", "a_200789",
  "a_200788", "a_206027", "a_206026", "a_206029", "a_205570", "a_206025"
)

pep_bac_print <- pep_bac %>%
  mutate(
    Species = species_new,
    `Peptide ID` = gsub("agilent", "a", feature, fixed = TRUE),
    `Peptide ID` = gsub("twist", "t", `Peptide ID`, fixed = TRUE),
    # Species = if_else(`Peptide ID` == "a_200789", "Parabacteroides merdae", Species),
    # 0-based library-design offset -> 1-based residue number
    Start = pos + 1
  ) %>%
  filter(`Peptide ID` %in% pep_nams_bac) %>%
  arrange(Species, len_seq, pos) %>%
  select(
    `Peptide ID`,
    Species,
    Length = len_seq,
    Start,
    R = percent1,
    NR = percent2,
    Ratio = ratio,
    `P-value` = p_raw
  )

tbl_bac <- build_peptide_table(
  pep_bac_print, id_col = "Species",
  font_size_pt = 5, padding_v_px = 0.05, padding_h_px = 2
)
gt_to_pdf(tbl_bac, "results/alignments/figure_5j.pdf")

# ==============================================================================
# FIGURE 5c / 5g / 5k -- align, sort, crop, and plot peptide alignments
# ==============================================================================
# ------------------------------------------------------------------------------
# Align each peptide set, then normalize ID prefixes once, here, up front
# ------------------------------------------------------------------------------
aln_flag <- align_peptide_set("results/alignments/pep_flag.fasta")
aln_ebv  <- align_peptide_set("results/alignments/pep_ebv.fasta")
aln_bac  <- align_peptide_set("results/alignments/pep_bac.fasta")

for (a in c("aln_flag", "aln_ebv", "aln_bac")) {
  x <- get(a)
  names(x) <- sub("^agilent_", "a_", names(x))
  names(x) <- sub("^twist_",   "t_", names(x))
  assign(a, x)
}

# ------------------------------------------------------------------------------
# Figure 5c: Flagellins -- sorted by species, then protein length, then start
# ------------------------------------------------------------------------------
p_flag_crop <- plot_msa(
  aln        = aln_flag,
  id_order   = pep_flag_print$`Peptide ID`,
  pdf_path   = "results/alignments/figure_5c.pdf",
  crop_start = 41, crop_end = 63,
  seq_name   = FALSE, show_x_labels = FALSE,
  show_logo  = TRUE, show_consensus = FALSE,
  char_width = 0.7, coord_ratio = 2,
  width = 1.3, height = 2.1
)

p_flag_full <- plot_msa(
  aln        = aln_flag,
  id_order   = pep_flag_print$`Peptide ID`,
  pdf_path   = "results/alignments/figure_5c_supp.pdf",
  seq_name   = TRUE, show_logo = TRUE, show_consensus = FALSE,
  char_width = 0.7, coord_ratio = 2,
  width = 11, height = 3
)

# ------------------------------------------------------------------------------
# Figure 5g: EBV -- sorted by start position (matches Figure 5h ordering)
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# Figure 5g: EBV -- sorted by start position (matches Figure 5h ordering)
# ------------------------------------------------------------------------------
p_ebv_sub1 <- plot_msa(
  aln         = aln_ebv,
  id_order    = pep_ebv_print$`Peptide ID`,
  pdf_path    = "results/alignments/figure_5g_1.pdf",
  crop_start  = 24, crop_end = 63,
  include_ids = c("a_3467", "t_32174", "t_32176", "t_35333", "t_35334"),
  seq_name    = TRUE, show_x_labels = FALSE,
  show_logo   = TRUE, show_consensus = FALSE,
  char_width  = 0.7, coord_ratio = 2,
  axis_text_size = 11,
  width = 4, height = 1.5
)

p_ebv_sub2 <- plot_msa(
  aln         = aln_ebv,
  id_order    = pep_ebv_print$`Peptide ID`,
  pdf_path    = "results/alignments/figure_5g_2.pdf",
  crop_start  = 9, crop_end = 49,
  include_ids = c("a_319", "a_320"),
  seq_name    = TRUE, show_x_labels = FALSE,
  show_logo   = TRUE, show_consensus = FALSE,
  char_width  = 0.7, coord_ratio = 2,
  axis_text_size = 11,
  width = 4, height = 1
)

p_ebv_full <- plot_msa(
  aln        = aln_ebv,
  id_order   = pep_ebv_print$`Peptide ID`,
  pdf_path   = "results/alignments/figure_5g_supp.pdf",
  seq_name   = TRUE, show_logo = TRUE, show_consensus = FALSE,
  char_width = 0.7, coord_ratio = 2,
  width = 7, height = 1.5
)

# ------------------------------------------------------------------------------
# Figure 5k: Bacteroidales -- kept in the manually curated alignment order
# ------------------------------------------------------------------------------
p_bac_crop <- plot_msa(
  aln        = aln_bac,
  id_order   = pep_bac_print$`Peptide ID`,
  pdf_path   = "results/alignments/figure_5k.pdf",
  crop_start = 56, crop_end = 117,
  seq_name   = FALSE, show_x_labels = FALSE,
  show_logo  = TRUE, show_consensus = FALSE,
  char_width = 0.7, coord_ratio = 2.28,
  width = 2.6, height = 1.7
)

p_bac_full <- plot_msa(
  aln        = aln_bac,
  id_order   = names(aln_bac),
  pdf_path   = "results/alignments/figure_5k_supp.pdf",
  seq_name   = TRUE, show_logo = TRUE, show_consensus = FALSE,
  char_width = 0.7, coord_ratio = 2,
  width = 11, height = 5.5
)

# ==============================================================================
# FIGURE 5d -- Flagellins: protein alignment + peptide mapping
# ==============================================================================
# ------------------------------------------------------------------------------
# 1. Read aligned protein sequences exported from CLC
# ------------------------------------------------------------------------------
protein_seqs <- readAAStringSet("results/alignments/pep_flag_protein.fasta")
aln_protein  <- msa(protein_seqs, method = "ClustalOmega")
aln          <- as(aln_protein, "AAStringSet")
aligned_sequences <- as.character(aln)

# ------------------------------------------------------------------------------
# 2. Convert alignment to long dataframe
# ------------------------------------------------------------------------------
alignment_df <- tibble(
  protein_id = names(aligned_sequences),
  aligned_sequence = aligned_sequences
) %>%
  mutate(aa = strsplit(aligned_sequence, "")) %>%
  unnest_longer(aa) %>%
  group_by(protein_id) %>%
  mutate(
    alignment_position = row_number(),
    # Original protein residue number, ignoring alignment gaps
    residue_position = if_else(aa == "-", NA_integer_, cumsum(aa != "-"))
  ) %>%
  ungroup()

# ------------------------------------------------------------------------------
# 3. Protein order + vertical rank: matches the Figure 5b/5c ordering
# (species, then protein length, then peptide start position), so panels 5c
# and 5d show proteins/peptides in the same order.
# ------------------------------------------------------------------------------
# Species with more than one protein get labelled "Species.1", "Species.2",
# ... in length order (shortest protein first).
raw_protein_lengths <- pep_flag %>%
  rename(protein_id = prot_name) %>%
  select(protein_id, species = species_new, len_seq) %>%
  distinct()

dup_lengths <- raw_protein_lengths %>% count(protein_id) %>% filter(n > 1)
if (nrow(dup_lengths) > 0) {
  warning(
    "More than one (species, length) combination recorded for: ",
    paste(dup_lengths$protein_id, collapse = ", ")
  )
}

# Same arrange keys as pep_flag_print (Figure 5b/5c table + alignment order):
# species, protein length, then peptide start position. The first occurrence
# of each protein under that ordering gives the protein order used here, so
# Figure 5d's protein tracks line up with Figure 5c's peptide order.
protein_order <- pep_flag %>%
  arrange(species_new, len_seq, pos) %>%
  distinct(prot_name) %>%
  pull(prot_name)

protein_positions <- raw_protein_lengths %>%
  mutate(protein_id = factor(protein_id, levels = protein_order)) %>%
  arrange(protein_id) %>%
  mutate(protein_id = as.character(protein_id)) %>%
  group_by(species) %>%
  mutate(
    species_n = row_number(),
    species_total = n(),
    species_label = if_else(
      species_total > 1,
      paste0(species, ".", species_n),
      species
    )
  ) %>%
  ungroup() %>%
  # Rank only (1 = first in protein_order) -- converted to an actual y
  # position inside plot_flagellin_alignment(), where protein_spacing is
  # set, so the same spacing can be reused/changed without recomputing
  # everything above.
  mutate(protein_rank = row_number())

alignment_plot <- alignment_df %>%
  left_join(protein_positions, by = "protein_id")

# ------------------------------------------------------------------------------
# 4. Convert 0-based peptide coordinates to 1-based, map onto alignment coords
# ------------------------------------------------------------------------------
pep_flag_plot <- pep_flag %>%
  mutate(pos_start = pos + 1, pos_end = pos + nchar(aa_seq))

coord_lookup <- alignment_df %>%
  filter(!is.na(residue_position)) %>%
  select(protein_id, residue_position, alignment_position)

peptides_plot <- pep_flag_plot %>%
  rename(protein_id = prot_name) %>%
  select(
    feature, species, protein_id, aa_seq, pos_start, pos_end,
    p_raw, group1, group2, percent1, percent2
  ) %>%
  rowwise() %>%
  mutate(residue_position = list(seq(pos_start, pos_end))) %>%
  ungroup() %>%
  unnest_longer(residue_position) %>%
  left_join(coord_lookup, by = c("protein_id", "residue_position")) %>%
  group_by(
    feature, species, protein_id, aa_seq, pos_start, pos_end,
    p_raw, group1, group2, percent1, percent2
  ) %>%
  summarise(
    aligned_start = min(alignment_position, na.rm = TRUE),
    aligned_end   = max(alignment_position, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species = gsub(" (ex Arizal et al. 2022)", "", species, fixed = TRUE)) %>%
  left_join(protein_positions %>% select(protein_id, protein_rank), by = "protein_id")

# ------------------------------------------------------------------------------
# 5. Significance stars, colours and peptide labels
# ------------------------------------------------------------------------------
peptides_plot <- peptides_plot %>%
  mutate(
    significance = case_when(
      p_raw < 0.0001 ~ "****",
      p_raw < 0.001  ~ "***",
      p_raw < 0.01   ~ "**",
      p_raw < 0.05   ~ "*",
      TRUE           ~ ""
    ),
    peptide_significant = if_else(p_raw < 0.05, "Significant", "Not significant"),
    feature_plot = sub("^agilent_", "a_", feature),
    group1_plot = case_when(
      group1 == "R_T0"  ~ "R",
      group1 == "NR_T0" ~ "NR",
      TRUE              ~ group1
    ),
    group2_plot = case_when(
      group2 == "R_T0"  ~ "R",
      group2 == "NR_T0" ~ "NR",
      TRUE              ~ group2
    ),
    peptide_label = paste0(
      feature_plot,
      " (", group1_plot, ": ", round(percent1, 1), "%, ",
      group2_plot, ": ", round(percent2, 1), "%)"
    )
  )

# ------------------------------------------------------------------------------
# 6. Continuous non-gap alignment blocks per protein (for the backbone lines)
# ------------------------------------------------------------------------------
alignment_blocks <- alignment_plot %>%
  arrange(protein_id, alignment_position) %>%
  group_by(protein_id) %>%
  mutate(
    is_residue = aa != "-",
    block = cumsum(is_residue != dplyr::lag(is_residue, default = FALSE))
  ) %>%
  filter(is_residue) %>%
  group_by(protein_id, protein_rank, block) %>%
  summarise(
    start = min(alignment_position),
    end = max(alignment_position),
    .groups = "drop"
  )

max_alignment <- max(alignment_df$alignment_position, na.rm = TRUE)

# ------------------------------------------------------------------------------
# 7. Plotting function -- full (labelled) and minimal versions
# ------------------------------------------------------------------------------
# minimal = TRUE drops the peptide ID/percentage labels, the species/protein
# y-axis labels and the protein-length column, leaving only the aligned
# protein backbones and the peptides mapped by significance.
#
# Vertical layout is fully parameterised, in one place, via three arguments:
#   - protein_spacing:  distance between two consecutive protein backbones.
#                        This alone sets the total plot height/scale.
#   - peptide_gap:      distance between a protein's backbone and its first
#                        (bottom-most) peptide row
#   - peptide_spacing:  distance between stacked peptides mapped to the same
#                        protein
#
# One full protein_spacing's worth of headroom is always reserved above every
# protein (including the top-most one) for its peptides, so peptide_gap and
# peptide_spacing only reposition peptides WITHIN that already-reserved
# space -- they never change the total y-range the plot needs. That means you
# can freely increase either without the figure growing: the ggsave()
# width/height below never need to change to fit a bigger gap. (Just keep
# peptide_gap + (max stack levels - 1) * peptide_spacing under
# protein_spacing, or peptides will run into the protein track above.)
#
# Peptide sub-spacing (peptide_gap/peptide_spacing) defaults tighter for the
# minimal version, since there's no long label text to make room for.
plot_flagellin_alignment <- function(minimal = FALSE,
                                     protein_spacing = 3,
                                     peptide_gap = if (minimal) 1.0 else 0.7,
                                     peptide_spacing = if (minimal) 0.9 else 1.2) {

  # protein_rank (1 = first protein in protein_order) -> an actual y
  # coordinate, using whatever protein_spacing was passed in. Rank 1 is
  # drawn at the top (highest y), matching the original top-to-bottom order.
  # Note the "- rank" (not "- rank + 1"): this leaves exactly one
  # protein_spacing of empty headroom above the top-most protein, which is
  # what makes peptide_gap/peptide_spacing size-neutral (see note above).
  n_proteins <- max(protein_positions$protein_rank)
  rank_to_y <- function(rank) (n_proteins - rank) * protein_spacing

  local_protein_positions <- protein_positions %>%
    mutate(y = rank_to_y(protein_rank))

  local_alignment_blocks <- alignment_blocks %>%
    mutate(y = rank_to_y(protein_rank))

  local_peptides <- peptides_plot %>%
    mutate(y = rank_to_y(protein_rank)) %>%
    group_by(protein_id) %>%
    arrange(desc(aligned_start), .by_group = TRUE) %>%
    mutate(
      peptide_level = row_number(),
      peptide_y = y + peptide_gap + (peptide_level - 1) * peptide_spacing
    ) %>%
    ungroup()

  p <- ggplot() +
    # Protein alignment blocks with >= 2 residues
    geom_segment(
      data = local_alignment_blocks %>% filter(start != end),
      aes(x = start, xend = end, y = y, yend = y),
      linewidth = 1.5, lineend = "butt"
    ) +
    # Single-residue protein blocks
    geom_segment(
      data = local_alignment_blocks %>% filter(start == end),
      aes(x = start - 0.35, xend = end + 0.35, y = y, yend = y),
      linewidth = 1.5, lineend = "butt"
    ) +
    # Peptides as horizontal lines, coloured by significance
    geom_segment(
      data = local_peptides,
      aes(x = aligned_start, xend = aligned_end, y = peptide_y, yend = peptide_y,
          colour = peptide_significant),
      linewidth = 2.3, alpha = 1, lineend = "butt"
    ) +
    # Significance stars inside peptide lines
    geom_text(
      data = local_peptides %>% filter(significance != ""),
      aes(x = (aligned_start + aligned_end) / 2, y = peptide_y, label = significance),
      family = "Arial", fontface = "bold", size = 7, vjust = 0.75
    )

  if (!minimal) {
    p <- p +
      # Peptide ID + group percentages to the right of each peptide
      geom_text(
        data = local_peptides,
        aes(x = aligned_end, y = peptide_y, label = peptide_label),
        family = "Arial", size = 13 / ggplot2::.pt, hjust = -0.05, vjust = 0.1
      ) +
      # Protein lengths, right of the alignment, with a header
      geom_text(
        data = local_protein_positions,
        aes(x = max_alignment + 20, y = y, label = len_seq),
        family = "Arial", size = 14 / ggplot2::.pt, hjust = -1.1, vjust = 0.5
      ) +
      annotate(
        "text", x = max_alignment + 20, y = max(local_protein_positions$y) + 1.5,
        label = "Length (aa)", family = "Arial", size = 14 / ggplot2::.pt,
        hjust = 0, vjust = -0.5
      )
  }

  p <- p +
    scale_colour_manual(
      values = c("Significant" = "#59A14F", "Not significant" = "#59A14F"),
      guide = "none"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.01, if (minimal) 0.03 else 0.20))) +
    labs(x = "Alignment position", y = NULL) +
    theme_classic(base_size = 14, base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", size = 14),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(family = "Arial", size = 14),
      axis.title.x = element_text(family = "Arial", size = 14, margin = margin(t = 8)),
      plot.margin = margin(t = 10, r = if (minimal) 10 else 20, b = 10, l = 10)
    )

  if (minimal) {
    p <- p +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
      theme(axis.text.y = element_blank())
  } else {
    p <- p +
      scale_y_continuous(
        breaks = local_protein_positions$y,
        labels = local_protein_positions$species_label,
        expand = expansion(mult = c(0.02, 0.03))
      ) +
      theme(axis.text.y = element_text(family = "Arial", size = 14))
  }

  p
}

# ------------------------------------------------------------------------------
# 8. Build and save the two panels
# ------------------------------------------------------------------------------
# Full, labelled version (now the supplementary panel)
p_5d_full <- plot_flagellin_alignment(minimal = FALSE)
ggsave(
  "results/alignments/figure_5d_supp.pdf",
  plot = p_5d_full, width = 9, height = 9, units = "in", device = cairo_pdf
)

# Minimal version: backbones + peptides + significance only, no text labels
# (this is now the main figure_5d panel)
p_5d <- plot_flagellin_alignment(minimal = TRUE)
ggsave(
  "results/alignments/figure_5d.pdf",
  # No long label text to make room for, so a narrow page works; sized to
  # the target print dimensions for this panel.
  plot = p_5d, width = 4, height = 5, units = "in", device = cairo_pdf
)

# ==============================================================================
# FIGURE 5h -- EBV (EBNA-1): protein alignment + peptide mapping
# ==============================================================================
# ------------------------------------------------------------------------------
# 1. Filter for EBNA-1 only, convert coordinates, add labels
# ------------------------------------------------------------------------------
pep_ebna1 <- pep_ebv %>%
  filter(uniblast_protein_name == "Epstein-Barr nuclear antigen 1")

peptides_plot <- pep_ebna1 %>%
  mutate(pos_start = pos + 1, pos_end = pos + nchar(aa_seq)) %>%
  # Add Bourgonje et al. peptide for comparison
  add_row(
    feature = "Bourgonje et al. 2026",
    pos_start = 404, pos_end = 448, len_seq = 641, p_raw = 2
  ) %>%
  mutate(
    significance = case_when(
      p_raw < 0.0001 ~ "****",
      p_raw < 0.001  ~ "***",
      p_raw < 0.01   ~ "**",
      p_raw < 0.05   ~ "*",
      TRUE           ~ ""
    ),
    peptide_significant = case_when(
      p_raw < 0.05 ~ "Significant",
      p_raw == 2   ~ "Bourgonje 2026",
      TRUE         ~ "Not significant"
    ),
    feature_plot = case_when(
      str_detect(feature, "^agilent_") ~ sub("^agilent_", "a_", feature),
      str_detect(feature, "^twist_")   ~ sub("^twist_", "t_", feature),
      TRUE                             ~ feature
    ),
    group1_plot = case_when(
      group1 == "R_T0"  ~ "R",
      group1 == "NR_T0" ~ "NR",
      TRUE              ~ group1
    ),
    group2_plot = case_when(
      group2 == "R_T0"  ~ "R",
      group2 == "NR_T0" ~ "NR",
      TRUE              ~ group2
    ),
    peptide_label = paste0(
      feature_plot,
      " (", group1_plot, ": ", round(percent1, 1), "%, ",
      group2_plot, ": ", round(percent2, 1), "%)"
    ),
    # The comparison peptide keeps its citation as the label, not a % string
    peptide_label = if_else(feature == "Bourgonje et al. 2026", feature, peptide_label)
  )

# Sorted by start position -- matches the Figure 5f table ordering
peptides_plot <- peptides_plot %>% arrange(pos_start, pos_end)

protein_length <- unique(peptides_plot$len_seq)
protein_label  <- "EBNA-1"
protein_y <- 0

# ------------------------------------------------------------------------------
# 2. Plotting function
# ------------------------------------------------------------------------------
# minimal = TRUE drops the peptide ID/percentage labels and the protein
# length annotation, but keeps the "EBNA-1" protein label. Peptide spacing
# defaults tighter for the minimal version.
plot_ebna1_alignment <- function(minimal = FALSE,
                                 peptide_spacing = if (minimal) 0.12 else 0.2,
                                 protein_peptide_gap = if (minimal) 0.15 else 0.2) {

  local_peptides <- peptides_plot %>%
    arrange(desc(pos_start), desc(pos_end)) %>%
    mutate(
      peptide_level = row_number(),
      peptide_y = protein_y + protein_peptide_gap + (peptide_level - 1) * peptide_spacing
    )

  x_right <- protein_length + if (minimal) 40 else 120

  p <- ggplot() +
    # Protein backbone
    geom_segment(
      aes(x = 1, xend = protein_length, y = protein_y, yend = protein_y),
      linewidth = 1.5, lineend = "butt"
    ) +
    # Peptide lines, coloured by significance
    geom_segment(
      data = local_peptides,
      aes(x = pos_start, xend = pos_end, y = peptide_y, yend = peptide_y,
          colour = peptide_significant),
      linewidth = 2.3, alpha = 1, lineend = "butt"
    ) +
    # Significance stars
    geom_text(
      data = local_peptides %>% filter(significance != ""),
      aes(x = (pos_start + pos_end) / 2, y = peptide_y, label = significance),
      family = "Arial", fontface = "bold", size = 7, vjust = 0.75
    ) +
    # Protein name, always kept (even in the minimal version)
    annotate(
      "text", x = 1, y = protein_y, label = protein_label,
      family = "Arial", size = 18 / ggplot2::.pt, hjust = 1.15, vjust = 0.5
    )

  if (!minimal) {
    p <- p +
      geom_text(
        data = local_peptides,
        aes(x = pos_end, y = peptide_y, label = peptide_label),
        family = "Arial", size = 17 / ggplot2::.pt, hjust = -0.08, vjust = 0.1
      ) +
      annotate(
        "text", x = protein_length, y = protein_y,
        label = paste0(protein_length, " aa"),
        family = "Arial", size = 18 / ggplot2::.pt, hjust = -0.25, vjust = 0.5
      )
  }

  p <- p +
    scale_colour_manual(
      values = c(
        "Significant" = "#73429B",
        "Not significant" = "#73429B",
        "Bourgonje 2026" = "#B07AA1"
      ),
      guide = "none"
    ) +
    scale_x_continuous(
      breaks = seq(0, ceiling(protein_length / 100) * 100, by = 100),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_continuous(breaks = NULL, expand = expansion(mult = c(0.05, 0.05))) +
    coord_cartesian(xlim = c(0, x_right), clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 18, base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", size = 18),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text = element_blank(),
      plot.margin = margin(t = 10, r = if (minimal) 40 else 180, b = 10, l = 100)
    )

  p
}

# ------------------------------------------------------------------------------
# 3. Build and save the panel
# ------------------------------------------------------------------------------
n_peptides <- nrow(peptides_plot)
p_5h <- plot_ebna1_alignment(
  minimal = FALSE,
  peptide_spacing = 0.12,
  protein_peptide_gap = 0.15
)
ggsave(
  "results/alignments/figure_5h.pdf",
  plot = p_5h, width = 10, height = max(3, 1.5 + n_peptides * 0.1),
  units = "in", device = cairo_pdf
)
