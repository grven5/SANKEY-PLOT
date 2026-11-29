# SANKEY-PLOT

```r
# ============================================================
# Sankey (Gene -> Pathway) + Lollipop Fold Enrichment
# ============================================================

# ---------- 0. Paket ----------
pkgs <- c("dplyr", "tidyr", "ggplot2", "stringr", "tibble",
          "ggalluvial", "RColorBrewer", "patchwork", "ggrepel")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, repos = "https://cloud.r-project.org")

library(dplyr); library(tidyr); library(ggplot2); library(stringr)
library(tibble); library(ggalluvial); library(RColorBrewer)
library(patchwork); library(ggrepel)

# ---------- PENGATURAN (SEMUA FONT DALAM PT) ----------
fig_w <- 13; fig_h <- 9            # ukuran gambar (inci)
pt_gene       <- 11                # font nama gen
pt_pathway    <- 12                # font nama pathway
pt_axis_num   <- 13                # angka sumbu x
pt_axis_ttl   <- 14                # judul sumbu x
pt_legend     <- 12                # angka legenda
pt_legend_t   <- 13                # judul legenda
box_w         <- 0.05              # lebar kotak (kecil = ramping)
flow_alpha    <- 0.40              # transparansi aliran
dot_range     <- c(4, 11)          # ukuran dot terkecil & terbesar
line_width    <- 1.5               # tebal garis lollipop
border_width  <- 1                 # tebal kotak panel
wrap_width    <- 30                # lebar bungkus nama pathway
panel_ratio   <- c(3, 1.1)         # Sankey : lollipop

mm <- function(pt) pt / ggplot2::.pt   # konversi pt -> mm untuk geom_text

# ---------- 1. Data KEGG ----------
df <- tribble(
  ~Pathway, ~FDR, ~Fold, ~Genes,
  "Acute myeloid leukemia", 2.01e-09, 54.42, "AKT1 MTOR HRAS PIM1 MAP2K1 MAP2K2 RELA",
  "Central carbon metabolism in cancer", 2.01e-09, 52.12, "AKT1 MTOR HK2 HRAS MAP2K1 MAP2K2 SLC2A1",
  "Chronic myeloid leukemia", 2.78e-09, 48.06, "CDK4 AKT1 HDAC1 HRAS MAP2K1 MAP2K2 RELA",
  "Prostate cancer", 4.07e-11, 44.89, "AKT1 FOLH1 MTOR HRAS HSP90AB1 MMP9 MAP2K1 MAP2K2 RELA",
  "Endocrine resistance", 7.15e-10, 44.06, "CDK4 AKT1 MTOR HRAS MMP9 MAPK9 MAP2K1 MAP2K2",
  "ErbB signaling pathway", 3.91e-09, 43.54, "PAK4 AKT1 MTOR HRAS MAPK9 MAP2K1 MAP2K2",
  "AGE-RAGE signaling pathway in diabetic complications", 8.12e-10, 41.88, "CDK4 AGTR1 AKT1 F3 HRAS PIM1 MAPK9 RELA",
  "T cell receptor signaling pathway", 2.01e-09, 34.95, "CDK4 PAK4 AKT1 HRAS MAPK9 MAP2K1 MAP2K2 RELA",
  "Sphingolipid signaling pathway", 2.29e-09, 33.84, "CTSD AKT1 HRAS MAPK9 MAP2K1 MAP2K2 RELA ROCK1",
  "HIF-1 signaling pathway", 2.11e-08, 33.64, "AKT1 MTOR HK2 MAP2K1 MAP2K2 RELA SLC2A1",
  "Apoptosis", 3.68e-09, 30.87, "CTSD AKT1 HRAS MAPK9 MAP2K1 MAP2K2 RELA CASP6",
  "Insulin signaling pathway", 3.68e-09, 30.65, "AKT1 FASN MTOR HK2 HRAS MAPK9 MAP2K1 MAP2K2",
  "Cellular senescence", 8.12e-09, 26.94, "CDK4 AKT1 MTOR HRAS MAP2K1 MAP2K2 RELA CDK1",
  "Human immunodeficiency virus 1 infection", 3.74e-09, 22.34, "PAK4 AKT1 MTOR HRAS MAPK9 MAP2K1 MAP2K2 RELA CDK1",
  "Pathways in cancer", 5.66e-12, 14.88, "CDK4 AGTR1 AKT1 MTOR HDAC1 HRAS HSP90AB1 MMP9 PIM1 MAPK9 MAP2K1 MAP2K2 RELA ROCK1 SLC2A1"
)

# ---------- 2. Hitung nGenes & -log10(FDR) ----------
df <- df %>%
  mutate(Pathway = str_wrap(Pathway, width = wrap_width),
         nGenes  = str_count(Genes, "\\S+"),
         logFDR  = -log10(FDR))

long_df <- df %>%
  separate_rows(Genes, sep = " ") %>%
  rename(Gene = Genes) %>%
  mutate(Gene = trimws(Gene))

# ---------- 3. Urutan ----------
path_levels <- df %>% arrange(desc(Fold)) %>% pull(Pathway)
path_rank   <- setNames(seq_along(path_levels), path_levels)

gene_levels <- long_df %>%
  mutate(r = path_rank[Pathway]) %>%
  group_by(Gene) %>%
  summarise(bary = mean(r), n = n(), .groups = "drop") %>%
  arrange(bary, desc(n)) %>%
  pull(Gene)

long_df <- long_df %>%
  mutate(Gene    = factor(Gene, levels = gene_levels),
         Pathway = factor(Pathway, levels = path_levels))

# ---------- 4. Warna ----------
set.seed(123)
gene_cols <- setNames(
  sample(colorRampPalette(c(brewer.pal(9, "Set1"), brewer.pal(8, "Dark2"),
                            brewer.pal(8, "Set2")))(length(gene_levels))),
  gene_levels)
path_cols <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(path_levels)),
  path_levels)
all_cols <- c(gene_cols, path_cols)

total_flow <- nrow(long_df)

# ---------- 5. Sankey dasar ----------
# expand kiri (0.45) dibuat lebar supaya label gen tidak terpotong
p_base <- ggplot(long_df, aes(axis1 = Gene, axis2 = Pathway)) +
  geom_alluvium(aes(fill = Pathway), width = box_w, alpha = flow_alpha, knot.pos = 0.4) +
  geom_stratum(aes(fill = after_stat(stratum)), width = box_w, color = NA) +
  scale_x_discrete(limits = c("Gene", "Pathway"),
                   expand = expansion(add = c(0.45, 0.1))) +
  scale_y_continuous(limits = c(-1, total_flow + 1), expand = c(0, 0)) +
  scale_fill_manual(values = all_cols) +
  theme_void() +
  theme(legend.position = "none",
        plot.margin = margin(t = 10, r = 5, b = 10, l = 5))

# ---------- 6. Posisi kotak ----------
b <- ggplot_build(p_base)
strata <- b$data[[2]] %>%
  transmute(x = as.numeric(x), label = as.character(stratum),
            y = (ymin + ymax) / 2)

gene_lab <- strata %>% filter(x == 1) %>% mutate(xl = x - box_w / 2 - 0.02)
path_lab <- strata %>% filter(x == 2) %>% mutate(xl = x - box_w / 2 - 0.02)

# ---------- 7. Sankey + label ----------
p_sankey <- p_base +
  geom_text_repel(data = gene_lab, aes(x = xl, y = y, label = label),
                  inherit.aes = FALSE, direction = "y", hjust = 1,
                  size = mm(pt_gene), colour = "black",
                  segment.colour = "grey50", segment.size = 0.3,
                  min.segment.length = 0.2, box.padding = 0.05,
                  point.padding = 0, max.overlaps = Inf,
                  xlim = c(-Inf, Inf), seed = 1) +
  geom_text(data = path_lab, aes(x = xl, y = y, label = label),
            inherit.aes = FALSE, hjust = 1,
            size = mm(pt_pathway), colour = "black", lineheight = 0.9) +
  coord_cartesian(clip = "off")

# ---------- 8. Lollipop ----------
dot_df <- df %>% left_join(path_lab %>% select(Pathway = label, y), by = "Pathway")

p_dot <- ggplot(dot_df, aes(x = Fold, y = y)) +
  geom_segment(aes(x = 0, xend = Fold, yend = y, colour = logFDR),
               linewidth = line_width) +
  geom_point(aes(size = nGenes, colour = logFDR)) +
  scale_colour_gradientn(colours = c("blue", "purple", "red"),
                         name = "-log10(FDR)") +
  scale_size_continuous(range = dot_range, name = "N. of Genes",
                        breaks = sort(unique(dot_df$nGenes))) +
  scale_y_continuous(limits = c(-1, total_flow + 1), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, NA), breaks = c(0, 20, 40),
                     expand = expansion(mult = c(0, 0.08))) +
  guides(size   = guide_legend(order = 1, override.aes = list(colour = "black")),
         colour = guide_colourbar(order = 2)) +
  labs(x = "Fold Enrichment", y = NULL) +
  theme_bw(base_size = 14) +
  theme(panel.grid   = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA,
                                    linewidth = 0.5),   # <<< tebal garis keempat sisi
        axis.line    = element_blank(),                 # garis sumbu bawaan dimatikan (supaya tidak dobel)
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x  = element_text(size = pt_axis_num, colour = "black",
                                    margin = margin(t = 4)),
        axis.title.x = element_text(size = pt_axis_ttl, colour = "black",
                                    margin = margin(t = 6)),
        axis.ticks.x = element_line(colour = "black", linewidth = 0.5),
        axis.ticks.length.x = unit(0.15, "cm"),
        legend.text  = element_text(size = pt_legend, colour = "black"),
        legend.title = element_text(size = pt_legend_t, colour = "black"),
        legend.key.size = unit(0.8, "cm"),
        plot.margin  = margin(t = 10, r = 10, b = 10, l = 0))

# ---------- 9. Gabungkan ----------
final <- p_sankey + p_dot + plot_layout(widths = panel_ratio)

# ---------- 10. Tampilkan, simpan, dan buka ----------
print(final)                                   # tampil di panel Plots RStudio

windows(width = fig_w, height = fig_h)         # jendela terpisah di Windows
print(final)

out_png <- "sankey_lollipop_KEGG_v3.png"
out_pdf <- "sankey_lollipop_KEGG_v3.pdf"
ggsave(out_png, final, width = fig_w, height = fig_h, dpi = 300, bg = "white")
ggsave(out_pdf, final, width = fig_w, height = fig_h, bg = "white")

shell.exec(normalizePath(out_png))             # buka file PNG hasil simpan
getwd()
```
