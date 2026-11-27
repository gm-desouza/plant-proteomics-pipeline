# ==============================================================================
# 06_chl_inter_photosynthesis.R
# Figura 3: Volcano Plot + Decomposição por Subcomplexos (Legenda Corrigida)
# ==============================================================================

library(tidyverse)
library(ggrepel)
library(patchwork)

base_dir <- "C:/Users/Guilherme/PhD/01.Data.Analysis"
base     <- file.path(base_dir, "04.out.procd/chl/01.quant.stats/")
out_dir  <- file.path(base_dir, "04.out.procd/chl/03.figures/")

# Carrega paleta oficial (#1D4ED8 Etapa Fotoquímica, #D97706 Ciclo de Calvin-Benson)
source(file.path(base_dir, "02.scripts/00_palette_theme.R"))

inter <- readr::read_tsv(file.path(base, "chl_inter_tissue_all_20261119.tsv"), show_col_types = FALSE)
photo <- readr::read_tsv(file.path(base, "chl_photosynthesis_stats_20261119.tsv"), show_col_types = FALSE)

cor_fotoquimica <- unname(pal_pathway["Etapa Fotoquímica"])
cor_calvin      <- unname(pal_pathway["Ciclo de Calvin-Benson"])
pal_vias_fig3   <- pal_pathway

# 1. Integrar anotações e extrair rótulos bioquímicos limpos
df_volcano <- inter %>%
  dplyr::filter(!is.na(logFC_Overall), !is.na(adj.P.Val_Overall)) %>%
  dplyr::left_join(
    photo %>% dplyr::select(Protein.Names, Pathway, Subpathway, Protein_Description),
    by = "Protein.Names"
  ) %>%
  dplyr::mutate(
    Categoria_Volcano = dplyr::case_when(
      adj.P.Val_Overall >= 0.05 | abs(logFC_Overall) < 0.585 ~ "Não significativo",
      Pathway == "Photochemical_Pathway" ~ "Etapa Fotoquímica",
      Pathway == "Calvin_Cycle" ~ "Ciclo de Calvin-Benson",
      TRUE ~ "Outras DAPs"
    ),
    Categoria_Volcano = factor(
      Categoria_Volcano,
      levels = c("Etapa Fotoquímica", "Ciclo de Calvin-Benson", "Outras DAPs", "Não significativo")
    ),
    neg_log10_fdr  = -log10(pmax(adj.P.Val_Overall, 1e-300)),
    uniprot_prefix = stringr::str_remove(stringr::str_split_i(Protein.Names, ";", 1), "_.*"),
    gene_clean     = stringr::str_split_i(Genes, " ", 1),
    Label_Curto = dplyr::case_when(
      !is.na(gene_clean) & gene_clean != "" & !stringr::str_starts(gene_clean, "EUGRSUZ") ~ gene_clean,
      !stringr::str_starts(uniprot_prefix, "A0A") & !stringr::str_starts(uniprot_prefix, "EUGRSUZ") ~ uniprot_prefix,
      TRUE ~ stringr::str_trunc(stringr::str_remove(Protein_Description, "\\s*\\(.*"), 18)
    )
  )

top_labels <- df_volcano %>%
  dplyr::filter(Categoria_Volcano %in% c("Etapa Fotoquímica", "Ciclo de Calvin-Benson")) %>%
  dplyr::group_by(Categoria_Volcano, sign(logFC_Overall)) %>%
  dplyr::slice_max(order_by = abs(logFC_Overall) * neg_log10_fdr, n = 6) %>%
  dplyr::ungroup()

cores_volcano <- c(
  "Etapa Fotoquímica"      = cor_fotoquimica,
  "Ciclo de Calvin-Benson" = cor_calvin,
  "Outras DAPs"            = unname(pal_neutral["Outras DAPs"]),
  "Não significativo"      = unname(pal_neutral["Não significativo"])
)

# ==============================================================================
# Painel A: Volcano Plot (bolinhas da legenda 100% coloridas via scale_color_manual)
# ==============================================================================
x_lim <- max(abs(df_volcano$logFC_Overall), na.rm = TRUE) * 1.05
y_max <- max(df_volcano$neg_log10_fdr, na.rm = TRUE)

p_volcano <- ggplot(df_volcano, aes(x = logFC_Overall, y = neg_log10_fdr)) +
  annotate("rect", xmin = -Inf, xmax = -0.585, ymin = -Inf, ymax = Inf,
           fill = unname(pal_tissue["Casca"]), alpha = 0.15) +
  annotate("rect", xmin = 0.585, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = unname(pal_tissue["Folha"]), alpha = 0.15) +
  geom_point(
    data = df_volcano %>% dplyr::filter(Categoria_Volcano == "Não significativo"),
    aes(color = Categoria_Volcano),
    shape = 16, size = 1.2, alpha = 0.35
  ) +
  geom_point(
    data = df_volcano %>% dplyr::filter(Categoria_Volcano == "Outras DAPs"),
    aes(color = Categoria_Volcano),
    shape = 16, size = 1.5, alpha = 0.45
  ) +
  geom_point(
    data = df_volcano %>% dplyr::filter(Categoria_Volcano %in% c("Etapa Fotoquímica", "Ciclo de Calvin-Benson")),
    aes(color = Categoria_Volcano),
    shape = 16, size = 2.9, alpha = 0.95
  ) +
  geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed", color = "#4B5563", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#4B5563", linewidth = 0.4) +
  geom_text_repel(
    data = top_labels,
    aes(label = Label_Curto, color = Categoria_Volcano),
    size = 3.0, fontface = "bold", max.overlaps = 25,
    box.padding = 0.35, point.padding = 0.25, segment.size = 0.3,
    show.legend = FALSE
  ) +
  annotate("label", x = -x_lim * 0.98, y = y_max * 1.05,
           label = "\u2190 Maior na Casca", hjust = 0, size = 2.9, fontface = "bold",
           fill = alpha(unname(pal_tissue["Casca"]), 0.22),
           color = unname(pal_tissue["Casca"]), linewidth = 0.25) +
  annotate("label", x = x_lim * 0.98, y = y_max * 1.05,
           label = "Maior na Folha \u2192", hjust = 1, size = 2.9, fontface = "bold",
           fill = alpha(unname(pal_tissue["Folha"]), 0.22),
           color = unname(pal_tissue["Folha"]), linewidth = 0.25) +
  scale_x_continuous(limits = c(-x_lim, x_lim)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +
  scale_color_manual(
    values = cores_volcano,
    breaks = names(cores_volcano),
    name   = "Categorias (a, b):"
  ) +
  guides(
    color = guide_legend(
      order = 1,
      nrow  = 1,
      override.aes = list(shape = 16, size = 3.6, alpha = 1)
    )
  ) +
  labs(
    x = expression(log[2]*" Fold-Change (Folha / Casca)"),
    y = expression(-log[10]*" FDR")
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.title = element_text(face = "bold", size = 10),
    panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.25)
  )
# ==============================================================================
# Painel B: Decomposição por Subcomplexos / Módulos Funcionais
# ==============================================================================
sub_labels <- c(
  "LHC_Antenna"                   = "Antena LHC (I & II)",
  "Photosystem_II_OEC"            = "Fotossistema II & OEC",
  "Photosystem_I"                 = "Fotossistema I",
  "Electron_Transport_Chain"      = "Cadeia de Elétrons (Cyt b6f/Fd)",
  "ATP_Synthase"                  = "ATP Sintase",
  "Photochemical_Repair_Assembly" = "Reparo & Montagem PSII",
  "RuBisCO_Carboxylation"         = "Carboxilação (RuBisCO)",
  "Reduction_Phase"               = "Fase de Redução",
  "RuBP_Regeneration"             = "Regeneração de RuBP",
  "Calvin_Regulation_Assembly"    = "Regulação & Ativação (RCA)"
)

df_sub <- photo %>%
  dplyr::filter(Subpathway %in% names(sub_labels), !is.na(logFC_Inter_Overall)) %>%
  dplyr::mutate(
    Sub_Nome = factor(sub_labels[Subpathway], levels = rev(sub_labels)),
    Via_Nome = ifelse(Pathway == "Photochemical_Pathway", "Etapa Fotoquímica", "Ciclo de Calvin-Benson"),
    Sig      = ifelse(adj.P.Val_Inter_Overall < 0.05 & abs(logFC_Inter_Overall) >= 0.585, "DAP (FDR < 0,05)", "Não significativo")
  )

cores_eixo_y <- c(
  rep(cor_calvin, 4),      # 4 módulos de Calvin na base
  rep(cor_fotoquimica, 6)  # 6 módulos Fotoquímicos no topo
)

x_sub_min <- min(df_sub$logFC_Inter_Overall, na.rm = TRUE) * 1.05
x_sub_max <- max(df_sub$logFC_Inter_Overall, na.rm = TRUE) * 1.05

p_sub <- ggplot(df_sub, aes(x = logFC_Inter_Overall, y = Sub_Nome)) +
  annotate("rect", xmin = -Inf, xmax = -0.585, ymin = -Inf, ymax = Inf,
           fill = unname(pal_tissue["Casca"]), alpha = 0.15) +
  annotate("rect", xmin = 0.585, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = unname(pal_tissue["Folha"]), alpha = 0.15) +
  geom_vline(xintercept = 0, color = "#1F2937", linewidth = 0.5) +
  geom_vline(xintercept = c(-0.585, 0.585), linetype = "dotted", color = "#6B7280", linewidth = 0.4) +
  geom_boxplot(
    aes(fill = Via_Nome, color = Via_Nome),
    alpha = 0.25, outlier.shape = NA, width = 0.55, linewidth = 0.45,
    show.legend = FALSE
  ) +
  geom_jitter(
    data = df_sub %>% dplyr::filter(Sig == "Não significativo"),
    aes(color = Via_Nome, alpha = Sig),
    height = 0.16, size = 1.9
  ) +
  geom_jitter(
    data = df_sub %>% dplyr::filter(Sig == "DAP (FDR < 0,05)"),
    aes(fill = Via_Nome, alpha = Sig),
    shape = 21, color = "white", stroke = 0.35, height = 0.16, size = 2.6
  ) +
  annotate("label", x = x_sub_min, y = 10.65,
           label = "\u2190 Casca", hjust = 0, size = 2.8, fontface = "bold",
           fill = alpha(unname(pal_tissue["Casca"]), 0.22),
           color = unname(pal_tissue["Casca"]), linewidth = 0.25) +
  annotate("label", x = x_sub_max, y = 10.65,
           label = "Folha \u2192", hjust = 1, size = 2.8, fontface = "bold",
           fill = alpha(unname(pal_tissue["Folha"]), 0.22),
           color = unname(pal_tissue["Folha"]), linewidth = 0.25) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.15))) +
  scale_fill_manual(values = pal_vias_fig3, guide = "none") +
  scale_color_manual(values = pal_vias_fig3, guide = "none") +
  scale_alpha_manual(
    values = c("DAP (FDR < 0,05)" = 0.95, "Não significativo" = 0.35),
    name   = "Status (b):"
  ) +
  guides(alpha = guide_legend(
    order = 2,
    nrow = 1,
    override.aes = list(shape = 16, size = 3.4, color = "#1F2937")
  )) +
  labs(
    x = expression(log[2]*" Fold-Change (Folha / Casca)"),
    y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.title = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 8.8, face = "bold", color = cores_eixo_y),
    panel.grid.major.x = element_line(color = "#E5E7EB", linewidth = 0.25)
  )

# ==============================================================================
# União com Legenda Coletada e Centralizada no Topo
# ==============================================================================
fig3 <- (p_volcano + p_sub) +
  plot_layout(widths = c(1.05, 1), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag             = element_text(face = "bold", size = 12),
    legend.position      = "top",
    legend.justification = "center",
    legend.box           = "horizontal",
    legend.title         = element_text(face = "bold", size = 9.5, color = "#111827"),
    legend.text          = element_text(size = 9.2, color = "#1F2937"),
    legend.spacing.x     = unit(0.4, "cm")
  )

ggsave(file.path(out_dir, "chl_fig3_inter_photosynthesis.png"), fig3, width = 11.8, height = 5.4, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "chl_fig3_inter_photosynthesis.pdf"), fig3, width = 11.8, height = 5.4, device = cairo_pdf)

message("Figura 3 atualizada com bolinhas coloridas na legenda e fonte ajustada!")