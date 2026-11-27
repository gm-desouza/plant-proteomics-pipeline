# ==============================================================================
# 08_chl_photo_seasonal_combined.R
# Figura 4 Unificada: Plasticidade Sazonal Bidirecional + Decomposição de Proteoformas
# ==============================================================================

library(tidyverse)

base_dir   <- "C:/Users/Guilherme/PhD/01.Data.Analysis"
base_stats <- file.path(base_dir, "04.out.procd/chl/01.quant.stats/")
out_fig    <- file.path(base_dir, "04.out.procd/chl/03.figures/")

# Carrega paleta oficial (#248A5B Folha, #8C5234 Casca, #1D4ED8 Fotoquímica, #D97706 Calvin)
source(file.path(base_dir, "02.scripts/00_palette_theme.R"))

leaf_df  <- readr::read_tsv(file.path(base_stats, "chl_leaf_svw_all_20261119.tsv"), show_col_types = FALSE)
bark_df  <- readr::read_tsv(file.path(base_stats, "chl_bark_svw_all_20261119.tsv"), show_col_types = FALSE)
annot_df <- readr::read_tsv(file.path(base_stats, "chl_pathways_uniprot_71139_20261119.tsv"), show_col_types = FALSE)

photo_meta <- annot_df %>%
  dplyr::filter(!is.na(Pathway_Group)) %>%
  dplyr::select(Protein.Names, Genes, First.Protein.Description, Pathway_Group, Subpathway) %>%
  dplyr::distinct(Protein.Names, .keep_all = TRUE)

# Ordem de cima para baixo idêntica à Figura 3 (Etapa Fotoquímica no topo, Calvin na base)
sub_labels <- c(
  "LHC_Antenna"              = "Antena Coletora (LHC)",
  "Photosystem_II_OEC"       = "PSII & Complexo OEC",
  "Photosystem_I"            = "Fotossistema I (PSI)",
  "Electron_Transport_Chain" = "Cadeia Transporte Elétrons",
  "Other_Photochemical"      = "ATP Sintase / Outros Fotoq.",
  "RuBisCO_Carboxylation"    = "Carboxilação (RuBisCO)",
  "Reduction_Phase"          = "Fase de Redução (GAPDH/PGK)",
  "RuBP_Regeneration"        = "Regeneração de RuBP"
)

sub_order <- names(sub_labels)

# 1. Identificar DAPs sazonais (|logFC| >= 0.585 & FDR < 0.05) e status compartilhado/exclusivo
df_daps <- photo_meta %>%
  dplyr::filter(Subpathway %in% sub_order) %>%
  dplyr::left_join(
    leaf_df %>% dplyr::select(Protein.Names, logFC_Leaf = logFC, FDR_Leaf = adj.P.Val),
    by = "Protein.Names"
  ) %>%
  dplyr::left_join(
    bark_df %>% dplyr::select(Protein.Names, logFC_Bark = logFC, FDR_Bark = adj.P.Val),
    by = "Protein.Names"
  ) %>%
  dplyr::mutate(
    dap_leaf_dir = dplyr::case_when(
      !is.na(FDR_Leaf) & FDR_Leaf < 0.05 & logFC_Leaf >= 0.585  ~ "Verão",
      !is.na(FDR_Leaf) & FDR_Leaf < 0.05 & logFC_Leaf <= -0.585 ~ "Inverno",
      TRUE ~ NA_character_
    ),
    dap_bark_dir = dplyr::case_when(
      !is.na(FDR_Bark) & FDR_Bark < 0.05 & logFC_Bark >= 0.585  ~ "Verão",
      !is.na(FDR_Bark) & FDR_Bark < 0.05 & logFC_Bark <= -0.585 ~ "Inverno",
      TRUE ~ NA_character_
    ),
    is_shared_dap    = !is.na(dap_leaf_dir) & !is.na(dap_bark_dir),
    Subpathway_Label = factor(sub_labels[Subpathway], levels = rev(sub_labels[sub_order]))
  )

df_long <- dplyr::bind_rows(
  df_daps %>%
    dplyr::filter(!is.na(dap_leaf_dir)) %>%
    dplyr::transmute(
      Subpathway_Label,
      Tecido     = "Folha",
      Dir_Raw    = dap_leaf_dir,
      Composicao = ifelse(is_shared_dap, "Compartilhadas (Folha + Casca)", "Exclusivas da Folha")
    ),
  df_daps %>%
    dplyr::filter(!is.na(dap_bark_dir)) %>%
    dplyr::transmute(
      Subpathway_Label,
      Tecido     = "Casca",
      Dir_Raw    = dap_bark_dir,
      Composicao = ifelse(is_shared_dap, "Compartilhadas (Folha + Casca)", "Exclusivas da Casca")
    )
) %>%
  dplyr::mutate(
    Tecido  = factor(Tecido, levels = c("Folha", "Casca")),
    Direcao = factor(
      ifelse(Dir_Raw == "Inverno", "Maior no Inverno", "Maior no Verão"),
      levels = c("Maior no Inverno", "Maior no Verão")
    ),
    Composicao = factor(
      Composicao,
      levels = c("Exclusivas da Folha", "Exclusivas da Casca", "Compartilhadas (Folha + Casca)")
    )
  )

# 2. Contagens internas (empilhadas) e totais externos por direção
df_bars <- df_long %>%
  dplyr::count(Subpathway_Label, Tecido, Direcao, Composicao, name = "N") %>%
  dplyr::mutate(
    N_signed = ifelse(Direcao == "Maior no Inverno", -N, N)
  )

df_totals <- df_bars %>%
  dplyr::group_by(Subpathway_Label, Tecido, Direcao) %>%
  dplyr::summarise(
    Total        = sum(N),
    Total_signed = sum(N_signed),
    .groups      = "drop"
  )

df_bg <- tibble::tibble(
  Tecido    = factor(c("Folha", "Casca"), levels = c("Folha", "Casca")),
  cor_fundo = c(unname(pal_tissue["Folha"]), unname(pal_tissue["Casca"]))
)

# 3. Paleta luminosa: Compartilhadas = fusão harmônica (oliva-musgo) entre Folha e Casca
cor_folha_leve    <- "#2E9E6B"
cor_casca_leve    <- "#A66341"
cor_compart_fusao <- "#6F8347"

cores_comp <- c(
  "Exclusivas da Folha"            = cor_folha_leve,
  "Compartilhadas (Folha + Casca)" = cor_compart_fusao,
  "Exclusivas da Casca"            = cor_casca_leve
)

# Vetor de cores do eixo Y (de baixo para cima: 3 Calvin em âmbar, 5 Fotoquímica em azul)
cores_eixo_y <- c(
  rep(unname(pal_pathway["Ciclo de Calvin-Benson"]), 3),
  rep(unname(pal_pathway["Etapa Fotoquímica"]), 5)
)

# 4. Plotagem Unificada (sem faixa lateral direita, apenas eixo Y colorido)
p_fig4 <- ggplot(df_bars, aes(x = N_signed, y = Subpathway_Label)) +
  geom_rect(
    data = df_bg,
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
    fill = df_bg$cor_fundo,
    alpha = 0.05, inherit.aes = FALSE
  ) +
  # Linha horizontal tracejada separando Etapa Fotoquímica (topo) de Calvin-Benson (base)
  geom_hline(yintercept = 3.5, linetype = "dashed", color = "#CBD5E1", linewidth = 0.5) +
  geom_col(
    aes(fill = Composicao, alpha = Direcao),
    width = 0.64, color = "#4B5563", linewidth = 0.25
  ) +
  geom_vline(xintercept = 0, color = "#1F2937", linewidth = 0.65) +
  geom_text(
    aes(label = ifelse(N >= 2, N, "")),
    position = position_stack(vjust = 0.5),
    color = "white", fontface = "bold", size = 3.0
  ) +
  geom_text(
    data = df_totals,
    aes(
      x     = Total_signed,
      y     = Subpathway_Label,
      label = Total,
      hjust = ifelse(Total_signed < 0, 1.25, -0.25)
    ),
    color = "#1F2937", fontface = "bold", size = 3.2
  ) +
  facet_wrap(~ Tecido, ncol = 2) +
  scale_x_continuous(
    limits = c(-12, 22),
    breaks = c(-10, 0, 10, 20),
    labels = function(x) abs(x)
  ) +
  scale_fill_manual(
    values = cores_comp,
    breaks = c("Exclusivas da Folha", "Compartilhadas (Folha + Casca)", "Exclusivas da Casca"),
    name   = "Composição:"
  ) +
  scale_alpha_manual(
    values = c("Maior no Inverno" = 0.48, "Maior no Verão" = 0.94),
    name   = "Direção:"
  ) +
  guides(
    alpha = guide_legend(
      order = 1,
      override.aes = list(fill = "#6B7280", color = "#4B5563")
    ),
    fill = guide_legend(
      order = 2,
      override.aes = list(alpha = 0.94)
    )
  ) +
  labs(
    x = "Total de DAPs (\u2190 Inverno  |  Ver\u00e3o \u2192)",
    y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "#F3F4F6", color = "#9CA3AF", linewidth = 0.45),
    strip.text       = element_text(face = "bold", size = 10, color = "#111827"),
    axis.title.x     = element_text(face = "bold", size = 9.5, color = "#111827", margin = margin(t = 7)),
    axis.text.x      = element_text(size = 8.8, color = "#374151"),
    axis.text.y      = element_text(size = 9.0, face = "bold", color = cores_eixo_y),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.30),
    legend.position  = "bottom",
    legend.box       = "horizontal",
    legend.title     = element_text(face = "bold", size = 8.5),
    legend.text      = element_text(size = 8.0),
    legend.key.size  = unit(0.42, "cm"),
    legend.spacing.x = unit(0.25, "cm"),
    plot.margin      = margin(t = 8, r = 12, b = 8, l = 8)
  )

ggsave(
  filename = file.path(out_fig, "chl_fig4_photo_seasonal.png"),
  plot     = p_fig4,
  width    = 10.8,
  height   = 5.6,
  dpi      = 600,
  bg       = "white"
)

ggsave(
  filename = file.path(out_fig, "chl_fig4_photo_seasonal.pdf"),
  plot     = p_fig4,
  width    = 10.8,
  height   = 5.6
)

message("Figura 4 finalizada exatamente no padrão da Figura 3!")