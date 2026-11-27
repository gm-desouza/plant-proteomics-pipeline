# ==============================================================================
# 05_plot_fig1_pca_heatmap.R
# Figura 1: Visão Global Multivariada (PCA com Elipses Encorpadas + Heatmap Contínuo)
# ==============================================================================

library(tidyverse)
library(pheatmap)
library(patchwork)
library(ggplotify)

base_dir    <- "C:/Users/Guilherme/PhD/01.Data.Analysis"
dir_stats   <- file.path(base_dir, "04.out.procd/chl/01.quant.stats")
dir_out_fig <- file.path(base_dir, "04.out.procd/chl/03.figures")

if (!dir.exists(dir_out_fig)) dir.create(dir_out_fig, recursive = TRUE)

source(file.path(base_dir, "02.scripts/00_palette_theme.R"))

# 1. Leitura e seleção das colunas ----
arq_dados <- file.path(dir_stats, "chl_inter_tissue_all_20261119.tsv")
raw_df    <- readr::read_tsv(arq_dados, show_col_types = FALSE)

cols_amostras <- stringr::str_subset(
  colnames(raw_df),
  "^(Leaf|Bark)_(Sum|Win)_BR0[1-7]$"
)

mat_norm <- raw_df %>%
  dplyr::select(Protein.Names, dplyr::all_of(cols_amostras)) %>%
  tibble::column_to_rownames("Protein.Names") %>%
  as.matrix()

# 2. Metadados das 28 amostras ----
meta_samples <- tibble::tibble(Sample = colnames(mat_norm)) %>%
  dplyr::mutate(
    Tecido = dplyr::case_when(
      stringr::str_starts(Sample, "Leaf_") ~ "Folha",
      stringr::str_starts(Sample, "Bark_") ~ "Casca",
      TRUE ~ "Desconhecido"
    ),
    Estacao = dplyr::case_when(
      stringr::str_detect(Sample, "_Sum_") ~ "Verão",
      stringr::str_detect(Sample, "_Win_") ~ "Inverno",
      TRUE ~ "Desconhecido"
    ),
    Grupo = factor(
      paste0(Tecido, " - ", Estacao),
      levels = c("Folha - Inverno", "Folha - Verão", "Casca - Inverno", "Casca - Verão")
    )
  )

mat_complete <- mat_norm[stats::complete.cases(mat_norm), , drop = FALSE]

# Paleta refinada (Verão vibrante vs. Inverno suave/frio)
pal_group_pca <- c(
  "Folha - Inverno" = "#5DAE8B",
  "Folha - Verão"   = "#1E8254",
  "Casca - Inverno" = "#C2967E",
  "Casca - Verão"   = "#A8552D"
)

# ==============================================================================
# 3. Painel A: PCA com Elipses Mais Encorpadas, Centroides e Vetores
# ==============================================================================
pca_res     <- stats::prcomp(t(mat_complete), center = TRUE, scale. = TRUE)
var_exp     <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)
var_exp_txt <- format(var_exp, decimal.mark = ",")

pca_df <- tibble::as_tibble(pca_res$x[, 1:2], rownames = "Sample") %>%
  dplyr::left_join(meta_samples, by = "Sample")

centroides_df <- pca_df %>%
  dplyr::group_by(Grupo, Tecido, Estacao) %>%
  dplyr::summarise(
    PC1_cent = mean(PC1),
    PC2_cent = mean(PC2),
    .groups  = "drop"
  )

pca_plot_df <- pca_df %>%
  dplyr::left_join(centroides_df, by = c("Grupo", "Tecido", "Estacao"))

p_pca <- ggplot2::ggplot(
  pca_plot_df,
  ggplot2::aes(x = PC1, y = PC2, fill = Grupo, color = Grupo, shape = Tecido)
) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.45) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.45) +
  # Elipses mais encorpadas (alpha = 0.24) e contorno colorido definido
  ggplot2::stat_ellipse(
    geom = "polygon", alpha = 0.24, level = 0.88,
    linewidth = 0.65, show.legend = FALSE
  ) +
  # Raios sutis conectando cada réplica ao centroide do grupo
  ggplot2::geom_segment(
    ggplot2::aes(xend = PC1_cent, yend = PC2_cent),
    alpha = 0.40, linewidth = 0.45, show.legend = FALSE
  ) +
  # Réplicas individuais com contorno branco nítido
  ggplot2::geom_point(
    size = 3.3, color = "white", stroke = 0.45, alpha = 0.95
  ) +
  # Centroide médio destacado no centro de cada elipse
  ggplot2::geom_point(
    data = centroides_df,
    ggplot2::aes(x = PC1_cent, y = PC2_cent, fill = Grupo, shape = Tecido),
    size = 4.6, color = "#111827", stroke = 0.75, show.legend = FALSE
  ) +
  ggplot2::scale_fill_manual(values = pal_group_pca, name = NULL) +
  ggplot2::scale_color_manual(values = pal_group_pca, guide = "none") +
  ggplot2::scale_shape_manual(values = c("Folha" = 21, "Casca" = 24), guide = "none") +
  ggplot2::labs(
    title = "a",
    x = paste0("PC1 (", var_exp_txt[1], "% da variância)"),
    y = paste0("PC2 (", var_exp_txt[2], "% da variância)")
  ) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(
        shape  = c(21, 21, 24, 24),
        size   = 3.8,
        color  = "white",
        stroke = 0.4
      )
    )
  ) +
  theme_chl(base_size = 11) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(color = "#F1F5F9", linewidth = 0.35),
    legend.position  = "bottom",
    legend.box       = "horizontal",
    legend.text      = ggplot2::element_text(size = 9.5, face = "bold", color = "#1F2937"),
    legend.margin    = ggplot2::margin(t = 2, b = 0),
    legend.spacing.x = grid::unit(0.4, "cm"),
    plot.margin      = ggplot2::margin(t = 6, r = 14, b = 6, l = 6)
  )

# ==============================================================================
# 4. Painel B: Heatmap Hierárquico Contínuo (como antes, com clados harmonizados)
# ==============================================================================
mat_z <- t(scale(t(mat_complete)))
mat_z[mat_z >  2.5] <-  2.5
mat_z[mat_z < -2.5] <- -2.5

ann_col <- meta_samples %>%
  dplyr::select(Sample, Estação = Estacao, Tecido) %>%
  tibble::column_to_rownames("Sample")

ann_colors <- list(
  Tecido  = c(
    "Folha" = unname(pal_tissue["Folha"]),
    "Casca" = unname(pal_tissue["Casca"])
  ),
  Estação = c(
    "Inverno" = "#7FA6C9",
    "Verão"   = "#E6A845"
  )
)

ph_obj <- pheatmap::pheatmap(
  mat_z,
  color                    = pal_heatmap,
  breaks                   = seq(-2.5, 2.5, length.out = 101),
  annotation_col           = ann_col,
  annotation_colors        = ann_colors,
  show_rownames            = FALSE,
  show_colnames            = FALSE,
  clustering_method        = "ward.D2",
  clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  border_color             = NA,
  treeheight_row           = 25,
  treeheight_col           = 25,
  annotation_names_col     = FALSE,
  silent                   = TRUE
)

p_heat <- ggplotify::as.ggplot(ph_obj$gtable) +
  ggplot2::labs(title = "b") +
  ggplot2::theme(plot.margin = ggplot2::margin(t = 6, r = 6, b = 6, l = 6))

# ==============================================================================
# 5. Composição Final
# ==============================================================================
fig1_combined <- (p_pca | p_heat) +
  patchwork::plot_layout(widths = c(1.0, 1.15)) &
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.5, hjust = 0))

ggplot2::ggsave(
  filename = file.path(dir_out_fig, "chl_fig1_pca_heatmap.png"),
  plot     = fig1_combined,
  width    = 11.2,
  height   = 5.6,
  dpi      = 600,
  bg       = "white"
)

ggplot2::ggsave(
  filename = file.path(dir_out_fig, "chl_fig1_pca_heatmap.pdf"),
  plot     = fig1_combined,
  width    = 11.2,
  height   = 5.6,
  bg       = "white"
)

message("Figura 1 atualizada com elipses mais encorpadas e heatmap contínuo!")