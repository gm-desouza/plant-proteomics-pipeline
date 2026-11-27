library(tidyverse)
library(pathview)
library(xml2)
library(png)
library(grid)
library(patchwork)

base_dir <- "C:/Users/Guilherme/PhD/01.Data.Analysis"
base     <- file.path(base_dir, "04.out.procd/chl/01.quant.stats/")
out_dir  <- file.path(base_dir, "04.out.procd/chl/03.figures/")

photo <- readr::read_tsv(file.path(base, "chl_photosynthesis_stats_20261119.tsv"), show_col_types = FALSE)
leaf  <- readr::read_tsv(file.path(base, "chl_leaf_svw_all_20261119.tsv"), show_col_types = FALSE)
bark  <- readr::read_tsv(file.path(base, "chl_bark_svw_all_20261119.tsv"), show_col_types = FALSE)

egr_mat <- photo %>%
  dplyr::mutate(
    in_leaf = Protein.Names %in% leaf$Protein.Names,
    in_bark = Protein.Names %in% bark$Protein.Names
  ) %>%
  dplyr::filter(!is.na(KEGG_ID), KEGG_ID != "") %>%
  tidyr::separate_rows(KEGG_ID, sep = ";|,|\\s+") %>%
  dplyr::mutate(egr_id = stringr::str_remove(KEGG_ID, "^egr:")) %>%
  dplyr::filter(egr_id != "") %>%
  dplyr::group_by(egr_id) %>%
  dplyr::summarise(
    Folha = ifelse(any(in_leaf), -1, NA_real_),
    Casca = ifelse(any(in_bark),  1, NA_real_),
    .groups = "drop"
  ) %>%
  tibble::column_to_rownames("egr_id") %>%
  as.matrix()

cor_kegg_folha   <- "#48B583"
cor_kegg_casca   <- "#C87D55"
cor_kegg_ausente <- "#E5E7EB"

crop_white <- function(img, pad = 6) {
  non_white <- which(img[,,1] < 0.99 | img[,,2] < 0.99 | img[,,3] < 0.99, arr.ind = TRUE)
  if (nrow(non_white) == 0) return(img)
  r1 <- max(1, min(non_white[, 1]) - pad)
  r2 <- min(dim(img)[1], max(non_white[, 1]) + pad)
  c1 <- max(1, min(non_white[, 2]) - pad)
  c2 <- min(dim(img)[2], max(non_white[, 2]) + pad)
  img[r1:r2, c1:c2, , drop = FALSE]
}

processar_painel_kegg <- function(pathway_id) {
  suffix <- paste0("tmp_", pathway_id)
  
  pathview(
    gene.data    = egr_mat,
    pathway.id   = pathway_id,
    species      = "egr",
    gene.idtype  = "KEGG",
    out.suffix   = suffix,
    multi.state  = TRUE,
    same.layer   = TRUE,
    limit        = list(gene = 1, cpd = 1),
    bins         = list(gene = 3, cpd = 3),
    low          = list(gene = cor_kegg_folha, cpd = "blue"),
    mid          = list(gene = "#FFFFFF", cpd = "gray"),
    high         = list(gene = cor_kegg_casca, cpd = "yellow"),
    na.col       = "#FFFFFF",
    plot.col.key = FALSE,
    kegg.native  = TRUE
  )
  
  png_raw <- list.files(pattern = paste0("^egr", pathway_id, "\\.", suffix, ".*\\.png$"))[1]
  xml_raw <- paste0("egr", pathway_id, ".xml")
  img <- png::readPNG(png_raw)
  
  if (file.exists(xml_raw)) {
    doc <- xml2::read_xml(xml_raw)
    entries <- xml2::xml_find_all(doc, '//entry[@type="gene" or @type="ortholog"]/graphics[@type="rectangle"]')
    
    h <- dim(img)[1]
    w <- dim(img)[2]
    cinza <- col2rgb(cor_kegg_ausente) / 255
    
    for (g in entries) {
      gw <- as.numeric(xml2::xml_attr(g, "width"))
      gh <- as.numeric(xml2::xml_attr(g, "height"))
      if (is.na(gw) || is.na(gh) || gw != 46 || gh != 17) next
      
      cx <- as.numeric(xml2::xml_attr(g, "x"))
      cy <- as.numeric(xml2::xml_attr(g, "y"))
      
      x1 <- max(1, round(cx - gw / 2) + 2)
      x2 <- min(w, round(cx + gw / 2) - 2)
      y1 <- max(1, round(cy - gh / 2) + 2)
      y2 <- min(h, round(cy + gh / 2) + 2)
      
      sub_r <- img[y1:y2, x1:x2, 1]
      sub_g <- img[y1:y2, x1:x2, 2]
      sub_b <- img[y1:y2, x1:x2, 3]
      mask_branco <- (sub_r > 0.96) & (sub_g > 0.96) & (sub_b > 0.96)
      
      sub_r[mask_branco] <- cinza[1]
      sub_g[mask_branco] <- cinza[2]
      sub_b[mask_branco] <- cinza[3]
      
      img[y1:y2, x1:x2, 1] <- sub_r
      img[y1:y2, x1:x2, 2] <- sub_g
      img[y1:y2, x1:x2, 3] <- sub_b
    }
  }
  
  crop_white(img)
}

old_wd <- setwd(out_dir)
on.exit(setwd(old_wd), add = TRUE)

img_a <- processar_painel_kegg("00195")
Sys.sleep(1.5)
img_b <- processar_painel_kegg("00710")

asp_a <- dim(img_a)[1] / dim(img_a)[2]
asp_b <- dim(img_b)[1] / dim(img_b)[2]

png_to_gg <- function(img_array, asp) {
  ggplot() +
    annotation_custom(
      grid::rasterGrob(img_array, interpolate = TRUE),
      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
    ) +
    theme_void() +
    theme(
      aspect.ratio = asp,
      plot.margin  = margin(t = 2, r = 2, b = 2, l = 2)
    )
}

p_a <- png_to_gg(img_a, asp_a)
p_b <- png_to_gg(img_b, asp_b)

df_leg <- tibble::tibble(
  x     = c(0.8, 3.5, 6.2),
  label = c(
    "Identificada na Folha (metade esquerda)",
    "Identificada na Casca (metade direita)",
    "Não detectada / Ausente"
  ),
  cor   = c(cor_kegg_folha, cor_kegg_casca, cor_kegg_ausente)
)

p_leg <- ggplot(df_leg) +
  geom_tile(aes(x = x, y = 1, fill = cor), width = 0.22, height = 0.36, color = "#374151", linewidth = 0.35) +
  geom_text(aes(x = x + 0.16, y = 1, label = label), hjust = 0, size = 3.0, fontface = "bold", color = "#1F2937") +
  scale_fill_identity() +
  xlim(0.6, 8.3) +
  ylim(0.5, 1.5) +
  theme_void()

fig2_final <- p_a / p_b / p_leg +
  plot_layout(heights = c(asp_a, asp_b, 0.06)) +
  plot_annotation(
    tag_levels = list(c("a", "b", "")),
    theme = theme(
      plot.tag    = element_text(face = "bold", size = 13, hjust = 0, vjust = 1),
      plot.margin = margin(2, 2, 2, 2)
    )
  )

fig_w <- 8.2
fig_h <- fig_w * (asp_a + asp_b) + 0.45

ggsave(
  filename = "chl_fig2_kegg_combined.png",
  plot     = fig2_final,
  width    = fig_w,
  height   = fig_h,
  dpi      = 300,
  bg       = "white"
)

unlink(c("egr00195*", "egr00710*"))

# Validação de leitura integral do arquivo gerado
invisible(png::readPNG("chl_fig2_kegg_combined.png"))
message("chl_fig2_kegg_combined.png gerado e validado com sucesso!")