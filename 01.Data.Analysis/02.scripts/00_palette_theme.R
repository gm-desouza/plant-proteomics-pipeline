# ==============================================================================
# 00_palette_theme.R
# Paleta Semântica Oficial e Tema Visual Padronizado (Relatório FAPESP 2026)
# ==============================================================================

library(ggplot2)

# 1. Tecidos / Órgãos
pal_tissue <- c(
  "Folha" = "#248A5B", # Verde-esmeralda (cloroplastos foliares)
  "Casca" = "#8C5234"  # Castanho-casca (cloroplastos corticais do caule)
)

# 2. Vias Fotossintéticas (mesma saturação visual, alto contraste com tecidos)
pal_pathway <- c(
  "Etapa Fotoquímica"      = "#1D4ED8", # Azul-cobalto intenso
  "Ciclo de Calvin-Benson" = "#D97706"  # Âmbar-laranja intenso
)

# 3. Neutros e Estados Estatísticos / Genômicos
pal_neutral <- c(
  "Outras DAPs"              = "#9CA3AF", # Cinza-ardósia médio (sem tom azulado)
  "Não significativo"        = "#E5E7EB", # Cinza claro neutro
  "Ausente / Não detectado"  = "#4C5054"  # Cinza-grafite (ortólogos ausentes no KEGG)
)

# 4. Tema Base Padronizado para Publicação
theme_fapesp <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 1.5, color = "#111827"),
      plot.subtitle    = element_text(size = base_size - 0.5, color = "#374151"),
      axis.title       = element_text(face = "bold", size = base_size - 0.5, color = "#111827"),
      axis.text        = element_text(size = base_size - 1.5, color = "#1F2937"),
      legend.position  = "top",
      legend.title     = element_text(face = "bold", size = base_size - 1),
      legend.text      = element_text(size = base_size - 1.5, color = "#1F2937"),
      panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.25),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text       = element_text(face = "bold", size = base_size - 1, color = "#111827")
    )
}