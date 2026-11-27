# 04_generate_report_table1.R
# Tabela 1 enxuta (Inter-tecidos: Folha vs. Casca) para o relatorio

library(tidyverse)
library(writexl)

out_base  <- "C:/Users/Guilherme/PhD/01.Data.Analysis/04.out.procd/chl"
dir_stats <- file.path(out_base, "01.quant.stats")

get_latest_file <- function(dir_path, pattern) {
  files <- list.files(dir_path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) stop("Arquivo nao encontrado: ", pattern)
  sort(files, decreasing = TRUE)[1]
}

df_leaf  <- read_tsv(get_latest_file(dir_stats, "^chl_leaf_svw_all_[0-9]{8}\\.tsv$"), show_col_types = FALSE)
df_bark  <- read_tsv(get_latest_file(dir_stats, "^chl_bark_svw_all_[0-9]{8}\\.tsv$"), show_col_types = FALSE)
df_inter <- read_tsv(get_latest_file(dir_stats, "^chl_inter_tissue_all_[0-9]{8}\\.tsv$"), show_col_types = FALSE)
df_photo <- read_tsv(get_latest_file(dir_stats, "^chl_photosynthesis_stats_[0-9]{8}\\.tsv$"), show_col_types = FALSE)

resumir_inter <- function(ids_alvo, rotulo) {
  inter_sub <- df_inter %>% filter(Protein.Names %in% ids_alvo)
  in_leaf   <- ids_alvo %in% df_leaf$Protein.Names
  in_bark   <- ids_alvo %in% df_bark$Protein.Names
  
  up_leaf <- sum(inter_sub$DAP_Overall_1.5x == "Up_in_Leaf", na.rm = TRUE)
  up_bark <- sum(inter_sub$DAP_Overall_1.5x == "Up_in_Bark", na.rm = TRUE)
  
  tibble(
    Conjunto         = rotulo,
    Total_IDs        = length(ids_alvo),
    Folha            = sum(in_leaf),
    Casca            = sum(in_bark),
    Compartilhadas   = sum(in_leaf & in_bark),
    Exclusivas_Folha = sum(in_leaf & !in_bark),
    Exclusivas_Casca = sum(!in_leaf & in_bark),
    Up_Folha         = up_leaf,
    Up_Casca         = up_bark
  )
}

ids_photo  <- df_photo %>% filter(Pathway == "Photochemical_Pathway") %>% pull(Protein.Names)
ids_calvin <- df_photo %>% filter(Pathway == "Calvin_Cycle") %>% pull(Protein.Names)

table1_report <- bind_rows(
  resumir_inter(df_inter$Protein.Names, "Proteoma Cloroplastidial Total"),
  resumir_inter(ids_photo,              "Etapa Fotoquímica"),
  resumir_inter(ids_calvin,             "Ciclo de Calvin-Benson")
)

write_tsv(table1_report,  file.path(dir_stats, "chl_tab1_overview.tsv"))
write_xlsx(table1_report, file.path(dir_stats, "chl_tab1_overview.xlsx"))

print(table1_report, n = Inf, width = Inf)