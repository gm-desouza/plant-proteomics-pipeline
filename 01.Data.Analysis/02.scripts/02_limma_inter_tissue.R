# 02_limma_inter_tissue.R
# Análise diferencial inter-tecidos (Leaf vs. Bark) via limma
# Inclui normalização cyclicloess, bloqueio por planta individual e eBayes trend/robust

library(tidyverse)
library(limma)

in_dir   <- "C:/Users/Guilherme/PhD/01.Data.Analysis/03.procd/chl"
out_base <- "C:/Users/Guilherme/PhD/01.Data.Analysis/04.out.procd/chl"

file_leaf <- file.path(in_dir, "chl_leaf_svw_filt.tsv")
file_bark <- file.path(in_dir, "chl_bark_svw_filt.tsv")

dir_stats <- file.path(out_base, "01.quant.stats")
dir_qc    <- file.path(out_base, "02.qc.diagnostics")
dir_figs  <- file.path(out_base, "03.figures")
dir_rds   <- in_dir

dir.create(dir_stats, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_qc,    recursive = TRUE, showWarnings = FALSE)
dir.create(dir_figs,  recursive = TRUE, showWarnings = FALSE)

lfc_cutoff <- log2(1.5) # 0.585 (1.5x)

date_tag <- max(
  format(file.info(file_leaf)$mtime, "%Y%m%d"),
  format(file.info(file_bark)$mtime, "%Y%m%d")
)
message("Processando inter-tecidos (versão ", date_tag, ")...")

# 1. Leitura e integração das matrizes
df_leaf <- read_tsv(file_leaf, show_col_types = FALSE)
df_bark <- read_tsv(file_bark, show_col_types = FALSE)

meta_cols <- c(
  "Protein.Names", "Genes", "First.Protein.Description",
  "N.Sequences", "N.Proteotypic.Sequences"
)

meta_all <- bind_rows(
  df_leaf %>% select(all_of(meta_cols)),
  df_bark %>% select(all_of(meta_cols))
) %>%
  distinct(Protein.Names, .keep_all = TRUE)

df_merged <- meta_all %>%
  left_join(df_leaf %>% select(Protein.Names, !all_of(meta_cols)), by = "Protein.Names") %>%
  left_join(df_bark %>% select(Protein.Names, !all_of(meta_cols)), by = "Protein.Names")

sample_cols <- setdiff(names(df_merged), meta_cols)
mat_raw <- df_merged %>%
  select(all_of(sample_cols)) %>%
  as.matrix()
rownames(mat_raw) <- df_merged$Protein.Names
mat_raw[mat_raw == 0] <- NA

# 2. Metadados das amostras (identificando também cada uma das 14 plantas)
sample_meta <- tibble(sample = sample_cols) %>%
  mutate(
    tissue = case_when(
      str_starts(sample, "Leaf_") ~ "Leaf",
      str_starts(sample, "Bark_") ~ "Bark",
      TRUE ~ NA_character_
    ),
    season = case_when(
      str_detect(sample, "_Sum_") ~ "Summer",
      str_detect(sample, "_Win_") ~ "Winter",
      TRUE ~ NA_character_
    ),
    rep_id   = str_extract(sample, "BR[0-9]+$"),
    plant_id = paste(season, rep_id, sep = "_"),
    group    = paste(tissue, season, sep = "_")
  )

if (any(is.na(sample_meta$tissue)) || any(is.na(sample_meta$season)) || any(is.na(sample_meta$rep_id))) {
  stop("Falha ao extrair tecido, estação ou BRxx em sample_meta.")
}

# Filtro: >= 4 réplicas válidas em pelo menos 1 dos 4 grupos
groups_order <- c("Leaf_Summer", "Leaf_Winter", "Bark_Summer", "Bark_Winter")
valid_counts_raw <- sapply(groups_order, function(g) {
  cols_g <- sample_meta$sample[sample_meta$group == g]
  rowSums(!is.na(mat_raw[, cols_g, drop = FALSE]))
})

keep_prot <- apply(valid_counts_raw, 1, function(x) any(x >= 4))
mat_filt  <- mat_raw[keep_prot, ]
meta_filt <- df_merged[keep_prot, meta_cols]

# 3. Log2 + normalização cyclicloess (corrige deslocamento de escala Leaf vs. Bark)
mat_log2 <- log2(mat_filt)
mat_norm <- normalizeBetweenArrays(mat_log2, method = "cyclicloess")

group_stats <- tibble(
  Protein.Names = rownames(mat_norm),
  n_Leaf_Sum    = rowSums(!is.na(mat_norm[, sample_meta$sample[sample_meta$group == "Leaf_Summer"], drop = FALSE])),
  n_Leaf_Win    = rowSums(!is.na(mat_norm[, sample_meta$sample[sample_meta$group == "Leaf_Winter"], drop = FALSE])),
  n_Bark_Sum    = rowSums(!is.na(mat_norm[, sample_meta$sample[sample_meta$group == "Bark_Summer"], drop = FALSE])),
  n_Bark_Win    = rowSums(!is.na(mat_norm[, sample_meta$sample[sample_meta$group == "Bark_Winter"], drop = FALSE])),
  Mean_Leaf_Sum = rowMeans(mat_norm[, sample_meta$sample[sample_meta$group == "Leaf_Summer"], drop = FALSE], na.rm = TRUE),
  Mean_Leaf_Win = rowMeans(mat_norm[, sample_meta$sample[sample_meta$group == "Leaf_Winter"], drop = FALSE], na.rm = TRUE),
  Mean_Bark_Sum = rowMeans(mat_norm[, sample_meta$sample[sample_meta$group == "Bark_Summer"], drop = FALSE], na.rm = TRUE),
  Mean_Bark_Win = rowMeans(mat_norm[, sample_meta$sample[sample_meta$group == "Bark_Winter"], drop = FALSE], na.rm = TRUE)
) %>%
  mutate(across(starts_with("Mean_"), ~ ifelse(is.nan(.x), NA_real_, .x)))

# 4. Boxplot QC pós-cyclicloess
df_qc_long <- as_tibble(mat_norm, rownames = "Protein.Names") %>%
  pivot_longer(-Protein.Names, names_to = "sample", values_to = "log2_intensity") %>%
  left_join(sample_meta, by = "sample")

p_box <- ggplot(df_qc_long, aes(x = sample, y = log2_intensity, fill = tissue)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, na.rm = TRUE) +
  facet_wrap(~ season, scales = "free_x") +
  scale_fill_manual(values = phd_colors, name = "Tecido") +
  labs(
    title    = "QC Inter-Tecidos: Distribuição Log2 Pós-CyclicLoess",
    subtitle = paste0("Proteínas: ", nrow(mat_norm), " | Normalização: cyclicloess (sem imputação)"),
    x        = "Amostras",
    y        = "Intensidade Log2 Normalizada",
    caption  = paste0("Versão: ", date_tag)
  ) +
  theme_phd() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

ggsave(
  file.path(dir_qc, paste0("diag_chl_inter_tissue_boxplot_", date_tag, ".png")),
  p_box, width = 10, height = 5.5, dpi = 300
)

# 5. Modelagem Linear com bloqueio por planta individual + eBayes trend/robust
group_factor <- factor(sample_meta$group, levels = groups_order)
design <- model.matrix(~ 0 + group_factor)
colnames(design) <- levels(group_factor)

corfit <- duplicateCorrelation(mat_norm, design, block = sample_meta$plant_id)
intra_plant_cor <- round(corfit$consensus.correlation, 4)
message("Correlação intra-planta estimada: ", intra_plant_cor)

fit <- lmFit(
  mat_norm,
  design,
  block       = sample_meta$plant_id,
  correlation = corfit$consensus.correlation
)

contrast_matrix <- makeContrasts(
  Leaf_vs_Bark_Overall        = (Leaf_Summer + Leaf_Winter)/2 - (Bark_Summer + Bark_Winter)/2,
  Leaf_vs_Bark_Summer         = Leaf_Summer - Bark_Summer,
  Leaf_vs_Bark_Winter         = Leaf_Winter - Bark_Winter,
  Interaction_Tissue_x_Season = (Leaf_Summer - Leaf_Winter) - (Bark_Summer - Bark_Winter),
  levels = design
)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2, trend = TRUE, robust = TRUE)

res_overall <- topTable(fit2, coef = "Leaf_vs_Bark_Overall", number = Inf, sort.by = "none") %>%
  as_tibble(rownames = "Protein.Names") %>%
  rename_with(~ paste0(.x, "_Overall"), -Protein.Names)

res_summer <- topTable(fit2, coef = "Leaf_vs_Bark_Summer", number = Inf, sort.by = "none") %>%
  as_tibble(rownames = "Protein.Names") %>%
  select(Protein.Names, logFC, P.Value, adj.P.Val) %>%
  rename_with(~ paste0(.x, "_Summer"), -Protein.Names)

res_winter <- topTable(fit2, coef = "Leaf_vs_Bark_Winter", number = Inf, sort.by = "none") %>%
  as_tibble(rownames = "Protein.Names") %>%
  select(Protein.Names, logFC, P.Value, adj.P.Val) %>%
  rename_with(~ paste0(.x, "_Winter"), -Protein.Names)

res_inter <- topTable(fit2, coef = "Interaction_Tissue_x_Season", number = Inf, sort.by = "none") %>%
  as_tibble(rownames = "Protein.Names") %>%
  select(Protein.Names, logFC, P.Value, adj.P.Val) %>%
  rename_with(~ paste0(.x, "_Interaction"), -Protein.Names)

# 6. Classificação biológica (FDR < 0.05 e DAP 1.5x)
df_final <- meta_filt %>%
  bind_cols(as_tibble(mat_norm)) %>%
  left_join(group_stats, by = "Protein.Names") %>%
  left_join(res_overall, by = "Protein.Names") %>%
  left_join(res_summer,  by = "Protein.Names") %>%
  left_join(res_winter,  by = "Protein.Names") %>%
  left_join(res_inter,   by = "Protein.Names") %>%
  mutate(
    Tissue_Presence = case_when(
      (n_Leaf_Sum + n_Leaf_Win) > 0 & (n_Bark_Sum + n_Bark_Win) == 0 ~ "Leaf_only",
      (n_Bark_Sum + n_Bark_Win) > 0 & (n_Leaf_Sum + n_Leaf_Win) == 0 ~ "Bark_only",
      TRUE ~ "Both_tissues"
    ),
    Status_Overall = case_when(
      Tissue_Presence == "Leaf_only"               ~ "Leaf_only",
      Tissue_Presence == "Bark_only"               ~ "Bark_only",
      is.na(adj.P.Val_Overall)                     ~ "Partial_season_NA",
      adj.P.Val_Overall < 0.05 & logFC_Overall > 0 ~ "Up_in_Leaf",
      adj.P.Val_Overall < 0.05 & logFC_Overall < 0 ~ "Up_in_Bark",
      TRUE                                         ~ "NS"
    ),
    DAP_Overall_1.5x = case_when(
      Tissue_Presence %in% c("Leaf_only", "Bark_only")      ~ Tissue_Presence,
      is.na(adj.P.Val_Overall)                              ~ "Partial_season_NA",
      adj.P.Val_Overall < 0.05 & logFC_Overall >=  lfc_cutoff ~ "Up_in_Leaf",
      adj.P.Val_Overall < 0.05 & logFC_Overall <= -lfc_cutoff ~ "Up_in_Bark",
      TRUE                                                  ~ "NS"
    ),
    Status_Summer = case_when(
      n_Leaf_Sum >= 4 & n_Bark_Sum == 0          ~ "Leaf_only_Summer",
      n_Bark_Sum >= 4 & n_Leaf_Sum == 0          ~ "Bark_only_Summer",
      is.na(adj.P.Val_Summer)                    ~ "Insufficient_Summer",
      adj.P.Val_Summer < 0.05 & logFC_Summer > 0 ~ "Up_in_Leaf",
      adj.P.Val_Summer < 0.05 & logFC_Summer < 0 ~ "Up_in_Bark",
      TRUE                                       ~ "NS"
    ),
    Status_Winter = case_when(
      n_Leaf_Win >= 4 & n_Bark_Win == 0          ~ "Leaf_only_Winter",
      n_Bark_Win >= 4 & n_Leaf_Win == 0          ~ "Bark_only_Winter",
      is.na(adj.P.Val_Winter)                    ~ "Insufficient_Winter",
      adj.P.Val_Winter < 0.05 & logFC_Winter > 0 ~ "Up_in_Leaf",
      adj.P.Val_Winter < 0.05 & logFC_Winter < 0 ~ "Up_in_Bark",
      TRUE                                       ~ "NS"
    )
  ) %>%
  select(
    all_of(meta_cols), all_of(sample_cols),
    starts_with("n_"), starts_with("Mean_"),
    ends_with("_Overall"), ends_with("_Summer"), ends_with("_Winter"), ends_with("_Interaction"),
    Tissue_Presence, Status_Overall, DAP_Overall_1.5x, Status_Summer, Status_Winter
  ) %>%
  arrange(adj.P.Val_Overall)

write_tsv(df_final, file.path(dir_stats, paste0("chl_inter_tissue_all_", date_tag, ".tsv")))

metadata_record <- tibble(
  Parametro = c(
    "Data_Execucao_Script", "Versao_Dados_Entrada_YYYYMMDD",
    "Arquivo_Entrada_Leaf", "Arquivo_Entrada_Bark", "Total_Amostras",
    "Replicas_por_Grupo", "Estrutura_Pareamento", "Correlacao_Intra_Planta",
    "Escala_e_Normalizacao", "Modelo_eBayes", "Criterio_Filtro_NA",
    "Imputacao", "Sentido_Contraste_Tecido", "Formula_Overall",
    "Formula_Summer", "Formula_Winter", "Formula_Interaction",
    "Criterio_Significancia_Tabela", "Criterio_DAP_Graficos_GO",
    "N_Total_Uniao_Bruta", "N_Retidas_Pos_Filtro",
    "N_Testadas_Overall_Quantitativo", "N_Leaf_only_Estrito",
    "N_Bark_only_Estrito", "N_Partial_season_NA_no_Overall",
    "N_Up_in_Leaf_Overall_FDR005", "N_Up_in_Bark_Overall_FDR005",
    "N_Up_in_Leaf_Overall_DAP1.5x", "N_Up_in_Bark_Overall_DAP1.5x",
    "N_Up_in_Leaf_Summer_FDR005", "N_Up_in_Bark_Summer_FDR005",
    "N_Up_in_Leaf_Winter_FDR005", "N_Up_in_Bark_Winter_FDR005",
    "N_Interaction_Tissue_x_Season_FDR005"
  ),
  Valor = c(
    as.character(Sys.Date()), date_tag,
    basename(file_leaf), basename(file_bark), as.character(ncol(mat_norm)),
    "Leaf_Sum=7, Leaf_Win=7, Bark_Sum=7, Bark_Win=7",
    "duplicateCorrelation(block = plant_id) para Leaf/Bark da mesma planta",
    as.character(intra_plant_cor),
    "log2(MaxLFQ) com normalizeBetweenArrays(method = 'cyclicloess')",
    "eBayes(trend = TRUE, robust = TRUE)",
    ">= 4 de 7 replicas validas em pelo menos 1 dos 4 grupos",
    "Nenhuma (NAs preservados)",
    "Leaf - Bark (logFC > 0: maior na Folha; logFC < 0: maior na Casca)",
    "(Leaf_Summer + Leaf_Winter)/2 - (Bark_Summer + Bark_Winter)/2",
    "Leaf_Summer - Bark_Summer",
    "Leaf_Winter - Bark_Winter",
    "(Leaf_Summer - Leaf_Winter) - (Bark_Summer - Bark_Winter)",
    "Benjamini-Hochberg adj.P.Val < 0.05 (sem corte de logFC)",
    "adj.P.Val < 0.05 & |logFC| >= 0.585 (1.5x)",
    as.character(nrow(mat_raw)), as.character(nrow(mat_norm)),
    as.character(sum(!is.na(df_final$adj.P.Val_Overall))),
    as.character(sum(df_final$Status_Overall == "Leaf_only")),
    as.character(sum(df_final$Status_Overall == "Bark_only")),
    as.character(sum(df_final$Status_Overall == "Partial_season_NA")),
    as.character(sum(df_final$Status_Overall == "Up_in_Leaf")),
    as.character(sum(df_final$Status_Overall == "Up_in_Bark")),
    as.character(sum(df_final$DAP_Overall_1.5x == "Up_in_Leaf")),
    as.character(sum(df_final$DAP_Overall_1.5x == "Up_in_Bark")),
    as.character(sum(df_final$Status_Summer == "Up_in_Leaf")),
    as.character(sum(df_final$Status_Summer == "Up_in_Bark")),
    as.character(sum(df_final$Status_Winter == "Up_in_Leaf")),
    as.character(sum(df_final$Status_Winter == "Up_in_Bark")),
    as.character(sum(df_final$adj.P.Val_Interaction < 0.05, na.rm = TRUE))
  )
)

write_tsv(metadata_record, file.path(dir_qc, paste0("meta_chl_inter_tissue_", date_tag, ".tsv")))

col_dict_inter <- tibble(
  Coluna = names(df_final),
  Bloco = case_when(
    Coluna %in% meta_cols ~ "1_Identificacao",
    Coluna %in% sample_cols ~ "2_Intensidades_Log2",
    str_starts(Coluna, "n_|Mean_") ~ "3_Descritivas_Grupo",
    str_ends(Coluna, "_Overall|_Summer|_Winter|_Interaction") & !str_starts(Coluna, "Status_|DAP_") ~ "4_Modelo_Linear_limma",
    TRUE ~ "5_Classificacao_Biologica"
  ),
  Formula_ou_Origem = case_when(
    Coluna == "Protein.Names" ~ "Identificador unico do grupo proteico (DIA-NN)",
    Coluna == "Genes" ~ "Simbolo genico anotado (DIA-NN)",
    Coluna == "First.Protein.Description" ~ "Descricao funcional da proteina lider",
    Coluna == "N.Sequences" ~ "Total de peptideos identificados",
    Coluna == "N.Proteotypic.Sequences" ~ "Total de peptideos proteotipicos",
    Coluna %in% sample_cols ~ "log2(MaxLFQ) normalizado via cyclicloess; 0 convertido em NA, sem imputacao",
    str_starts(Coluna, "n_") ~ "Replicas validas no grupo (max = 7)",
    str_starts(Coluna, "Mean_") ~ "Media das intensidades log2 normalizadas no grupo",
    str_ends(Coluna, "_Overall") & !str_starts(Coluna, "Status_|DAP_") ~ "Contraste medio inter-orgaos: (Leaf_Sum + Leaf_Win)/2 - (Bark_Sum + Bark_Win)/2",
    str_ends(Coluna, "_Summer") & !str_starts(Coluna, "Status_") ~ "Contraste no Verao: Leaf_Summer - Bark_Summer",
    str_ends(Coluna, "_Winter") & !str_starts(Coluna, "Status_") ~ "Contraste no Inverno: Leaf_Winter - Bark_Winter",
    str_ends(Coluna, "_Interaction") ~ "Interacao Tecido x Estacao: (Leaf_Sum - Leaf_Win) - (Bark_Sum - Bark_Win)",
    Coluna == "Tissue_Presence" ~ "Presenca global entre orgaos (Leaf_only, Bark_only ou Both_tissues)",
    Coluna == "Status_Overall" ~ "Classificacao estatistica Overall (presenca estrita ou adj.P.Val_Overall < 0.05)",
    Coluna == "DAP_Overall_1.5x" ~ "Classificacao para graficos e GO (presenca estrita ou adj.P.Val_Overall < 0.05 & |logFC_Overall| >= 0.585)",
    Coluna == "Status_Summer" ~ "Classificacao no Verao (presenca estrita ou adj.P.Val_Summer < 0.05)",
    Coluna == "Status_Winter" ~ "Classificacao no Inverno (presenca estrita ou adj.P.Val_Winter < 0.05)"
  ),
  Interpretacao_Biologica = case_when(
    Coluna %in% meta_cols ~ "Anotacao estrutural da proteina",
    Coluna %in% sample_cols ~ "Abundancia relativa log2 normalizada na replica",
    str_starts(Coluna, "n_") ~ "Completude amostral no grupo",
    str_starts(Coluna, "Mean_") ~ "Nivel medio de abundancia no grupo",
    str_starts(Coluna, "logFC_") & !str_ends(Coluna, "_Interaction") ~ "logFC > 0: maior na Folha; logFC < 0: maior na Casca",
    Coluna == "logFC_Interaction" ~ "Diferenca de resposta sazonal entre orgaos",
    str_starts(Coluna, "adj.P.Val_") ~ "Valor-p ajustado via Benjamini-Hochberg (FDR < 0.05)",
    str_starts(Coluna, "P.Value_") ~ "Valor-p nominal bilateral",
    Coluna == "AveExpr_Overall" ~ "Intensidade media log2 global da proteina",
    Coluna == "t_Overall" ~ "Estatistica t moderada do contraste Overall",
    Coluna == "B_Overall" ~ "Log-odds posterior de abundancia diferencial",
    TRUE ~ "Categoria biologica pronta para filtragem, graficos e enriquecimento GO/KEGG"
  )
)

write_tsv(col_dict_inter, file.path(dir_stats, paste0("dict_chl_inter_tissue_all_", date_tag, ".tsv")))

saveRDS(
  list(
    fit = fit2, mat_norm = mat_norm, sample_meta = sample_meta,
    stats = df_final, metadata = metadata_record, corfit = corfit
  ),
  file = file.path(dir_rds, paste0("chl_inter_tissue_limma_", date_tag, ".rds"))
)

print(metadata_record, n = Inf)