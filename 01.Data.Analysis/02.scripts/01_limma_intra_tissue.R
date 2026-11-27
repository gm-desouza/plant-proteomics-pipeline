# 01_limma_intra_tissue.R
# Análise diferencial intra-tecido (Summer vs. Winter) via limma (Leaf e Bark)

library(tidyverse)
library(limma)

in_dir   <- "C:/Users/Guilherme/PhD/01.Data.Analysis/03.procd/chl" # ALTERAR NAMUDANÇA DE ARQUIVO DE ENTRADA
out_base <- "C:/Users/Guilherme/PhD/01.Data.Analysis/04.out.procd/chl"

dir_stats <- file.path(out_base, "01.quant.stats")       #
dir_qc    <- file.path(out_base, "02.qc.diagnostics")    # output diretorio
dir_figs  <- file.path(out_base, "03.figures")
dir_rds   <- in_dir

dir.create(dir_stats, recursive = TRUE, showWarnings = FALSE)  
dir.create(dir_qc,    recursive = TRUE, showWarnings = FALSE)  
dir.create(dir_figs,  recursive = TRUE, showWarnings = FALSE)
#recursive é pra criar a pasta
#showwarnings é pra não dar alerta se ja existir a pasta


lfc_cutoff <- log2(1.5) # Definição do valor de Fold Change = 0.585 (1.5x)




# FUNÇÃO QUE SERÁ APLICADA na análise para um tecido por vez
run_intra_tissue <- function(tissue_name, file_path) {
  
  date_tag <- format(file.info(file_path)$mtime, "%Y%m%d")
  message("Processando ", tissue_name, " (versão ", date_tag, ")...")
  # Registra a data de modificação do arquivo para versionar os resultados
  
  df_raw <- read_tsv(file_path, show_col_types = FALSE)  
  # Carregando o arquivo de entrada
  
  # Separando os dados
  meta_cols <- c(
    "Protein.Names", "Genes", "First.Protein.Description",
    "N.Sequences", "N.Proteotypic.Sequences"   #O que NÃO será lido
  )
  
  #CRIAÇÃO DO OBJETO DE DESIGN
  ## Cria matriz numérica apenas com as amostras, nomeia as linhas e troca 0 por NA
  sample_cols <- setdiff(names(df_raw), meta_cols)
  mat_raw <- df_raw %>%
    select(all_of(sample_cols)) %>%                     
    as.matrix() # selecionando os dados                                        
  rownames(mat_raw) <- df_raw$Protein.Names
  mat_raw[mat_raw == 0] <- NA  # substituí 0 por NA
  
  sample_meta <- tibble(sample = sample_cols) %>%  #Lendo o nome da coluna
    mutate(                                         #separa verão de inverno
      tissue = tissue_name,
      season = case_when(
        str_detect(sample, "_Sum_") ~ "Summer", #rotulando as estações
        str_detect(sample, "_Win_") ~ "Winter",
        TRUE ~ NA_character_
      )
    )
  
  if (any(is.na(sample_meta$season))) {
    stop("Falha ao identificar Summer/Winter nas colunas de ", tissue_name)
  }    #Trava de segurança caso haja problemas na coluna das tabelas
  
  cols_sum <- sample_meta$sample[sample_meta$season == "Summer"]
  cols_win <- sample_meta$sample[sample_meta$season == "Winter"]
  # Separa os nomes das colunas de Verão e de Inverno
  
  
  
  # Filtro: >= 4 réplicas válidas em pelo menos 1 estação
  keep_prot <- (rowSums(!is.na(mat_raw[, cols_sum, drop = FALSE])) >= 4) |
    (rowSums(!is.na(mat_raw[, cols_win, drop = FALSE])) >= 4) 
  # Verificação celula por celula
  
  # Aplica o filtro tanto na matriz numérica quanto na tabela de anotações
  mat_filt  <- mat_raw[keep_prot, ]
  meta_filt <- df_raw[keep_prot, meta_cols]
  
  # Escala log2 mantendo normalização nativa di DIA-NN
  mat_log2 <- log2(mat_filt)
  mat_norm <- normalizeBetweenArrays(mat_log2, method = "none") # SEM NORMALIZAR
  
  season_stats <- tibble(   # 
    Protein.Names = rownames(mat_norm),
    n_Summer      = rowSums(!is.na(mat_norm[, cols_sum, drop = FALSE])), # Conta réplicas válidas
    n_Winter      = rowSums(!is.na(mat_norm[, cols_win, drop = FALSE])), # Conta réplicas válidas
    Mean_Summer   = rowMeans(mat_norm[, cols_sum, drop = FALSE], na.rm = TRUE), # Médias em Log2
    Mean_Winter   = rowMeans(mat_norm[, cols_win, drop = FALSE], na.rm = TRUE)
  ) %>%
    mutate(across(starts_with("Mean_"), ~ ifelse(is.nan(.x), NA_real_, .x))) # Voltando Nan em NA
  
  
  
  
                                         # Boxplot QC
   # Empilha a matriz para o formato longo e adiciona metadados das estações para o gráfico
  df_qc_long <- as_tibble(mat_norm, rownames = "Protein.Names") %>%
    pivot_longer(-Protein.Names, names_to = "sample", values_to = "log2_intensity") %>%
    left_join(sample_meta, by = "sample")
  
  # Monta o boxplot de controle de qualidade (distribuição log2 por amostra)
  p_box <- ggplot(df_qc_long, aes(x = sample, y = log2_intensity, fill = season)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.85, na.rm = TRUE) +
    scale_fill_manual(values = phd_colors, name = "Estação") +
    labs(
      title    = paste0("QC Intra-Tecido (", tissue_name, "): Distribuição Log2 MaxLFQ"),
      subtitle = paste0("Proteínas: ", nrow(mat_norm), " | Normalização: MaxLFQ nativa (none)"),
      x        = "Amostras",
      y        = "Intensidade Log2 (MaxLFQ)",
      caption  = paste0("Versão: ", date_tag)
    ) +
    theme_phd() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9))
  
  # Salva o boxplot em alta resolução (300 dpi) na pasta de diagnóstico QC
  tissue_lower <- tolower(tissue_name)
  ggsave(  # Comando que salva o grafico como imagem
    file.path(dir_qc, paste0("diag_chl_", tissue_lower, "_svw_boxplot_", date_tag, ".png")),
    p_box, width = 8, height = 5, dpi = 300
  )
  
  
  
  
  # Ajuste limma (amostras independentes n=7 vs 7 + eBayes trend/robust)
  
  # Transforma texto em categoria formal
  season_factor <- factor(sample_meta$season, levels = c("Summer", "Winter"))
  design <- model.matrix(~ 0 + season_factor)  # Cria tabela binário para calcular média
  colnames(design) <- c("Summer", "Winter")
  
  
  # AJUSTE DO MODELO LINEAR
  fit <- lmFit(mat_norm, design) # calcula médias de grupo e variância dentro dos grupos
  
  # Define e calcula o contraste Summer - Winter (gera o logFC = Mean_Summer - Mean_Winter)
  contrast_matrix <- makeContrasts(Summer_vs_Winter = Summer - Winter, levels = design) # CONTRASTE
  fit2 <- contrasts.fit(fit, contrast_matrix)
  
  # Aplica moderação empírica de variância
  fit2 <- eBayes(fit2, trend = TRUE, robust = TRUE) # É MODERAÇÃO DA VARIÂNCIA
  
  #  trend = TRUE ajusta uma curva de tendência baseada na abundância média (AveExpr)
  # robust = TRUE Protege essa curva de tendência contra proteínas outliers
 
  # Extrai todas as estatísticas (logFC, t, P.Value, adj.P.Val)
  res_limma <- topTable(fit2, coef = "Summer_vs_Winter", number = Inf, sort.by = "none") %>%
    as_tibble(rownames = "Protein.Names")
    # number = Inf e sort.by = "none" Gatante a ordem original das proteinas
  
  df_final <- meta_filt %>%
    bind_cols(as_tibble(mat_norm)) %>% # juntar as colunas calculadas
    left_join(season_stats, by = "Protein.Names") %>%
    left_join(res_limma,    by = "Protein.Names") %>%
    mutate(
      Status_Season = case_when(   # Classificação estatística (exclusivas ou FDR < 0.05)
        n_Summer >= 4 & n_Winter == 0 ~ "Summer_only",
        n_Winter >= 4 & n_Summer == 0 ~ "Winter_only",    #Exclusivas
        is.na(adj.P.Val)              ~ "Partial_NA", 
        adj.P.Val < 0.05 & logFC > 0  ~ "Up_in_Summer",
        adj.P.Val < 0.05 & logFC < 0  ~ "Up_in_Winter",
        TRUE                          ~ "NS"
      ),
      DAP_1.5x = case_when(    # Significancia (FDR) + Difenrenciação expressa
        Status_Season %in% c("Summer_only", "Winter_only") ~ Status_Season,
        is.na(adj.P.Val)                                   ~ "Partial_NA",
        adj.P.Val < 0.05 & logFC >=  lfc_cutoff            ~ "Up_in_Summer",
        adj.P.Val < 0.05 & logFC <= -lfc_cutoff            ~ "Up_in_Winter",
        TRUE                                               ~ "NS"
      )
    ) %>%
    select(
      all_of(meta_cols), all_of(sample_cols),
      n_Summer, n_Winter, Mean_Summer, Mean_Winter,
      logFC, AveExpr, t, P.Value, adj.P.Val, B,
      Status_Season, DAP_1.5x
    ) %>%
    arrange(adj.P.Val)  # Ordenação das coluna na tabela final
  
  # Salva a tabela principal
  write_tsv(df_final, file.path(dir_stats, paste0("chl_", tissue_lower, "_svw_all_", date_tag, ".tsv")))
  
  
  # ... (construção e salvamento do resumo metadata_record e do dicionário col_dict) ...
  
  metadata_record <- tibble(
    Parametro = c(
      "Tecido", "Data_Execucao_Script", "Versao_Dados_Entrada_YYYYMMDD",
      "Arquivo_Entrada", "Total_Amostras", "Replicas_por_Estacao",
      "Escala_e_Normalizacao", "Modelo_eBayes", "Criterio_Filtro_NA",
      "Imputacao", "Sentido_Contraste", "Criterio_Significancia_Tabela",
      "Criterio_DAP_Graficos_GO", "N_Total_Entrada", "N_Retidas_Pos_Filtro",
      "N_Testadas_Quantitativamente", "N_Summer_only", "N_Winter_only",
      "N_Partial_NA", "N_Up_in_Summer_FDR005", "N_Up_in_Winter_FDR005",
      "N_Up_in_Summer_DAP1.5x", "N_Up_in_Winter_DAP1.5x", "N_NS"
    ),
    Valor = c(
      tissue_name, as.character(Sys.Date()), date_tag,
      basename(file_path), as.character(ncol(mat_norm)),
      paste0("Summer=", length(cols_sum), ", Winter=", length(cols_win)),
      "log2(MaxLFQ) com normalizeBetweenArrays(method = 'none')",
      "eBayes(trend = TRUE, robust = TRUE)",
      ">= 4 de 7 replicas validas em pelo menos 1 estacao",
      "Nenhuma (NAs preservados)",
      "Summer - Winter (logFC > 0: maior no Verao; logFC < 0: maior no Inverno)",
      "Benjamini-Hochberg adj.P.Val < 0.05 (sem corte de logFC)",
      "adj.P.Val < 0.05 & |logFC| >= 0.585 (1.5x)",
      as.character(nrow(mat_raw)), as.character(nrow(mat_norm)),
      as.character(sum(!is.na(df_final$adj.P.Val))),
      as.character(sum(df_final$Status_Season == "Summer_only")),
      as.character(sum(df_final$Status_Season == "Winter_only")),
      as.character(sum(df_final$Status_Season == "Partial_NA")),
      as.character(sum(df_final$Status_Season == "Up_in_Summer")),
      as.character(sum(df_final$Status_Season == "Up_in_Winter")),
      as.character(sum(df_final$DAP_1.5x == "Up_in_Summer")),
      as.character(sum(df_final$DAP_1.5x == "Up_in_Winter")),
      as.character(sum(df_final$Status_Season == "NS"))
    )
  )
  
  write_tsv(metadata_record, file.path(dir_qc, paste0("meta_chl_", tissue_lower, "_svw_", date_tag, ".tsv")))
  
  col_dict <- tibble(
    Coluna = names(df_final),
    Bloco = case_when(
      Coluna %in% meta_cols ~ "1_Identificacao",
      Coluna %in% sample_cols ~ "2_Intensidades_Log2",
      str_starts(Coluna, "n_|Mean_") ~ "3_Descritivas_Grupo",
      Coluna %in% c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B") ~ "4_Modelo_Linear_limma",
      TRUE ~ "5_Classificacao_Biologica"
    ),
    Formula_ou_Origem = case_when(
      Coluna == "Protein.Names" ~ "Identificador unico do grupo proteico (DIA-NN)",
      Coluna == "Genes" ~ "Simbolo genico anotado (DIA-NN)",
      Coluna == "First.Protein.Description" ~ "Descricao funcional da proteina lider",
      Coluna == "N.Sequences" ~ "Total de peptideos identificados",
      Coluna == "N.Proteotypic.Sequences" ~ "Total de peptideos proteotipicos",
      Coluna %in% sample_cols ~ "log2(MaxLFQ nativa DIA-NN); 0 convertido em NA, sem imputacao",
      Coluna == "n_Summer" ~ "Replicas validas em Summer (max = 7)",
      Coluna == "n_Winter" ~ "Replicas validas em Winter (max = 7)",
      Coluna == "Mean_Summer" ~ "Media das intensidades log2 validas em Summer",
      Coluna == "Mean_Winter" ~ "Media das intensidades log2 validas em Winter",
      Coluna == "logFC" ~ "Contraste linear limma: Mean_Summer - Mean_Winter",
      Coluna == "AveExpr" ~ "Intensidade media log2 global da proteina",
      Coluna == "t" ~ "Estatistica t moderada via eBayes(trend=TRUE, robust=TRUE)",
      Coluna == "P.Value" ~ "Valor-p nominal bilateral",
      Coluna == "adj.P.Val" ~ "Valor-p ajustado via Benjamini-Hochberg (FDR)",
      Coluna == "B" ~ "Log-odds posterior de abundancia diferencial",
      Coluna == "Status_Season" ~ "Classificacao estatistica (presenca estrita ou adj.P.Val < 0.05)",
      Coluna == "DAP_1.5x" ~ "Classificacao para graficos e GO (presenca estrita ou adj.P.Val < 0.05 & |logFC| >= 0.585)"
    ),
    Interpretacao_Biologica = case_when(
      Coluna %in% meta_cols ~ "Anotacao estrutural da proteina",
      Coluna %in% sample_cols ~ "Abundancia relativa log2 na replica",
      str_starts(Coluna, "n_") ~ "Completude amostral na estacao",
      str_starts(Coluna, "Mean_") ~ "Nivel medio de abundancia na estacao",
      Coluna == "logFC" ~ "logFC > 0: maior no Verao; logFC < 0: maior no Inverno",
      Coluna == "AveExpr" ~ "Abundancia basal media no tecido",
      Coluna == "t" ~ "Magnitude do efeito / erro padrao moderado",
      Coluna == "P.Value" ~ "Probabilidade sob H0 antes da correcao FDR",
      Coluna == "adj.P.Val" ~ "adj.P.Val < 0.05 define significancia estatistica",
      Coluna == "B" ~ "B > 0 indica probabilidade > 50% de mudanca",
      Coluna == "Status_Season" ~ "Summer_only, Winter_only, Up_in_Summer, Up_in_Winter, NS, Partial_NA",
      Coluna == "DAP_1.5x" ~ "Mesma estrutura de Status_Season exigindo mudanca minima de 1.5x"
    )
  )
  
  write_tsv(col_dict, file.path(dir_stats, paste0("dict_chl_", tissue_lower, "_svw_all_", date_tag, ".tsv")))
  
  saveRDS(
    list(
      fit = fit2, mat_norm = mat_norm, sample_meta = sample_meta,
      stats = df_final, metadata = metadata_record, col_dict = col_dict
    ),
    file = file.path(dir_rds, paste0("chl_", tissue_lower, "_svw_limma_", date_tag, ".rds"))
  )                       # MUDAR NOME DE OUTPUT
  
  print(metadata_record, n = Inf)
  invisible(metadata_record)
}


# ARQUIVOS DE ENTRADA
meta_leaf <- run_intra_tissue("Leaf", file.path(in_dir, "chl_leaf_svw_filt.tsv"))
meta_bark <- run_intra_tissue("Bark", file.path(in_dir, "chl_bark_svw_filt.tsv"))