# 03_annotate_photosynthesis.R
# Curadoria funcional via referencia local (00.ref.data) para Fotossintese:
# Etapa Fotoquimica (Antenas, PSI, PSII, ETC, ATP Sintase, Reparo) + Ciclo de Calvin-Benson (incluindo Regulacao)

library(tidyverse)

ref_dir   <- "C:/Users/Guilherme/PhD/01.Data.Analysis/00.ref.data"
in_dir    <- "C:/Users/Guilherme/PhD/01.Data.Analysis/03.procd/chl"
out_base  <- "C:/Users/Guilherme/PhD/01.Data.Analysis/04.out.procd/chl"
dir_stats <- file.path(out_base, "01.quant.stats")
dir_qc    <- file.path(out_base, "02.qc.diagnostics")

get_latest_file <- function(dir_path, pattern) {
  files <- list.files(dir_path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) stop("Arquivo nao encontrado: ", pattern)
  sort(files, decreasing = TRUE)[1]
}

# Busca flexivel: aceita o nome atual (uniprot_71139_full_...) ou o futuro sem data
file_ref         <- get_latest_file(ref_dir, "uniprot.*71139.*\\.rds$")
file_leaf_stats  <- get_latest_file(dir_stats, "^chl_leaf_svw_all_[0-9]{8}\\.tsv$")
file_bark_stats  <- get_latest_file(dir_stats, "^chl_bark_svw_all_[0-9]{8}\\.tsv$")
file_inter_stats <- get_latest_file(dir_stats, "^chl_inter_tissue_all_[0-9]{8}\\.tsv$")

date_tag <- str_extract(basename(file_inter_stats), "[0-9]{8}")
df_up    <- readRDS(file_ref)
df_leaf  <- read_tsv(file_leaf_stats,  show_col_types = FALSE)
df_bark  <- read_tsv(file_bark_stats,  show_col_types = FALSE)
df_inter <- read_tsv(file_inter_stats, show_col_types = FALSE)


# 1. Regras de inclusao e exclusao funcional
regex_photochem_inc <- regex(
  paste(
    "photosystem|light-harvesting|chlorophyll a-b binding|oxygen-evolving",
    "cytochrome b6|plastocyanin|ferredoxin|photosynthetic electron transport",
    "ATP synthase.*chloroplast|Maintenance of Photosystem|PsbP|PsbQ|PsbO|Psb27|Psb28|Psb33",
    "ycf3|ycf4|HCF136|STN7|STN8|PGR5|PGRL1|FtsH.*chloroplast|Deg.*protease.*chloroplast",
    "GO:0019684|GO:0009765|GO:0009767|GO:0009772|GO:0010207|GO:0042548",
    sep = "|"
  ),
  ignore_case = TRUE
)

regex_photochem_exc <- regex(
  "sulfite reductase|nitrite reductase|glutamate synthase",
  ignore_case = TRUE
)

regex_calvin_inc <- regex(
  paste(
    "calvin cycle|reductive pentose-phosphate|ribulose bisphosphate carboxylase",
    "phosphoribulokinase|sedoheptulose-1,7-bisphosphatase|transketolase",
    "ribulose-phosphate 3-epimerase|ribose-5-phosphate isomerase",
    "glyceraldehyde-3-phosphate dehydrogenase|phosphoglycerate kinase",
    "fructose-bisphosphate aldolase|fructose-1,6-bisphosphatase",
    "ribulose bisphosphate carboxylase/oxygenase activase|rubisco activase|CP12",
    "ferredoxin-thioredoxin reductase|thioredoxin f|thioredoxin m|rubisco accumulation",
    "GO:0019253|GO:0015977|GO:0010103",
    sep = "|"
  ),
  ignore_case = TRUE
)

regex_chloroplast_ev <- regex(
  "chloroplast|plastid|thylakoid|photosystem|rubisco|ribulose|Calvin cycle|CP12|thioredoxin",
  ignore_case = TRUE
)

# 2. Classificacao hierarquica (Pathway -> Subpathway)
df_up_annotated <- df_up %>%
  mutate(
    full_text = paste(Protein_Name, GO_BP, GO_CC, Keywords, Pathway, sep = " | "),
    hit_photo_raw  = str_detect(full_text, regex_photochem_inc),
    hit_photo_exc  = str_detect(Protein_Name, regex_photochem_exc),
    hit_calvin_raw = str_detect(full_text, regex_calvin_inc),
    has_chloro_ev  = str_detect(
      paste(GO_CC, Keywords, Protein_Name, Pathway, GO_BP),
      regex_chloroplast_ev
    ),
    Pathway_Group = case_when(
      hit_calvin_raw & has_chloro_ev  ~ "Calvin_Cycle",
      hit_photo_raw  & !hit_photo_exc ~ "Photochemical_Pathway",
      TRUE                            ~ NA_character_
    ),
    Subpathway = case_when(
      Pathway_Group == "Photochemical_Pathway" & str_detect(full_text, regex("repair|assembly|maintenance|ycf3|ycf4|HCF136|Psb27|Psb28|Psb33|STN7|STN8|PGR5|PGRL1|FtsH|Deg|GO:0010207", ignore_case = TRUE)) ~ "Photochemical_Repair_Assembly",
      Pathway_Group == "Photochemical_Pathway" & str_detect(Protein_Name, regex("chlorophyll a-b binding|light-harvesting", ignore_case = TRUE)) ~ "LHC_Antenna",
      Pathway_Group == "Photochemical_Pathway" & str_detect(Protein_Name, regex("Photosystem I\\b|Psa", ignore_case = TRUE)) ~ "Photosystem_I",
      Pathway_Group == "Photochemical_Pathway" & str_detect(Protein_Name, regex("Photosystem II|Psb|oxygen-evolving", ignore_case = TRUE)) ~ "Photosystem_II_OEC",
      Pathway_Group == "Photochemical_Pathway" & str_detect(Protein_Name, regex("ATP synthase", ignore_case = TRUE)) ~ "ATP_Synthase",
      Pathway_Group == "Photochemical_Pathway" & str_detect(Protein_Name, regex("cytochrome b6|plastoquinol|plastocyanin|ferredoxin", ignore_case = TRUE)) ~ "Electron_Transport_Chain",
      Pathway_Group == "Photochemical_Pathway" ~ "Other_Photochemical",
      
      Pathway_Group == "Calvin_Cycle" & str_detect(full_text, regex("activase|assembly|CP12|thioredoxin|accumulation|chaperon|GO:0010103", ignore_case = TRUE)) ~ "Calvin_Regulation_Assembly",
      Pathway_Group == "Calvin_Cycle" & str_detect(Protein_Name, regex("ribulose bisphosphate carboxylase", ignore_case = TRUE)) ~ "RuBisCO_Carboxylation",
      Pathway_Group == "Calvin_Cycle" & str_detect(Protein_Name, regex("glyceraldehyde-3-phosphate|phosphoglycerate kinase", ignore_case = TRUE)) ~ "Reduction_Phase",
      Pathway_Group == "Calvin_Cycle" ~ "RuBP_Regeneration",
      TRUE ~ NA_character_
    ),
    Audit_Note = case_when(
      hit_calvin_raw & has_chloro_ev  ~ "Included: Calvin Cycle",
      hit_calvin_raw & !has_chloro_ev ~ "Excluded: Cytosolic/glycolytic/PPP isoform",
      hit_photo_raw  & !hit_photo_exc ~ "Included: Photochemical Pathway",
      hit_photo_raw  & hit_photo_exc  ~ "Excluded: Non-photosynthetic Fd enzyme (S/N)",
      TRUE                            ~ NA_character_
    )
  )

# 3. Extrair apenas colunas essenciais (estatisticas + KEGG_ID)
leaf_essential <- df_leaf %>%
  select(
    Protein.Names,
    logFC_Leaf_SvW     = logFC,
    adj.P.Val_Leaf_SvW = adj.P.Val,
    Status_Leaf_SvW    = DAP_1.5x
  )

bark_essential <- df_bark %>%
  select(
    Protein.Names,
    logFC_Bark_SvW     = logFC,
    adj.P.Val_Bark_SvW = adj.P.Val,
    Status_Bark_SvW    = DAP_1.5x
  )

inter_essential <- df_inter %>%
  select(
    Protein.Names,
    Protein_Description       = First.Protein.Description,
    logFC_Inter_Overall       = logFC_Overall,
    adj.P.Val_Inter_Overall   = adj.P.Val_Overall,
    Status_Inter_Overall      = DAP_Overall_1.5x,
    logFC_Inter_Summer        = logFC_Summer,
    adj.P.Val_Inter_Summer    = adj.P.Val_Summer,
    Status_Inter_Summer       = Status_Summer,
    logFC_Inter_Winter        = logFC_Winter,
    adj.P.Val_Inter_Winter    = adj.P.Val_Winter,
    Status_Inter_Winter       = Status_Winter,
    logFC_Interaction         = logFC_Interaction,
    adj.P.Val_Interaction     = adj.P.Val_Interaction
  )

df_mapped_all <- inter_essential %>%
  mutate(join_key = str_split_i(Protein.Names, ";", 1)) %>%
  left_join(
    df_up_annotated %>% select(Entry_Name, KEGG_ID = KEGG_ID_clean, Pathway = Pathway_Group, Subpathway, Audit_Note),
    by = c("join_key" = "Entry_Name")
  ) %>%
  select(-join_key)

df_photosynthesis <- df_mapped_all %>%
  filter(!is.na(Pathway)) %>%
  select(-Audit_Note) %>%
  left_join(leaf_essential, by = "Protein.Names") %>%
  left_join(bark_essential, by = "Protein.Names") %>%
  select(
    Protein.Names, Protein_Description, KEGG_ID, Pathway, Subpathway,
    logFC_Leaf_SvW, adj.P.Val_Leaf_SvW, Status_Leaf_SvW,
    logFC_Bark_SvW, adj.P.Val_Bark_SvW, Status_Bark_SvW,
    logFC_Inter_Overall, adj.P.Val_Inter_Overall, Status_Inter_Overall,
    logFC_Inter_Summer, adj.P.Val_Inter_Summer, Status_Inter_Summer,
    logFC_Inter_Winter, adj.P.Val_Inter_Winter, Status_Inter_Winter,
    logFC_Interaction, adj.P.Val_Interaction
  ) %>%
  arrange(Pathway, Subpathway, adj.P.Val_Inter_Overall)

write_tsv(
  df_photosynthesis,
  file.path(dir_stats, paste0("chl_photosynthesis_stats_", date_tag, ".tsv"))
)

# 4. Resumo por Via e Sub-via
summary_subpathways <- df_photosynthesis %>%
  group_by(Pathway, Subpathway) %>%
  summarise(
    N_Total                = n(),
    N_Com_KEGG_ID          = sum(!is.na(KEGG_ID) & KEGG_ID != ""),
    Leaf_Up_Summer_1.5x    = sum(Status_Leaf_SvW == "Up_in_Summer", na.rm = TRUE),
    Leaf_Up_Winter_1.5x    = sum(Status_Leaf_SvW == "Up_in_Winter", na.rm = TRUE),
    Bark_Up_Summer_1.5x    = sum(Status_Bark_SvW == "Up_in_Summer", na.rm = TRUE),
    Bark_Up_Winter_1.5x    = sum(Status_Bark_SvW == "Up_in_Winter", na.rm = TRUE),
    Inter_Up_Leaf_1.5x     = sum(Status_Inter_Overall == "Up_in_Leaf", na.rm = TRUE),
    Inter_Up_Bark_1.5x     = sum(Status_Inter_Overall == "Up_in_Bark", na.rm = TRUE),
    Inter_Leaf_only        = sum(Status_Inter_Overall == "Leaf_only", na.rm = TRUE),
    Inter_Bark_only        = sum(Status_Inter_Overall == "Bark_only", na.rm = TRUE),
    Interaction_FDR005     = sum(adj.P.Val_Interaction < 0.05, na.rm = TRUE),
    .groups = "drop"
  )

write_tsv(
  summary_subpathways,
  file.path(dir_stats, paste0("chl_photosynthesis_summary_", date_tag, ".tsv"))
)

# 5. Metadados de rastreabilidade
meta_photosynthesis <- tibble(
  Parametro = c(
    "Data_Execucao", "Versao_Dados_YYYYMMDD", "Arquivo_Referencia_Local",
    "TaxID", "Subvias_Photochemical", "Subvias_Calvin_Benson",
    "Total_Photochemical_Retidas", "Total_Calvin_Benson_Retidas",
    "Excluidas_Cofator_Fd_SN", "Excluidas_Isoformas_Citosolicas"
  ),
  Valor = c(
    as.character(Sys.Date()), date_tag, basename(file_ref),
    "71139 (Eucalyptus grandis)",
    "LHC_Antenna; Photosystem_II_OEC; Photosystem_I; Electron_Transport_Chain; ATP_Synthase; Photochemical_Repair_Assembly",
    "RuBisCO_Carboxylation; Reduction_Phase; RuBP_Regeneration; Calvin_Regulation_Assembly",
    as.character(sum(df_photosynthesis$Pathway == "Photochemical_Pathway")),
    as.character(sum(df_photosynthesis$Pathway == "Calvin_Cycle")),
    as.character(sum(df_mapped_all$Audit_Note == "Excluded: Non-photosynthetic Fd enzyme (S/N)", na.rm = TRUE)),
    as.character(sum(df_mapped_all$Audit_Note == "Excluded: Cytosolic/glycolytic/PPP isoform", na.rm = TRUE))
  )
)

write_tsv(
  meta_photosynthesis,
  file.path(dir_qc, paste0("meta_chl_photosynthesis_", date_tag, ".tsv"))
)

saveRDS(
  list(
    stats    = df_photosynthesis,
    summary  = summary_subpathways,
    metadata = meta_photosynthesis
  ),
  file = file.path(in_dir, paste0("chl_photosynthesis_", date_tag, ".rds"))
)

print(summary_subpathways, n = Inf, width = Inf)