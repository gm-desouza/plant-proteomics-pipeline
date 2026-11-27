# 09_chl_enrichment_validation.R
# Validacao do enriquecimento organelar (cloroplastos e mitocondrias) na casca e cambio de E. grandis:
# Comparacao pareada entre extratos totais (DDA/MaxQuant) e fracoes isoladas (DIA/DIA-NN)

library(tidyverse)
library(writexl)

# 1. Diretorios e arquivos oficiais ----
raw_chl_dir <- "C:/Users/Guilherme/PhD/01.Data.Analysis/01.raw/chl"
raw_mit_dir <- "C:/Users/Guilherme/PhD/01.Data.Analysis/01.raw/mit"
ref_dir     <- "C:/Users/Guilherme/PhD/01.Data.Analysis/00.ref.data"
out_base    <- "C:/Users/Guilherme/PhD/01.Data.Analysis/04.out.procd/chl"
dir_stats   <- file.path(out_base, "01.quant.stats")
dir_qc      <- file.path(out_base, "02.qc.diagnostics")

get_latest_file <- function(dir_path, pattern) {
  files <- list.files(dir_path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) stop("Arquivo nao encontrado: ", pattern)
  sort(files, decreasing = TRUE)[1]
}

# Arquivos brutos
file_bark_iso <- file.path(raw_chl_dir, "chl_bark_svw_raw.tsv")
file_bark_tot <- file.path(raw_chl_dir, "exemple_bark.tsv")
file_cam_iso  <- file.path(raw_mit_dir, "mit_cam_winter_raw.tsv")
file_cam_tot  <- file.path(raw_mit_dir, "proteinGroups_cambio.tsv")
file_ref      <- get_latest_file(ref_dir, "uniprot.*71139.*\\.rds$")

df_up <- readRDS(file_ref)

# 2. Regras funcionais oficiais (Cloroplasto, Fotossintese e Mitocondria) ----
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

regex_mitochondria_ev <- regex(
  paste(
    "mitochondri|tricarboxylic acid cycle|citrate cycle|oxidative phosphorylation",
    "respiratory chain|cytochrome c oxidase|cytochrome b-c1|NADH dehydrogenase.*ubiquinone",
    "succinate dehydrogenase|alternative oxidase|pyruvate dehydrogenase.*mitochondri",
    "isocitrate dehydrogenase.*NAD|2-oxoglutarate dehydrogenase|malate dehydrogenase.*mitochondri",
    "ATP synthase.*mitochondri|TOM complex|TIM complex|porin.*mitochondri|VDAC",
    "GO:0005739|GO:0005740|GO:0005743|GO:0005759|GO:0006099|GO:0022904",
    sep = "|"
  ),
  ignore_case = TRUE
)

# 3. Classificacao da base mestre UniProt (00.ref.data) ----
col_entry <- intersect(c("Entry", "Accession", "primaryAccession"), colnames(df_up))[1]
col_gene  <- intersect(c("Gene_Names", "Gene Names", "Genes", "Gene_Name"), colnames(df_up))[1]

annot_clean <- df_up %>%
  mutate(
    full_text      = paste(Protein_Name, GO_BP, GO_CC, Keywords, Pathway, sep = " | "),
    hit_photo_raw  = str_detect(full_text, regex_photochem_inc),
    hit_photo_exc  = str_detect(Protein_Name, regex_photochem_exc),
    hit_calvin_raw = str_detect(full_text, regex_calvin_inc),
    has_chloro_ev  = str_detect(
      paste(GO_CC, Keywords, Protein_Name, Pathway, GO_BP),
      regex_chloroplast_ev
    ),
    has_mito_ev    = str_detect(
      paste(GO_CC, Keywords, Protein_Name, Pathway, GO_BP),
      regex_mitochondria_ev
    ),
    is_photosyn    = coalesce((hit_calvin_raw & has_chloro_ev) | (hit_photo_raw & !hit_photo_exc), FALSE),
    is_chl         = coalesce(has_chloro_ev | is_photosyn, FALSE),
    is_mit         = coalesce(has_mito_ev, FALSE),
    raw_locus_src  = if (!is.na(col_gene)) paste(.data[[col_gene]], full_text) else full_text,
    locus_std      = str_extract(raw_locus_src, "(?i)(Eucgr\\.[A-Z][0-9]{5}|EUGRSUZ_[A-Z][0-9]{5})") %>%
      str_replace("(?i)^EUGRSUZ_", "Eucgr.") %>%
      str_replace("^eucgr\\.", "Eucgr.") %>%
      str_replace("^Eucgr\\.([a-z])", ~ paste0("Eucgr.", toupper(.x)))
  )

map_uniprot <- annot_clean %>%
  distinct(.data[[col_entry]], .keep_all = TRUE) %>%
  select(Entry = all_of(col_entry), is_chl, is_photosyn, is_mit)

map_locus <- annot_clean %>%
  filter(!is.na(locus_std)) %>%
  group_by(locus_std) %>%
  summarise(
    is_chl      = any(is_chl, na.rm = TRUE),
    is_photosyn = any(is_photosyn, na.rm = TRUE),
    is_mit      = any(is_mit, na.rm = TRUE),
    .groups     = "drop"
  )

# 4. Funcoes padronizadas de parse e anotacao (DIA-NN e MaxQuant) ----
processar_diann <- function(caminho_tsv, tecido_nome, fracao_nome) {
  df <- read_tsv(caminho_tsv, show_col_types = FALSE)
  cols_int <- colnames(df)[7:ncol(df)]
  
  df %>%
    filter(rowSums(across(all_of(cols_int), ~ !is.na(.x) & .x > 0)) > 0) %>%
    mutate(
      Tecido      = tecido_nome,
      Fracao      = fracao_nome,
      Metodo      = "DIA / DIA-NN",
      first_entry = str_split_i(Protein.Group, ";", 1),
      locus_std   = str_extract(Genes, "(?i)(Eucgr\\.[A-Z][0-9]{5}|EUGRSUZ_[A-Z][0-9]{5})") %>%
        str_replace("(?i)^EUGRSUZ_", "Eucgr.") %>%
        str_replace("^eucgr\\.", "Eucgr.")
    ) %>%
    left_join(map_uniprot, by = c("first_entry" = "Entry")) %>%
    left_join(map_locus,   by = "locus_std", suffix = c("_up", "_loc")) %>%
    transmute(
      Tecido,
      Fracao,
      Metodo,
      ID_Original = first_entry,
      Locus       = locus_std,
      is_chl      = coalesce(is_chl_up, is_chl_loc, FALSE),
      is_photosyn = coalesce(is_photosyn_up, is_photosyn_loc, FALSE),
      is_mit      = coalesce(is_mit_up, is_mit_loc, FALSE)
    )
}

processar_maxquant <- function(caminho_tsv, tecido_nome, fracao_nome, regex_cols_int = "^Intensity [0-9]+CX") {
  df <- read_tsv(caminho_tsv, show_col_types = FALSE)
  cols_int <- grep(regex_cols_int, colnames(df), value = TRUE)
  if (length(cols_int) == 0) cols_int <- grep("^Intensity [0-9]+", colnames(df), value = TRUE)
  
  df %>%
    filter(
      is.na(`Potential contaminant`) | `Potential contaminant` != "+",
      is.na(Decoy) | Decoy != "+",
      is.na(`Only identified by site`) | `Only identified by site` != "+"
    ) %>%
    filter(rowSums(across(all_of(cols_int), ~ !is.na(.x) & .x > 0)) > 0) %>%
    mutate(
      Tecido       = tecido_nome,
      Fracao       = fracao_nome,
      Metodo       = "DDA / MaxQuant",
      first_maj_id = str_split_i(`Majority protein IDs`, ";", 1),
      locus_std    = str_extract(first_maj_id, "Eucgr\\.[A-Z][0-9]{5}"),
      fasta_txt    = coalesce(`Fasta headers`, "")
    ) %>%
    left_join(map_locus, by = "locus_std") %>%
    mutate(
      has_chl_fasta = str_detect(fasta_txt, regex_chloroplast_ev),
      is_pho_fasta  = (str_detect(fasta_txt, regex_calvin_inc) & has_chl_fasta) |
        (str_detect(fasta_txt, regex_photochem_inc) & !str_detect(fasta_txt, regex_photochem_exc)),
      is_mit_fasta  = str_detect(fasta_txt, regex_mitochondria_ev)
    ) %>%
    transmute(
      Tecido,
      Fracao,
      Metodo,
      ID_Original = first_maj_id,
      Locus       = locus_std,
      is_photosyn = coalesce(is_photosyn, is_pho_fasta, FALSE),
      is_chl      = coalesce(is_chl, has_chl_fasta | is_photosyn, FALSE),
      is_mit      = coalesce(is_mit, is_mit_fasta, FALSE)
    )
}

# 5. Processamento dos 4 conjuntos ----
auditoria_todas <- bind_rows(
  processar_maxquant(file_bark_tot, "Casca",           "Extrato total (não isolado)",         "^Intensity [0-9]+CX"),
  processar_diann(   file_bark_iso, "Casca",           "Fração cloroplastidial isolada"),
  processar_maxquant(file_cam_tot,  "Câmbio vascular", "Extrato total (não isolado)",         "^Intensity [0-9]+CX"),
  processar_diann(   file_cam_iso,  "Câmbio vascular", "Fração organelar/mitocondrial isolada")
)

# 6. Resumo quantitativo + Fator de Enriquecimento (FE) por tecido ----
resumo_validacao <- auditoria_todas %>%
  group_by(Tecido, Fracao, Metodo) %>%
  summarise(
    Total_Proteinas      = n(),
    Cloroplastidiais_N   = sum(is_chl),
    Cloroplastidiais_Pct = round(100 * Cloroplastidiais_N / Total_Proteinas, 1),
    Fotossinteticas_N    = sum(is_photosyn),
    Fotossinteticas_Pct  = round(100 * Fotossinteticas_N / Total_Proteinas, 1),
    Mitocondriais_N      = sum(is_mit),
    Mitocondriais_Pct    = round(100 * Mitocondriais_N / Total_Proteinas, 1),
    .groups              = "drop"
  ) %>%
  group_by(Tecido) %>%
  mutate(
    FE_Cloroplasto  = round(Cloroplastidiais_Pct / first(Cloroplastidiais_Pct), 2),
    FE_Fotossintese = round(Fotossinteticas_Pct  / first(Fotossinteticas_Pct),  2),
    FE_Mitocondria  = round(Mitocondriais_Pct    / first(Mitocondriais_Pct),    2)
  ) %>%
  ungroup()

# 7. Exportacao padronizada (01.quant.stats e 02.qc.diagnostics) ----
write_tsv(resumo_validacao,  file.path(dir_stats, "chl_tab_enrichment_validation.tsv"))
write_xlsx(resumo_validacao, file.path(dir_stats, "chl_tab_enrichment_validation.xlsx"))
write_tsv(auditoria_todas,   file.path(dir_qc,    "meta_chl_enrichment_validation.tsv"))

print(resumo_validacao, width = Inf)