# ============================================================================
# KEGG ANNOTATOR - PROTEINS WITH ONE OR MORE KO TERMS
# Input : tab-delimited .txt with Protein ID + KO (e.g., ko:K00016,ko:K01595)
# Output: Excel with ALL proteins, detailed KOs, metabolic groups and pathways
# Source: https://rest.kegg.jp/ (live KEGG) + KEGG BRITE br08901 classification
# No filtering of input KOs. No biological inference beyond KEGG membership.
# ============================================================================

rm(list = ls())

# ============================================================================
# 1) EDIT ONLY THIS SECTION FOR OTHER PROJECTS
# ============================================================================

# 1) EDIT ONLY THIS SECTION FOR OTHER PROJECTS

input.dir <- "C:/Users/Guilherme/Desktop/Doutorado_ESALQ-USP/1.2Dados_tese/Cloroplasto/2026/Folha_MBR_Final"

# Substitua pelo nome real do seu arquivo .txt
input.files <- c(
  Casca_MBR = "KOS.txt"
)

protein.column <- "IDS"
ko.column      <- "KEGG_ko"

output.dir  <- file.path(input.dir, "KEGG_annotation_results")
output.name <- "KEGG_protein_annotation_Folha_MBR.xlsx"

focus.groups <- c("Carbohydrate metabolism", "Energy metabolism")
focus.map.ids <- c("01200")

# Optional: groups highlighted in the carbon/energy-focused worksheet.
focus.groups <- c("Carbohydrate metabolism", "Energy metabolism")
focus.map.ids <- c("01200") # KEGG Carbon metabolism overview

# ============================================================================
# 2) PACKAGES
# ============================================================================

packages <- c("httr", "jsonlite", "openxlsx")
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

if (!dir.exists(input.dir)) stop("Input directory not found: ", input.dir)
dir.create(output.dir, showWarnings = FALSE, recursive = TRUE)

paths <- file.path(input.dir, unname(input.files))
if (any(!file.exists(paths))) {
  stop("Missing input files:\n", paste(paths[!file.exists(paths)], collapse = "\n"))
}

# ============================================================================
# 3) READ INPUTS AND SPLIT MULTIPLE KOs
# ============================================================================

extract_kos <- function(x) {
  if (is.na(x) || trimws(x) %in% c("", "-", "NA")) return(character(0))
  matched <- regmatches(x, gregexpr("K[0-9]{5}", x, perl = TRUE))[[1]]
  unique(matched)
}

protein.tables <- lapply(seq_along(paths), function(i) {
  dat <- read.delim(
    paths[i], header = TRUE, sep = "\t", quote = "\"", fill = TRUE,
    check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM"
  )
  if (!all(c(protein.column, ko.column) %in% names(dat))) {
    stop("Expected columns missing in ", basename(paths[i]),
         ". Found: ", paste(names(dat), collapse = ", "))
  }
  data.frame(
    Tissue = names(input.files)[i],
    Protein_ID = trimws(as.character(dat[[protein.column]])),
    KO_original = trimws(as.character(dat[[ko.column]])),
    stringsAsFactors = FALSE
  )
})

proteins <- do.call(rbind, protein.tables)
proteins <- proteins[!is.na(proteins$Protein_ID) & proteins$Protein_ID != "", ]
rownames(proteins) <- NULL
proteins$Input_row <- seq_len(nrow(proteins))

split.rows <- lapply(seq_len(nrow(proteins)), function(i) {
  codes <- extract_kos(proteins$KO_original[i])
  if (length(codes) == 0) codes <- NA_character_
  data.frame(Input_row = i, KO = codes, stringsAsFactors = FALSE)
})
protein.ko <- do.call(rbind, split.rows)
unique.kos <- sort(unique(na.omit(protein.ko$KO)))

cat("Input proteins:", nrow(proteins), "\n")
cat("Unique KOs to annotate:", length(unique.kos), "\n")

# ============================================================================
# 4) KEGG REST API - RETRIES AND RATE LIMIT (< 3 calls / second)
# ============================================================================

last.request <- Sys.time() - 1
kegg_request <- function(endpoint) {
  url <- paste0("https://rest.kegg.jp/", endpoint)
  for (attempt in 1:4) {
    elapsed <- as.numeric(difftime(Sys.time(), last.request, units = "secs"))
    if (!is.na(elapsed) && elapsed < 0.45) Sys.sleep(0.45 - elapsed)
    last.request <<- Sys.time()

    resp <- tryCatch(
      httr::GET(url, httr::timeout(120), httr::user_agent("Academic KEGG annotation R script")),
      error = function(e) e
    )
    if (inherits(resp, "response") && httr::status_code(resp) == 200) {
      return(httr::content(resp, as = "text", encoding = "UTF-8"))
    }
    # A valid KO may have no linked pathways (KEGG can return HTTP 404).
    if (inherits(resp, "response") && httr::status_code(resp) == 404 &&
        startsWith(endpoint, "link/pathway/")) return("")
    err <- if (inherits(resp, "response")) {
      paste("HTTP", httr::status_code(resp))
    } else conditionMessage(resp)
    message("Attempt ", attempt, " failed: ", endpoint, " (", err, ")")
    if (attempt < 4) Sys.sleep(attempt * 2)
  }
  stop("KEGG request failed: ", url, "\nCheck internet access or KEGG availability.")
}

parse_kegg_tsv <- function(text, cols = c("Key", "Value")) {
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0) {
    return(setNames(data.frame(a = character(), b = character()), cols))
  }
  parts <- strsplit(lines, "\t", fixed = TRUE)
  parts <- parts[lengths(parts) >= 2]
  if (length(parts) == 0) stop("Invalid KEGG tabular response")
  out <- data.frame(
    v1 = vapply(parts, `[`, character(1), 1),
    v2 = vapply(parts, function(v) paste(v[-1], collapse = " "), character(1)),
    stringsAsFactors = FALSE
  )
  names(out) <- cols
  out
}

# ============================================================================
# 5) OFFICIAL KO DESCRIPTIONS, PATHWAY NAMES AND CLASSIFICATION
# ============================================================================

cat("Downloading KEGG KO definitions...\n")
ko.def <- parse_kegg_tsv(kegg_request("list/ko"), c("KO", "KEGG_description"))
ko.def$KO <- sub("^ko:", "", ko.def$KO)
ko.def <- ko.def[!duplicated(ko.def$KO), ]

cat("Downloading KEGG pathway definitions...\n")
path.def <- parse_kegg_tsv(kegg_request("list/pathway"), c("PathwayID", "Pathway_name"))
path.def$MapID <- sub("^.*?([0-9]{5})$", "\\1", path.def$PathwayID, perl = TRUE)
path.def <- path.def[!duplicated(path.def$MapID), ]

cat("Downloading KEGG BRITE hierarchy (br08901)...\n")
brite <- jsonlite::fromJSON(
  kegg_request("get/br:br08901/json"), simplifyVector = FALSE
)

brite.rows <- list()
walk_brite <- function(node, parents = character()) {
  nm <- if (is.null(node$name)) "" else as.character(node$name)
  children <- node$children
  if (grepl("^[0-9]{5}(\\s|$)", nm, perl = TRUE)) {
    if ("Metabolism" %in% parents) {
      idx <- match("Metabolism", parents)
      metabolic.group <- if (length(parents) > idx) parents[idx + 1] else ""
    } else {
      metabolic.group <- ""
    }
    brite.rows[[length(brite.rows) + 1]] <<- data.frame(
      MapID = substr(nm, 1, 5),
      KEGG_class = if (length(parents)) parents[1] else "",
      KEGG_category = if (length(parents) >= 2) parents[2] else "",
      Metabolic_group = metabolic.group,
      stringsAsFactors = FALSE
    )
  }
  if (length(children) > 0) {
    for (ch in children) walk_brite(ch, c(parents, nm))
  }
}
walk_brite(brite)

if (length(brite.rows) == 0) stop("Could not parse KEGG BRITE hierarchy")
brite.table <- unique(do.call(rbind, brite.rows))
if (!all(c("Carbohydrate metabolism", "Energy metabolism") %in%
         brite.table$Metabolic_group)) {
  stop("KEGG BRITE metabolic hierarchy was not interpreted correctly.")
}

# BRITE is authoritative for broad groups, link/pathway is authoritative
# for KO-pathway assignments. This avoids guessing function from KO number.

# ============================================================================
# 6) KO -> PATHWAYS (BATCHED, ONE QUERY PER ~15 KOs)
# ============================================================================

cat("Retrieving pathway associations for the input KOs...\n")
links.list <- list()
batches <- split(unique.kos, ceiling(seq_along(unique.kos) / 15))
for (i in seq_along(batches)) {
  ids <- paste0("ko:", batches[[i]], collapse = "+")
  raw <- kegg_request(paste0("link/pathway/", ids))
  if (!nzchar(trimws(raw))) next
  dat <- parse_kegg_tsv(raw, c("KO", "PathwayID"))
  dat$KO <- sub("^ko:", "", dat$KO)
  dat$MapID <- sub("^.*?([0-9]{5})$", "\\1", dat$PathwayID, perl = TRUE)
  dat <- dat[dat$KO %in% unique.kos & grepl("^[0-9]{5}$", dat$MapID), ]
  links.list[[length(links.list) + 1]] <- dat
  cat("Batch", i, "of", length(batches), "completed\n")
}

if (length(links.list) > 0) {
  links <- unique(do.call(rbind, links.list))
} else {
  links <- data.frame(KO = character(), PathwayID = character(), MapID = character())
}

if (length(unique.kos) > 10 && nrow(links) == 0) {
  stop("No KO-pathway links retrieved from KEGG. Check KEGG responses.")
}

links <- merge(links, path.def[, c("MapID", "Pathway_name")],
               by = "MapID", all.x = TRUE, sort = FALSE)
links <- merge(links, brite.table, by = "MapID", all.x = TRUE, sort = FALSE)
links$Pathway_name[is.na(links$Pathway_name)] <- ""
links$KEGG_class[is.na(links$KEGG_class)] <- ""
links$KEGG_category[is.na(links$KEGG_category)] <- ""
links$Metabolic_group[is.na(links$Metabolic_group)] <- ""
links$Is_metabolic <- links$Metabolic_group != ""
links$Focus_carbon_energy <- links$Metabolic_group %in% focus.groups |
  links$MapID %in% focus.map.ids

# ============================================================================
# 7) AGGREGATE ANNOTATIONS PER KO
# ============================================================================

collapse_unique <- function(v) {
  v <- unique(trimws(as.character(v)))
  v <- v[!is.na(v) & nzchar(v) & v != "NA"]
  if (length(v) == 0) "" else paste(v, collapse = " | ")
}

ko.summary <- do.call(rbind, lapply(unique.kos, function(k) {
  a <- links[links$KO == k, , drop = FALSE]
  desc <- ko.def$KEGG_description[match(k, ko.def$KO)]
  if (length(desc) == 0 || is.na(desc)) desc <- ""
  data.frame(
    KO = k,
    KEGG_description = desc,
    Metabolic_group = collapse_unique(a$Metabolic_group),
    KEGG_pathways_metabolic = collapse_unique(a$Pathway_name[a$Is_metabolic]),
    KEGG_pathways_all = collapse_unique(a$Pathway_name),
    KEGG_category_all = collapse_unique(paste(a$KEGG_class, a$KEGG_category, sep = " > ")),
    Focus_carbon_energy = if (any(a$Focus_carbon_energy)) "YES" else "NO",
    KO_status = if (!nzchar(desc)) "KO_NOT_FOUND" else if (nrow(a) == 0) "NO_LINKED_PATHWAY" else "OK",
    KEGG_URL = paste0("https://www.kegg.jp/entry/", k),
    stringsAsFactors = FALSE
  )
}))

# In case all inputs have no KO, create an empty mapping table.
if (is.null(ko.summary)) {
  ko.summary <- data.frame(KO = character(), KEGG_description = character(),
    Metabolic_group = character(), KEGG_pathways_metabolic = character(),
    KEGG_pathways_all = character(), KEGG_category_all = character(),
    Focus_carbon_energy = character(), KO_status = character(),
    KEGG_URL = character())
}

# Keep one row per original Protein x KO, including proteins without KO.
ko.detail <- merge(protein.ko, ko.summary, by = "KO", all.x = TRUE, sort = FALSE)
ko.detail <- merge(ko.detail, proteins[, c("Input_row", "Tissue", "Protein_ID")],
                   by = "Input_row", all.x = TRUE, sort = FALSE)
ko.detail <- ko.detail[order(ko.detail$Input_row, ko.detail$KO), ]
ko.detail$KO_status[is.na(ko.detail$KO)] <- "NO_KO_ASSIGNED"
ko.detail <- ko.detail[, c(
  "Tissue", "Protein_ID", "KO", "KEGG_description", "Metabolic_group",
  "KEGG_pathways_metabolic", "KEGG_pathways_all", "KEGG_category_all",
  "Focus_carbon_energy", "KO_status", "KEGG_URL", "Input_row"
)]

# One row per protein, regardless of KO availability.
protein.summary <- do.call(rbind, lapply(seq_len(nrow(proteins)), function(i) {
  a <- ko.detail[ko.detail$Input_row == i & !is.na(ko.detail$KO), ]
  data.frame(
    Tissue = proteins$Tissue[i],
    Protein_ID = proteins$Protein_ID[i],
    KO_original = proteins$KO_original[i],
    KO = collapse_unique(a$KO),
    KEGG_description = collapse_unique(a$KEGG_description),
    Metabolic_group = collapse_unique(a$Metabolic_group),
    KEGG_pathways_metabolic = collapse_unique(a$KEGG_pathways_metabolic),
    KEGG_pathways_all = collapse_unique(a$KEGG_pathways_all),
    Focus_carbon_energy = if (any(a$Focus_carbon_energy == "YES")) "YES" else "NO",
    Status = if (nrow(a) == 0) "NO_KO_ASSIGNED" else
      if (any(a$KO_status == "KO_NOT_FOUND")) "CHECK_KO" else "OK",
    stringsAsFactors = FALSE
  )
}))

# Expanded: Protein x KO x pathway, with hierarchy attached.
path.details <- merge(
  ko.detail[, c("Tissue", "Protein_ID", "KO", "KEGG_description", "Input_row")],
  links[, c("KO", "MapID", "Pathway_name", "KEGG_class", "KEGG_category",
             "Metabolic_group", "Is_metabolic", "Focus_carbon_energy")],
  by = "KO", all.x = TRUE, sort = FALSE
)
path.details <- path.details[order(path.details$Input_row, path.details$KO), ]
path.details$Pathway_URL <- ifelse(is.na(path.details$MapID), "",
                                  paste0("https://www.kegg.jp/pathway/map", path.details$MapID))
path.details <- path.details[, c("Tissue", "Protein_ID", "KO", "KEGG_description",
  "MapID", "Pathway_name", "KEGG_class", "KEGG_category", "Metabolic_group",
  "Is_metabolic", "Focus_carbon_energy", "Pathway_URL")]

focus.proteins <- protein.summary[protein.summary$Focus_carbon_energy == "YES", ]

# QC: confirms that no protein was lost in the output.
qc <- do.call(rbind, lapply(unique(proteins$Tissue), function(t) {
  a <- protein.summary[protein.summary$Tissue == t, ]
  b <- ko.detail[ko.detail$Tissue == t, ]
  data.frame(
    Tissue = t,
    Input_proteins = nrow(a),
    Proteins_with_KO = sum(a$KO != ""),
    Proteins_without_KO = sum(a$KO == ""),
    Unique_KOs = length(unique(na.omit(b$KO))),
    Multi_KO_proteins = sum(vapply(strsplit(a$KO, " | ", fixed = TRUE),
      function(x) length(x) > 1 && any(nzchar(x)), logical(1))),
    Proteins_carbon_energy_focus = sum(a$Focus_carbon_energy == "YES"),
    KO_missing_in_KEGG = length(unique(b$KO[b$KO_status == "KO_NOT_FOUND"])),
    stringsAsFactors = FALSE
  )
}))

if (nrow(protein.summary) != nrow(proteins)) {
  stop("Quality control failed: some input proteins were lost")
}

# ============================================================================
# 8) WRITE EXCEL WITH FILTERS AND FORMATTING
# ============================================================================

sources <- data.frame(
  Item = c("KO definitions", "KO to pathways", "Pathway names", "Pathway hierarchy",
           "Date retrieved", "Input directory", "Focus categories"),
  Value = c("https://rest.kegg.jp/list/ko",
            "https://rest.kegg.jp/link/pathway/ko:K00016",
            "https://rest.kegg.jp/list/pathway",
            "https://rest.kegg.jp/get/br:br08901/json",
            as.character(Sys.Date()), input.dir,
            paste(c(focus.groups, paste0("map", focus.map.ids)), collapse = "; ")),
  stringsAsFactors = FALSE
)

sheets <- list(
  Protein_summary = protein.summary,
  Carbon_energy_focus = focus.proteins,
  Protein_KO_details = ko.detail[, setdiff(names(ko.detail), "Input_row")],
  Protein_KO_pathways = path.details,
  KO_reference = ko.summary,
  QC = qc,
  KEGG_sources = sources
)

wb <- openxlsx::createWorkbook()
header.style <- openxlsx::createStyle(fgFill = "#17365D", fontColour = "#FFFFFF",
                                      textDecoration = "bold", valign = "center")
for (nm in names(sheets)) {
  x <- sheets[[nm]]
  openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, nm, x, keepNA = FALSE, withFilter = nrow(x) > 0)
  if (ncol(x) > 0) {
    openxlsx::addStyle(wb, nm, header.style, rows = 1, cols = seq_len(ncol(x)), gridExpand = TRUE)
    openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(x)), widths = 24)
    wide <- which(grepl("description|pathways|Pathway_name|group|KEGG_category", names(x),
                       ignore.case = TRUE))
    if (length(wide)) openxlsx::setColWidths(wb, nm, cols = wide, widths = 48)
    openxlsx::freezePane(wb, nm, firstRow = TRUE)
  }
}

out.file <- file.path(output.dir, output.name)
openxlsx::saveWorkbook(wb, out.file, overwrite = TRUE)
cat("\nSUCCESS. Excel saved at:\n", out.file, "\n\n")
print(qc)
cat("\nIMPORTANT: KO membership in a KEGG pathway is not experimental evidence of activity.\n")

