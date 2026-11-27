##############################################################################
############ Script para procurar fasta com uma lista de IDs  ################
################ configurado para o banco de Eucalyptus ######################
##############################################################################
#### Fabricio Edgar de Moraes - ADAPTADE BY JOÃO CALVO   ######## 11-10-2018 #
##############################################################################


#### COMO USAR:

#### Não altere nada no script.
#### Crie uma lista (.txt) de IDs para procurar em um arqruivo multi-FASTA.
#### Não coloque cabeçalho na lista de IDs.
#### Abra o script no RStudio e clique em source
#### Siga os passos informados
####
#### Obs: este script usa o pacote "seqinr"


pacotes <- c("seqinr")

if(sum(as.numeric(!pacotes %in% installed.packages())) != 0){
  instalador <- pacotes[!pacotes %in% installed.packages()]
  for(i in 1:length(instalador)) {
    install.packages(instalador, dependencies = T)
    break()}
  sapply(pacotes, require, character = T) 
} else {
  sapply(pacotes, require, character = T) 
}

main_function <- function() {

winDialog(type = "ok", "Selecione a lista de IDs para buscar no FASTA.")
lista <- choose.files(caption = "Selecione a lista de IDs.", multi = F, filters = Filters[c("txt"),])
dir <- dirname(lista)

winDialog(type = "ok", "Selecione o arquivo multi-FASTA.")
fasta <- choose.files(caption = "Selecione o arquivo multi-FASTA.", multi = F)

saida <- winDialogString(message = "Digite o nome para salvar (Não utilize caracteres especiais).", default = "")

tamanho <- winDialogString(message = "Digite um número inteiro:", default = "5000")
tamanho <- suppressWarnings(as.numeric(tamanho))

if (is.na(tamanho) || !is.finite(tamanho) || tamanho != floor(tamanho)) {
  winDialog("ok", "Erro: digite um número inteiro válido.")
  stop("Entrada inválida.")
}

tamanho <- as.integer(tamanho)

lista_orig <- read.table(lista, header = FALSE, stringsAsFactors = F)
fasta_orig <- read.fasta(file = fasta, seqtype = "AA", as.string = T)
annot <- getAnnot(fasta_orig)
sequences <- getSequence(fasta_orig, as.string = T)
nao_encontrados <- NULL
results <- NULL

for(i in 1:dim(lista_orig)[1]) {
  sel_lista <- lista_orig[i, 1]
  temp_res <- grep(sel_lista, annot, fixed = T)
  if(length(temp_res) > 1) {
    stop(paste("ID: ", sel_lista, " - não é único no arquivo FASTA!"))
  } else if(length(temp_res) == 0) {
    nao_encontrados <- c(nao_encontrados, sel_lista)
  } else {
    results <- c(results, annot[[temp_res]][[1]], sequences[[temp_res]][[1]])
  }
  
}

n_sequencias <- length(results) / 2
n_arquivos <- ceiling(n_sequencias / tamanho)

base <- n_sequencias %/% n_arquivos
resto <- n_sequencias %% n_arquivos
quantidades <- rep(base, n_arquivos)

if (resto > 0) {
  quantidades[seq_len(resto)] <- quantidades[seq_len(resto)] + 1
}

# Gera os arquivos FASTA
inicio <- 1

for (i in seq_len(n_arquivos)) {
  fim <- inicio + quantidades[i] - 1
  
  # Cada sequência ocupa dois elementos: cabeçalho e sequência
  indices <- seq.int(2 * inicio - 1, 2 * fim)
  fasta_saida <- results[indices]
  
  # Nome e caminho do arquivo de saída
  arquivo <- file.path(dir,paste0(saida, i, ".fasta"))
  writeLines(fasta_saida, con = arquivo)
  
  cat("Arquivo:", basename(arquivo), "| Sequências:", quantidades[i], "\n")
  
  inicio <- fim + 1
}


if(length(nao_encontrados) > 0) {
  saida_2 <- paste0(dir,"/", saida)
  write.table(nao_encontrados, paste(saida_2, "-nao_encontrados.txt", sep = ""), quote = F, col.names = F, row.names = F)
  winDialog("ok", "Foi criado uma lista de IDs não encontrado(s)!")
  print("Foi criado uma lista de IDs não encontrado(s)!")
}
winDialog("ok", "Pronto!!!")
cat(paste("\nPronto!!! \n\n", "Pasta contendo o(s) arquivo(s) criado(s): ", getwd(), sep = "", "\n",
          "Número de sequências da Lista = ", dim(lista_orig)[1], "\n",
          "Seqências encontradas = ", length(results)/2), "\n") 

}


main_function()