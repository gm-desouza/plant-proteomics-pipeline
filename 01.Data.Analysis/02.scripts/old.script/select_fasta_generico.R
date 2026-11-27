##############################################################################
############ Script para procurar fasta com uma lista de IDs  ################
################ configurado para o banco de Eucalyptus ######################
##############################################################################
############ Fabricio Edgar de Moraes ######## 09-08-2018 ####################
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
winDialog(type = "ok", "Selecione o arquivo multi-FASTA.")
fasta <- choose.files(caption = "Selecione o arquivo multi-FASTA.", multi = F)
saida <- winDialogString(message = "Digite o nome para salvar (Não utilize caracteres especiais).", default = "")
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
write.table(results, paste(saida, ".fasta", sep = ""), quote = F, col.names = F, row.names = F)
if(length(nao_encontrados) > 0) {
  write.table(nao_encontrados, paste(saida, "-nao_encontrados.txt", sep = ""), quote = F, col.names = F, row.names = F)
  winDialog("ok", "Foi criado uma lista de IDs não encontrado(s)!")
  print("Foi criado uma lista de IDs não encontrado(s)!")
}
winDialog("ok", "Pronto!!!")
cat(paste("\nPronto!!! \n\n", "Pasta contendo o(s) arquivo(s) criado(s): ", getwd(), sep = "", "\n",
          "Número de sequências da Lista = ", dim(lista_orig)[1], "\n",
          "Seqências encontradas = ", length(results)/2), "\n") 
}
main_function()


