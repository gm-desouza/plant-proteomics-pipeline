##########################################################################
### Script para filtro de zero dentro de grupos de tabelas do Perseus ####
##########################################################################
### Fabricio E. de Moraes ######################## 07/02/2022 ############
##########################################################################


#### COMO USAR:

#### Não altere nada no script
#### Abra o script no RStudio e clique em source
#### Siga os passos informados


perseus_PCA <- function() {
  winDialog(type = "ok", "Selecione o arquivo exportado do PERSEUS (.txt)")
  p_arquivo <- choose.files(caption = "Selecione o arquivo exportado do PERSEUS (.txt)", multi = F, filters = Filters[c("txt"),])
  setwd(dirname(p_arquivo))
  arquivo <- read.delim(p_arquivo, header = T, sep = "\t", check.names = T)
  porcentagem <- as.numeric(winDialogString("Porcentagem para o filtro de zeros dentro dos grupos. (ex: 3; 64; 85.5; 100)", default = "50" ))/100
  print("Processando!!! Aguarde...")

 # arrumando cabeçalho
  arquivo <- arquivo[-1,]
  arquivo[1,1] <- strsplit(arquivo[1,1], split = '^.+}')[[1]][2]
  if(is.na(arquivo[1,1])) {
    stop("Erro na coluna de grupos. Verificar se inicia com #!{Type}")
  }
  
  ### usa a função para a contagem e filtro dos zeros
  final_res <- check_groups(arquivo, porcentagem)
  ### usa a normalização por TIC
  final_res_tic <- norm_tic(final_res)

  ### salvando
  write.table(final_res, file = paste(strsplit(basename(p_arquivo), split = ".txt"), "-",as.numeric(porcentagem)*100, "-filtro_zero.txt", sep = ""), row.names = F, quote = F, col.names = T, sep = "\t") # cria arquivo com filtro de zero
  write.table(final_res_tic, file = paste(strsplit(basename(p_arquivo), split = ".txt"), "-",as.numeric(porcentagem)*100,"-filtro_zero-TIC.txt", sep = ""), row.names = F, quote = F, col.names = T, sep = "\t") # cria arquivo com filtro de zero

  winDialog(type="ok", message = "Pronto!!! Leia os Resultados no Console do R")
  cat(paste("\nPronto!!! Foram criados 2 arquivos: \n",
            "Pasta contendo os arquivos salvos: ", getwd(), "\n \n",
            "[1] ", strsplit(basename(p_arquivo), split = ".txt"), "-filtro_zero.txt \n",            
            "[2] ", strsplit(basename(p_arquivo), split = ".txt"), "-filtro_zero-TIC.txt \n \n",
            "Obs.1: Normalização TIC: (1000000*intensidade)/soma de todas intensidades da amostra. \n",
            "Obs.2: porcentagem mínima de presença dentro do grupo = ", as.numeric(porcentagem)*100, "% \n",
            "Obs.3: Substituição das intensidades por '0' quando ausência > ",100-(as.numeric(porcentagem)*100)," no grupo.", sep = ""))
}



### filtro de "0" dentro dos grupos
check_groups <- function(tab_final, porcentagem) {
  grupos_unicos <- unique(as.character(tab_final[1,])) # selecionando os grupos
  grupos_unicos <- grupos_unicos[-which(grupos_unicos == "")] #excluindo o grupo ""
  for(i in 1:length(grupos_unicos)) { # percorre as amostras unicas
    gru <- which(grupos_unicos[i] == tab_final[1,])
    for(j in 2:dim(tab_final)[1]) { #percorre as linhas da tabela
      div <- ceiling(length(gru) * porcentagem) # porcentagem de presença nas tecnicas 0.5 = 50%
      if(length(which(tab_final[j, gru] > 0)) < div) { # verifica os valores e se a quantidade de valores maiores que "0" < div
        tab_final[j, gru] <- 0 # substitui os valores por "0" caso nao atinja a quantidade de div
      }
    }
  }
  return(tab_final)
}

### normalizacao por TIC
norm_tic <- function(tab_final) {

  for(i in 1:dim(tab_final)[2]){ # contador das colunas com grupos
    if(tab_final[1,i] != "") {
      tic <- sum(as.numeric(tab_final[2:dim(tab_final)[1],i])) # soma a intensidade da coluna
      tab_final[2:dim(tab_final)[1], i] <- 1000000*as.numeric(tab_final[2:dim(tab_final)[1], i])/tic # 1000000*proteína/soma de todas proteínas da amostra
    }
  }
  return(tab_final)
}



perseus_PCA()
