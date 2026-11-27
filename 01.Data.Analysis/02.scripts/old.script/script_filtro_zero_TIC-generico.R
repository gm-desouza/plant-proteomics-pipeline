##########################################################################
## Script para filtrar zero e fazer TIC em uma tabela pronta para o ######
########################### MetaboAnalyst ################################
##########################################################################
### Fabricio E. de Moraes ######################## v. 22/09/2026 #########
##########################################################################


# a tabela deve ser um .txt separado por tabulacao
# a tabela de entrada precisa conter:
# primeira linha as amostras
# segunda linha os grupos
# os metabolitos/proteinas na primeira coluna
# aperte em "Source"

pacotes <- c("tcltk")


if(sum(as.numeric(!pacotes %in% installed.packages())) != 0){
  instalador <- pacotes[!pacotes %in% installed.packages()]
  for(i in 1:length(instalador)) {
    install.packages(instalador, dependencies = T)
    break()}
  sapply(pacotes, require, character = T) 
} else {
  sapply(pacotes, require, character = T) 
}


fun_filter <- function() {
txt_filter <- matrix(c("Text files", ".txt",
                       "All files", "*"), 
                       nrow = 2, ncol = 2, byrow = TRUE)
p_arquivo <- tk_choose.files(caption = "Selecione a tabela (delimitada por tabulação \".txt\")", multi = FALSE, filters = txt_filter)
setwd(dirname(p_arquivo))
arquivo <- read.delim(p_arquivo, header = T, sep = "\t", check.names = F, row.names = 1)
porcentagem <- as.numeric(winDialogString("Porcentagem para o filtro de zeros dentro dos grupos. (ex: 3; 64; 85.5; 100)", default = "50" ))/100
print("Processando!!! Aguarde...")

saida <- strsplit(basename(p_arquivo), split = ".txt")
arquivo[is.na(arquivo) | arquivo == ""] <- 0 # substitui NA ou "" por 0

# faz o filtro de NA
final_res <- check_groups(arquivo, porcentagem)
final_res_sem_sub <- check_groups_sem_sub(arquivo, porcentagem)

# deleta linhas com zero da tabela com substituicoes 0
df <- final_res
df <- df[rowSums(df != "0") > 0, ]

# faz o TIC
df_tic <- norm_tic(df) # faz o tic sem a linha de grupos 
df_tic_sem_sub <- norm_tic(final_res_sem_sub)

# substitui 0 por NA em todas tabelas
df[df == 0] <- NA
df_tic[df_tic == 0] <- NA
df_tic_sem_sub[df_tic_sem_sub == 0] <- NA
final_res_sem_sub[final_res_sem_sub == 0] <- NA

### salvando

#write.table(final_res, file = paste(saida, "-",as.numeric(porcentagem)*100, "-filtro_zero.txt", sep = ""), row.names = T, quote = T, col.names = NA, sep = "\t") # cria arquivo com filtro de zero
write.table(df, file = paste(saida, "-",as.numeric(porcentagem)*100, "-filtro_NA.txt", sep = ""), row.names = T, quote = T, col.names = NA, sep = "\t") # cria arquivo com filtro de zero
write.table(df_tic, file = paste(saida, "-",as.numeric(porcentagem)*100, "-filtro_NA_TIC.txt", sep = ""), row.names = T, quote = T, col.names = NA, sep = "\t") # cria arquivo com filtro de zero
write.table(final_res_sem_sub, file = paste(saida, "-",as.numeric(porcentagem)*100, "-filtro_NA_sem_sub.txt", sep = ""), row.names = T, quote = T, col.names = NA, sep = "\t") # cria arquivo com filtro de zero
write.table(df_tic_sem_sub, file = paste(saida, "-",as.numeric(porcentagem)*100, "-filtro_NA_sem_sub_TIC.txt", sep = ""), row.names = T, quote = T, col.names = NA, sep = "\t") # cria arquivo com filtro de zero

cat(paste("\nPronto!!! Foram criados 2 arquivos: \n",
          "Pasta contendo os arquivos salvos: ", getwd(), "\n \n",
          "[1] ", saida, "-", as.numeric(porcentagem)*100, "-filtro_NA.txt (tabela com filtro de NA). \n",
          "[2] ", saida, "-", as.numeric(porcentagem)*100, "-filtro_NA_TIC.txt (tabela com filtro de NA, normalizada pelo TIC).  \n",
          "[3] ", saida, "-", as.numeric(porcentagem)*100, "-filtro_NA_sem_sub.txt (tabela com filtro de NA sem substituição). \n",
          "[4] ", saida, "-", as.numeric(porcentagem)*100, "-filtro_NA_sem_sub_TIC.txt (tabela com filtro de NA sem substituição, normalizada pelo TIC).  \n",
          
          "Obs.1: Normalização TIC: 1000*metabólito/soma de todos metabólitos da amostra. \n",
          "CRITÉRIOS UTILIZADOS: \n",
          "- Intensidade do metabólito > 0 no mínimo em ", as.numeric(porcentagem)*100, " das repetições técnicas dentro do grupo", sep = "")) 
}



########################## FUNCOES #############################################

### filtro de "0" dentro dos grupos, COM substituicao por 0
check_groups <- function(tab_final, porcentagem) {
  grupos_unicos <- unique(as.character(tab_final[1,])) # selecionando os grupos
  print(grupos_unicos)
  #grupos_unicos <- grupos_unicos[-which(grupos_unicos == "")] #excluindo o grupo ""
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

### filtro de "0" dentro dos grupos, SEM substituicao por 0
check_groups_sem_sub <- function(tab_final, porcentagem) {
  grupos_unicos <- unique(as.character(tab_final[1,])) # selecionando os grupos
  manter_var <- 1 # mantem a linha de grupos
  for(i in 1:length(grupos_unicos)) { # percorre as amostras unicas
    gru <- which(grupos_unicos[i] == tab_final[1,])
    for(j in 2:dim(tab_final)[1]) { #percorre as linhas da tabela
      div <- ceiling(length(gru) * porcentagem) # porcentagem de presença nas tecnicas 0.5 = 50%
      if(length(which(tab_final[j, gru] > 0)) > div) { # verifica os valores e se a quantidade de valores maiores que "0" < div
        manter_var <- c(manter_var, j) # marca a linha para ser mantida
      }
    }
  }
  manter_var <- unique(sort(manter_var)) #apaga as repeticoes e ordena os index
  tab_final <- tab_final[manter_var,]
  return(tab_final)
}


### normalizacao por TIC
norm_tic <- function(tab_final) {
  for(i in 1:dim(tab_final)[2]){ # contador das colunas
    tic <- sum(as.numeric(tab_final[2:dim(tab_final)[1],i])) # soma a intensidade da coluna
    tab_final[2:dim(tab_final)[1], i] <- 1000*as.numeric(tab_final[2:dim(tab_final)[1], i])/tic # 1000*proteína/soma de todas proteínas da amostra
  }
  return(tab_final)
}

fun_filter()

