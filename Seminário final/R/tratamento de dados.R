# install.packages('janitor')

library(tidyverse)
library(janitor)

dados <- base[,c(1, 3:6, 8:9, 31:48)]

dados <- dados[,!str_detect(names(dados), pattern = 'ano')]

# save(dados, file = 'dados_demograficos.RData')
load('Dados/dados_demograficos.RData')

hans <- read.csv2(
  'Dados/sinannet_cnv_hanswmt235748179_109_122_84.csv',
  fileEncoding = "Latin1"
)

hans <- hans[-1,]
hans <- hans %>% mutate(
  cod_mun = substr(Município.de.residência, 1, 6),
  nome_mun = substr(Município.de.residência, 8, nchar(Município.de.residência)),
  nome_mun = tolower(stri_trans_general(nome_mun, "Latin-ASCII")), 
  Frequência = case_when(
    Frequência == '-' ~ 0,
    TRUE ~ as.numeric(Frequência)
  )
  
)
hans <- hans[,-1]
hans <- hans %>% clean_names()

dados <- dados %>% mutate(
  nome_municipio = tolower(stri_trans_general(nome_municipio, "Latin-ASCII")),
  cod_ibge7 = substr(cod_ibge7, 1, 6)
)


base_final <- left_join(hans, dados, by = c('cod_mun' = 'cod_ibge7', 'nome_mun' = 'nome_municipio'))
base_final <- base_final %>% filter(nome_mun != 'boa esperanca do norte')

save(base_final, file = 'base_tratada.RData')
