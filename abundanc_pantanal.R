#Abundância relativa ao longo dos anos - Fire Pantanal

#Abundância relativa bruta das espécies (todas individualmente) entre os anos 2019, 2020, 2021 e 2022 - marcando uma linha no ponto que separa pré e pós megafire de 2020 - registros/100 CTNs - ver tendência

setwd("C:/Users/Home/OneDrive/Desktop/Arquivos Ciar/abundancia_relativa_bruta")

# Carregar pacotes
library(dplyr)
library(tidyr)
library(readr)

# Etapa 1: Carregar e preparar os dados
# Carregar registros de observação
records <- read.csv('./amolar_final_data_analysis2.csv') %>%
  mutate(Date = as.Date(Date, format = "%Y-%m-%d"))

# Carregar dados de esforço de amostragem
y1 <- read.csv("Sampling_y1_ok.csv", sep = ";")
y2 <- read.csv("Sampling_y2_ok.csv", sep = ";")
y3 <- read.csv("Sampling_y3_ok.csv", sep = ";")

# Verificar e corrigir os formatos de datas em cada dataframe
y1 <- y1 %>%
  mutate(
    Start = as.Date(Start, tryFormats = c("%Y-%m-%d", "%d/%m/%Y")),
    Finish = as.Date(Finish, tryFormats = c("%Y-%m-%d", "%d/%m/%Y"))
  )

y2 <- y2 %>%
  mutate(
    Start = as.Date(Start, tryFormats = c("%Y-%m-%d", "%d/%m/%Y")),
    Finish = as.Date(Finish, tryFormats = c("%Y-%m-%d", "%d/%m/%Y"))
  )

y3 <- y3 %>%
  mutate(
    Start = as.Date(Start, tryFormats = c("%Y-%m-%d", "%d/%m/%Y")),
    Finish = as.Date(Finish, tryFormats = c("%Y-%m-%d", "%d/%m/%Y"))
  )

# Combinar os dados de esforço
effort_data <- bind_rows(y1, y2, y3)

# Confirmar que as datas foram carregadas corretamente
str(effort_data)

# Etapa 2: Preparar os dados de registros
# Filtrar registros inválidos (remover "control")
records <- records %>%
  filter(Binomial != "control")  # Remover registros de controle

# Adicionar a coluna 'sampling_period' com base nas datas mínimas e máximas
records <- records %>%
  mutate(
    sampling_period = case_when(
      Date >= as.Date("2019-12-07") & Date <= as.Date("2020-02-22") ~ "y1",
      Date >= as.Date("2020-12-10") & Date <= as.Date("2021-03-30") ~ "y2",
      Date >= as.Date("2022-02-03") & Date <= as.Date("2022-04-08") ~ "y3",
      TRUE ~ NA_character_  # Para datas que não pertencem a nenhum período
    )
  )

# Verificar se a coluna 'sampling_period' foi adicionada corretamente
View(records)

# Adicionar a coluna 'Trap_Nights' de 'effort_data' a 'records'
records <- records %>%
  left_join(effort_data %>%
              select(Station, Trap.nights), by = "Station")

# Verificar se 'Trap_Nights' foi corretamente adicionado
View(records)

# Calcular abundância por estação considerando o 'sampling_period'
# abundance_by_station <- records %>%
#   # Agrupar por espécie, estação e período de amostragem
#   group_by(Binomial, Station, sampling_period) %>%
#   summarise(
#     Total_Records = n(),  # Contar o número de registros (observações) por estação e período
#     Total_Trap_Nights = sum(Trap.nights, na.rm = TRUE),  # Somar os trap nights por estação e período
#     .groups = "drop"
#   )
# 
# # Verificar os dados de abundância por estação
# View(abundance_by_station)

abundance_by_station <- records %>%
  # Remover duplicatas de registros para cada combinação de espécie, estação, data e hora
  distinct(Binomial, Station, Date, First_Record_Time, .keep_all = TRUE) %>%
  # Agrupar por espécie, estação e período de amostragem
  group_by(Binomial, Station, sampling_period) %>%
  summarise(
    Total_Records = n(),  # Contar o número de registros (observações) por estação e período
    Total_Trap_Nights = sum(Trap.nights, na.rm = TRUE),  # Somar os trap nights por estação e período
    .groups = "drop"
  )

# Calcular a abundância relativa por período de amostragem
abundance_relative <- abundance_by_station %>%
  group_by(Binomial, sampling_period) %>%  # Agrupar por espécie e período de amostragem
  summarise(
    Total_Records = sum(Total_Records, na.rm = TRUE),  # Somar os registros para cada período
    Total_Trap_Nights = sum(Total_Trap_Nights, na.rm = TRUE),  # Somar os trap nights para cada período
    .groups = "drop"
  ) %>%
  mutate(
    Abundance_Relative = (Total_Records / Total_Trap_Nights) * 100  # Calcular a abundância relativa
  )

# Excluir espécies não nativas
abundance_relative <- abundance_relative %>%
  filter(!Binomial %in% c('Homo sapiens sapiens', 'Bos taurus indicus', 'Canis lupus familiaris', 'Equus caballus', 'Sus scrofa domesticus'))


# Verificar o resultado final
View(abundance_relative)

# Salvar a tabela final como CSV
write.csv(abundance_relative, "abundance_relative_results.csv", row.names = FALSE)

# Identificar espécies presentes em todos os períodos de amostragem
species_in_all_periods <- abundance_relative %>%
  group_by(Binomial) %>%  # Agrupa por espécie
  summarize(periods_detected = n_distinct(sampling_period)) %>%  # Conta os períodos distintos para cada espécie
  filter(periods_detected == 3)  # Filtra as espécies detectadas nos 3 períodos

# Mostrar as espécies que atendem ao critério
species_in_all_periods$Binomial

###############################################

#GRAFICOS E ESTATISTICA

#########################################

#TESTE ESTATISTICO - não tem diferença estatística

# # Teste de Kruskal-Wallis
# kruskal_test <- kruskal.test(Abundance_Relative ~ sampling_period, data = data1)
# 
# # Exibir o resultado
# kruskal_test
# 
# kruskal_results <- abundance_relative %>%
#   group_by(Binomial) %>%
#   summarize(
#     p_value = tryCatch({
#       kruskal.test(Abundance_Relative ~ sampling_period, data = .)$p.value
#     }, error = function(e) NA) # Caso ocorra erro (ex: poucos grupos)
#   )
# 
# # Ver resultados
# kruskal_results

#######################################

library(ggplot2)

# Filtrar os dados para uma espécie específica

data1 <- abundance_relative %>%
  filter(Binomial == "Ameiva ameiva")

# Criar gráfico de tendência temporal

# Garantir que 'sampling_period' seja um fator ordenado
data1$sampling_period <- factor(data1$sampling_period, levels = c("y1", "y2", "y3"))

# Gráfico ajustado

s1 = ggplot(data1, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data2 <- abundance_relative %>%
  filter(Binomial == "Iguana iguana")

data2$sampling_period <- factor(data2$sampling_period, levels = c("y1", "y2", "y3"))

s2 = ggplot(data2, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data3 <- abundance_relative %>%
  filter(Binomial == "Ardea cocoi")

data3$sampling_period <- factor(data3$sampling_period, levels = c("y1", "y2", "y3"))

s3 = ggplot(data3, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data4 <- abundance_relative %>%
  filter(Binomial == "Cariama cristata")

data4$sampling_period <- factor(data4$sampling_period, levels = c("y1", "y2", "y3"))

s4 = ggplot(data4, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )


###############

data5 <- abundance_relative %>%
  filter(Binomial == "Crax fasciolata")

data5$sampling_period <- factor(data5$sampling_period, levels = c("y1", "y2", "y3"))

s5 = ggplot(data5, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data6 <- abundance_relative %>%
  filter(Binomial == "Leptotila verreauxi")

data6$sampling_period <- factor(data6$sampling_period, levels = c("y1", "y2", "y3"))

s6 = ggplot(data6, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data7 <- abundance_relative %>%
  filter(Binomial == "Ortalis canicollis")

data7$sampling_period <- factor(data7$sampling_period, levels = c("y1", "y2", "y3"))

s7 = ggplot(data7, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data8 <- abundance_relative %>%
  filter(Binomial == "Tigrisoma lineatum")

data8$sampling_period <- factor(data8$sampling_period, levels = c("y1", "y2", "y3"))

s8 = ggplot(data8, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data9 <- abundance_relative %>%
  filter(Binomial == "Cerdocyon thous")

data9$sampling_period <- factor(data9$sampling_period, levels = c("y1", "y2", "y3"))

s9 = ggplot(data9, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data10 <- abundance_relative %>%
  filter(Binomial == "Dasyprocta azarae")

data10$sampling_period <- factor(data10$sampling_period, levels = c("y1", "y2", "y3"))

s10 = ggplot(data10, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data11 <- abundance_relative %>%
  filter(Binomial == "Dasypus novemcinctus")

data11$sampling_period <- factor(data11$sampling_period, levels = c("y1", "y2", "y3"))

s11 = ggplot(data11, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data12 <- abundance_relative %>%
  filter(Binomial == "Eira barbara")

data12$sampling_period <- factor(data12$sampling_period, levels = c("y1", "y2", "y3"))

s12 = ggplot(data12, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data13 <- abundance_relative %>%
  filter(Binomial == "Hydrochoerus hydrochaeris")

data13$sampling_period <- factor(data13$sampling_period, levels = c("y1", "y2", "y3"))

s13 = ggplot(data13, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data14 <- abundance_relative %>%
  filter(Binomial == "Leopardus pardalis")

data14$sampling_period <- factor(data14$sampling_period, levels = c("y1", "y2", "y3"))

s14 = ggplot(data14, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data15 <- abundance_relative %>%
  filter(Binomial == "Mazama americana")

data15$sampling_period <- factor(data15$sampling_period, levels = c("y1", "y2", "y3"))

s15 = ggplot(data15, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data16 <- abundance_relative %>%
  filter(Binomial == "Mazama gouazoubira")

data16$sampling_period <- factor(data16$sampling_period, levels = c("y1", "y2", "y3"))

s16 = ggplot(data16, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data17 <- abundance_relative %>%
  filter(Binomial == "Myrmecophaga tridactyla")

data17$sampling_period <- factor(data17$sampling_period, levels = c("y1", "y2", "y3"))

s17 = ggplot(data17, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data18 <- abundance_relative %>%
  filter(Binomial == "Nasua nasua")

data18$sampling_period <- factor(data18$sampling_period, levels = c("y1", "y2", "y3"))

s18 = ggplot(data18, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data19 <- abundance_relative %>%
  filter(Binomial == "Panthera onca")

data19$sampling_period <- factor(data19$sampling_period, levels = c("y1", "y2", "y3"))

s19 = ggplot(data19, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data20 <- abundance_relative %>%
  filter(Binomial == "Pecari tajacu")

data20$sampling_period <- factor(data20$sampling_period, levels = c("y1", "y2", "y3"))

s20 = ggplot(data20, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data21 <- abundance_relative %>%
  filter(Binomial == "Priodontes maximus")

data21$sampling_period <- factor(data21$sampling_period, levels = c("y1", "y2", "y3"))

s21 = ggplot(data21, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data22 <- abundance_relative %>%
  filter(Binomial == "Pteronura brasiliensis")

data22$sampling_period <- factor(data22$sampling_period, levels = c("y1", "y2", "y3"))

s22 = ggplot(data22, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data23 <- abundance_relative %>%
  filter(Binomial == "Puma concolor")

data23$sampling_period <- factor(data23$sampling_period, levels = c("y1", "y2", "y3"))

s23 = ggplot(data23, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data24 <- abundance_relative %>%
  filter(Binomial == "Tapirus terrestris")

data24$sampling_period <- factor(data24$sampling_period, levels = c("y1", "y2", "y3"))

s24 = ggplot(data24, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

###############

data25 <- abundance_relative %>%
  filter(Binomial == "Tayassu pecari")

data25$sampling_period <- factor(data25$sampling_period, levels = c("y1", "y2", "y3"))

s25 = ggplot(data25, aes(x = sampling_period, y = Abundance_Relative, group = Binomial)) +
  geom_line(color = "black", size = 1) +  # Linha para a tendência temporal
  geom_point(size = 3) +  # Pontos para cada valor
  geom_vline(xintercept = 1.5, linetype = "dashed", color = "red", size = 1) +  # Linha para marcar o incêndio entre y1 e y2
  labs(x = "Sampling Period", y = "Relative abundance (per 100 Trap Nights)", 
       title = NULL) + 
  scale_x_discrete(labels = c("y1" = "2019-2020", "y2" = "2020-2021", "y3" = "2021-2022")) +  # Altera os rótulos do eixo x
  theme_minimal() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),  # Remove as grades
    axis.line.x = element_line(color = "black", size = 0.8),  # Linha do eixo X embaixo
    axis.line.y = element_line(color = "black", size = 0.8),  # Linha do eixo Y à esquerda
    axis.ticks = element_line(color = "black", size = 0.8),  # Ticks dos eixos
    axis.text = element_text(size = 14, color = "black"),  # Cor e tamanho do texto dos eixos
    axis.title.x = element_text(color = "black"),  # Cor do título do eixo X
    axis.title.y = element_text(size = 14, margin = margin(r = 10), color = "black")  # Cor e espaço do título do eixo Y
  )

#PAINEIS

library(patchwork)

# Criando o painel 1
painel_graficos1 <- (s1 + s2 + s3) / (s4 + s5 + s6) / (s7 + s8 + s9) / (s10 + s11 + s12) / (s13 + s14) 

# # Adicionar um título geral (opcional)
painel_graficos1 + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_abundance11.tiff", plot = painel_graficos1, width = 20, height = 20, device = "tiff")

ggsave("painel_abundance11.svg", plot = painel_graficos1, width = 10, height = 20, device = "svg")

############

grafico_vazio <- ggplot() + 
  theme_void() + 
  theme(plot.background = element_rect(fill = "transparent", color = NA))

# Criando o painel 2
painel_graficos2 <- (s15 + s16 + s17) / (s18 + s19 + s20) / (s21 + s22 + s23) / (s24 + s25) 

# / (plot_spacer() + s25 + plot_spacer()) + 
  plot_layout(heights = c(1, 1, 1, 1, 1),  # Mantendo as alturas uniformes
              widths = c(0.5, 0.3, 0.2))      # Movendo o gráfico mais à esquerda

# # Adicionar um título geral (opcional)
painel_graficos2 + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_abundance2.tiff", plot = painel_graficos2, width = 20, height = 16, device = "tiff")

ggsave("painel_abundance2.svg", plot = painel_graficos2, width = 10, height = 16, device = "svg")


###############################
#O quanto cada espécie aumentou ou diminuiu

# Carregar o pacote necessário
library(dplyr)

# Carregar a planilha CSV
abundance_diff <- read.csv("./y1_y3.csv", sep = ";")

# Garantir que as colunas y1 e y3 sejam numéricas
abundance_diff$y1 <- as.numeric(abundance_diff$y1)
abundance_diff$y3 <- as.numeric(abundance_diff$y3)

# Calcular a diferença percentual
abundance_diff <- abundance_diff %>%
  mutate(Difference_Percentage = ((y3 - y1) / y1) * 100)

# Ver os resultados
print(abundance_diff)

# Salvar a tabela final como CSV
write.csv(abundance_diff, "abundance_diff.csv", row.names = FALSE)







