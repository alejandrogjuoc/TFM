# Instalar y cargar paquetes (si no lo has hecho)
# install.packages(c("tidyverse", "corrplot"))
library(tidyverse)
library(corrplot)

# Leer el archivo (asegúrate de que el archivo esté en tu directorio de trabajo)
df <- read.csv("df_analisis_final_inmunidad.csv")

# 1. Correlación entre Carga Mutacional Total y Score Inmune general
cor_test_tmb_immune <- cor.test(df$Num_Mutaciones, df$ImmuneScore, method = "spearman")
print(cor_test_tmb_immune)

# 2. Correlación entre N_SB y Células T CD8 (la población clave)
cor_test_nsb_cd8 <- cor.test(df$N_SB, df$MCP_CD8_T_cells, method = "spearman")
print(cor_test_nsb_cd8)

# 3. Matriz de correlación para todas las métricas
mutation_cols <- c("Num_Mutaciones", "N_SB", "N_WB")
immune_cols <- c("ImmuneScore", "MCP_T_cells", "MCP_CD8_T_cells", "MCP_Cytotoxic_lymphocytes", "MCP_NK_cells")

# Seleccionar solo las columnas de interés
data_cor <- df %>% select(all_of(mutation_cols), all_of(immune_cols))
cor_matrix <- cor(data_cor, method = "spearman")

# Visualizar la matriz de correlación (ver Sección 2.B)
corrplot(cor_matrix, method = "circle", type = "upper", tl.col = "black", tl.srt = 45)

# Diagrama de Dispersión: Num_Mutaciones vs ImmuneScore
ggplot(df, aes(x = Num_Mutaciones, y = ImmuneScore)) +
  geom_point(alpha = 0.7) + # Puntos de las muestras
  geom_smooth(method = "lm", color = "red", se = TRUE) + # Línea de Regresión Lineal con intervalo de confianza
  labs(title = "Relación entre Carga Mutacional y Score Inmune (ESTIMATE)",
       x = "Número de Mutaciones (Num_Mutaciones)",
       y = "Score Inmune (ImmuneScore)") +
  theme_minimal()


# Modelo: ImmuneScore ~ Num_Mutaciones
lm_model <- lm(ImmuneScore ~ Num_Mutaciones, data = df)
summary(lm_model)

# ==============================================================================
# 1. PREPARACIÓN E INSTALACIÓN DE PAQUETES
# ==============================================================================
# Si no los tienes instalados, quita el comentario de la línea de abajo:
# install.packages(c("tidyverse", "ggpubr"))

library(tidyverse)
library(ggpubr)

# Cargar el dataframe
# Asegúrate de que el archivo 'df_analisis_final_inmunidad.csv' esté en tu directorio de trabajo.
df <- read.csv("df_analisis_final_inmunidad.csv")

# Convertir la columna de agrupación a factor, asegurando el orden (Bajo primero)
df$SB_Group <- factor(df$SB_Group, levels = c("Bajo SB (< 5.5)", "Alto SB (>= 5.5)"))


# ==============================================================================
# 2. TEST ESTADÍSTICO: TEST DE WILCOXON-MANN-WHITNEY
# ==============================================================================

# Se utiliza el test de Wilcoxon para comparar las distribuciones de los scores
# entre el grupo de Baja Carga de SB y el grupo de Alta Carga de SB.
# La Hipótesis Nula (H0) es que la mediana del score es la misma en ambos grupos.

cat("\n--- Test de Wilcoxon: ImmuneScore vs SB_Group ---\n")
wilcox_immune <- wilcox.test(ImmuneScore ~ SB_Group, data = df)
print(wilcox_immune)

cat("\n--- Test de Wilcoxon: MCP_CD8_T_cells vs SB_Group ---\n")
wilcox_cd8 <- wilcox.test(MCP_CD8_T_cells ~ SB_Group, data = df)
print(wilcox_cd8)

# Opcional: Analizar la diferencia por Tipo_Cancer
# wilcox_cancer <- wilcox.test(ImmuneScore ~ Tipo_Cancer, data = df)
# Nota: La columna Tipo_Cancer tiene múltiples categorías y requeriría una ANOVA no paramétrica (Kruskal-Wallis)
# o la selección de solo dos subtipos para Wilcoxon.


# ==============================================================================
# 3. VISUALIZACIÓN: BOXPLOTS CON P-VALORES
# ==============================================================================

# Definir la comparación para ggpubr
comparisons <- list(c("Bajo SB (< 5.5)", "Alto SB (>= 5.5)"))
p_value_immune <- format.pval(wilcox_immune$p.value, digits = 3)
p_value_cd8 <- format.pval(wilcox_cd8$p.value, digits = 3)

# 3.1. Boxplot: ImmuneScore vs. SB_Group
plot_immune <- ggplot(df, aes(x = SB_Group, y = ImmuneScore, fill = SB_Group)) +
  geom_boxplot(outlier.shape = NA) + # Oculta outliers para añadirlos como puntos
  geom_jitter(width = 0.2, alpha = 0.6) + # Añade puntos de datos
  labs(title = "Score Inmune por Grupo de Neoantígenos SB",
       x = "Grupo de Carga de Neoantígenos SB",
       y = "Score Inmune (ESTIMATE)") +
  theme_minimal() +
  scale_fill_manual(values = c("Bajo SB (< 5.5)" = "lightblue", "Alto SB (>= 5.5)" = "salmon")) +
  theme(legend.position = "none") +
  # Añadir el resultado del test de Wilcoxon directamente
  stat_compare_means(comparisons = comparisons, method = "wilcox.test", label = "p.format", label.y = max(df$ImmuneScore) * 1.05)

# Guardar el gráfico
ggsave("boxplot_immune_sb.png", plot_immune, width = 6, height = 5)


# 3.2. Boxplot: MCP_CD8_T_cells vs. SB_Group
plot_cd8 <- ggplot(df, aes(x = SB_Group, y = MCP_CD8_T_cells, fill = SB_Group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(title = "Células T CD8 por Grupo de Neoantígenos SB",
       x = "Grupo de Carga de Neoantígenos SB",
       y = "Score de Células T CD8 (MCP-counter)") +
  theme_minimal() +
  scale_fill_manual(values = c("Bajo SB (< 5.5)" = "lightblue", "Alto SB (>= 5.5)" = "salmon")) +
  theme(legend.position = "none") +
  # Añadir el resultado del test de Wilcoxon
  stat_compare_means(comparisons = comparisons, method = "wilcox.test", label = "p.format", label.y = max(df$MCP_CD8_T_cells) * 1.05)

# Guardar el gráfico
ggsave("boxplot_cd8_sb.png", plot_cd8, width = 6, height = 5)

# Imprimir un mensaje de finalización
cat("\nAnálisis comparativo de Wilcoxon y boxplots generados y guardados.\n")
# ==============================================================================


# ==============================================================================
# 1. PREPARACIÓN E INSTALACIÓN DE PAQUETES
# ==============================================================================
# Si no los tienes instalados, quita el comentario de la línea de abajo:
# install.packages(c("tidyverse", "ggpubr", "rstatix"))

library(tidyverse)
library(ggpubr)
library(rstatix) # Para el test de Dunn

# Cargar el dataframe
df <- read.csv("df_analisis_final_inmunidad.csv")

# 1.1. Simplificación de nombres para la visualización (opcional pero recomendado)
#df <- df %>%
  #mutate(
    #Tipo_Cancer_Simplificado = case_when(
      #str_detect(Tipo_Cancer, "Low-grade glioma") ~ "Glioma Bajo Grado",
      #str_detect(Tipo_Cancer, "High-grade glioma") ~ "Glioma Alto Grado",
      #str_detect(Tipo_Cancer, "Ependymoma") ~ "Ependimoma",
      #str_detect(Tipo_Cancer, "Medulloblastoma") ~ "Meduloblastoma",
      #str_detect(Tipo_Cancer, "Ganglioglioma") ~ "Ganglioglioma",
      #TRUE ~ Tipo_Cancer # Deja el resto como está
    #)
  #)

# Filtramos solo los grupos con N >= 5 para que el test sea más robusto
df_filtrado <- df %>%
  group_by(Tipo_Cancer) %>%
  filter(n() >= 5) %>%
  ungroup() %>%
  droplevels() # Eliminamos niveles de factor no usados

cat("Tipos de Cáncer incluidos en el análisis de Kruskal-Wallis:\n")
print(table(df_filtrado$Tipo_Cancer))


# ==============================================================================
# 2. TEST POST-HOC DE DUNN
# ==============================================================================

kruskal_test <- kruskal.test(ImmuneScore ~ Tipo_Cancer, data = df_filtrado)
print(kruskal_test)

if (kruskal_test$p.value < 0.05) {
  
  # 1. Ejecutamos el test de Dunn para obtener los resultados base (incluyendo el p.adj).
  dunn_test_raw <- df_filtrado %>%
    dunn_test(ImmuneScore ~ Tipo_Cancer, p.adjust.method = "bonferroni")
  
  # 2. Calculamos la mediana de ImmuneScore por grupo para determinar la dirección correcta.
  median_order <- df_filtrado %>%
    group_by(Tipo_Cancer) %>%
    summarise(Median_Score = median(ImmuneScore)) %>%
    ungroup()
  
  # 3. Corregimos el signo del estadístico Z basándose en la mediana.
  dunn_test_corrected <- dunn_test_raw %>%
    # Unir la mediana de group1 y group2
    left_join(median_order, by = c("group1" = "Tipo_Cancer")) %>%
    rename(Median_group1 = Median_Score) %>%
    left_join(median_order, by = c("group2" = "Tipo_Cancer")) %>%
    rename(Median_group2 = Median_Score) %>%
    
    # Aplicar la corrección: El signo de Z debe coincidir con el signo de (Median_group1 - Median_group2)
    mutate(
      statistic = abs(statistic) * sign(Median_group1 - Median_group2)
    ) %>%
    
    # Seleccionar las columnas finales (excluyendo las medianas auxiliares)
    select(
      .y., group1, group2, n1, n2,
      statistic, p, p.adj, p.adj.signif
    ) %>%
    
    # Filtrar solo las comparaciones significativas (P.adj < 0.05)
    filter(p.adj < 0.05)
  
  # 4. Imprimir la tabla corregida
  cat("\n--- Test Post-Hoc de Dunn: Comparaciones de Pares (SIGNO CORREGIDO) ---\n")
  if (nrow(dunn_test_corrected) > 0) {
    print(dunn_test_corrected)
  } else {
    cat("No se encontraron diferencias significativas entre pares (ajuste de Bonferroni).\n")
  }
  
} else {
  cat("\nKruskal-Wallis no es significativo. No es necesario realizar pruebas post-hoc.\n")
}
# ==============================================================================

# ==============================================================================
# 3. VISUALIZACIÓN: VIOLIN PLOT Estandarizado
# ==============================================================================

# 1. Crear el dataframe auxiliar para el P-valor global
p_val_global_df <- data.frame(
  # Columnas requeridas por ggpubr para la compatibilidad con stat_pvalue_manual
  group1 = NA,
  group2 = NA,
  # Contenido:
  label = paste0("Kruskal-Wallis P = ", format.pval(kruskal_test$p.value, digits = 3)), 
  y.position = max(df_filtrado$ImmuneScore) * 1.15,
  xmin = 1,
  xmax = length(unique(df_filtrado$Tipo_Cancer)) 
)

# 2. Generación del gráfico
plot_cancer <- ggplot(df_filtrado, aes(x = Tipo_Cancer, y = ImmuneScore, fill = Tipo_Cancer)) +
  geom_violin(trim = FALSE) +
  geom_boxplot(width = 0.2, fill = "white", alpha = 0.7) + 
  geom_point(position = position_jitter(width = 0.1), alpha = 0.5) + 
  labs(title = "Distribución del Score Inmune por Tipo de Cáncer",
       x = "Tipo de Cáncer",
       y = "Score Inmune (ESTIMATE)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  
  # Añadir el P-valor global de Kruskal-Wallis (¡La Corrección!)
  stat_pvalue_manual(
    data = p_val_global_df,
    label = "label", 
    y.position = "y.position", # Referenciar el nombre de la columna
    xmin = "xmin",            # Referenciar el nombre de la columna
    xmax = "xmax"             # Referenciar el nombre de la columna
  )

# Guardar el gráfico
ggsave("violinplot_immune_cancer.png", plot_cancer, width = 10, height = 6)

cat("\nAnálisis de Kruskal-Wallis y Violin Plot generados y guardados.\n")
# ==============================================================================




# ==============================================================================
# 4. REPETIMOS PARA EL RESTO DE CÉLULAS
# ==============================================================================

scores_to_analyze <- c(
  "MCP_T_cells", "MCP_CD8_T_cells", "MCP_Cytotoxic_lymphocytes",
  "MCP_B_lineage", "MCP_NK_cells", "MCP_Monocytic_lineage",
  "MCP_Myeloid_dendritic_cells", "MCP_Neutrophils",
  "MCP_Endothelial_cells", "MCP_Fibroblasts"
)

# ==============================================================================
# 5. FUNCIÓN DE ANÁLISIS COMPLETO (Kruskal + Dunn + Gráfico)
# ==============================================================================

perform_analysis <- function(score_col, df_data) {
  
  # Convertir el nombre de la columna a un símbolo para usarlo en las fórmulas
  score_sym <- sym(score_col)
  
  cat(paste0("\n--- INICIANDO ANÁLISIS PARA: ", score_col, " ---\n"))
  
  # --- a. Kruskal-Wallis Test ---
  # Se usa la sintaxis de 'formula' con '!!score_sym' para evaluar la columna
  kruskal_result <- kruskal.test(formula(paste(score_col, "~ Tipo_Cancer")), data = df_data)
  
  cat("\nTest de Kruskal-Wallis:\n")
  print(kruskal_result)
  
  # --- b. Test Post-Hoc de Dunn (con corrección de signo) ---
  if (kruskal_result$p.value < 0.05) {
    
    # 1. Ejecutamos el test de Dunn para obtener los resultados base (incluyendo el p.adj).
    dunn_test_raw <- df_data %>%
      dunn_test(formula(paste(score_col, "~ Tipo_Cancer")), p.adjust.method = "bonferroni")
    
    # 2. Calculamos la mediana del Score por grupo para determinar la dirección correcta.
    median_order <- df_data %>%
      group_by(Tipo_Cancer) %>%
      summarise(Median_Score = median(!!score_sym, na.rm = TRUE)) %>%
      ungroup()
    
    # 3. Corregimos el signo del estadístico Z basándose en la mediana.
    dunn_test_corrected <- dunn_test_raw %>%
      # Unir la mediana de group1 y group2
      left_join(median_order, by = c("group1" = "Tipo_Cancer")) %>%
      rename(Median_group1 = Median_Score) %>%
      left_join(median_order, by = c("group2" = "Tipo_Cancer")) %>%
      rename(Median_group2 = Median_Score) %>%
      
      # Aplicar la corrección: El signo de Z debe coincidir con el signo de (Median_group1 - Median_group2)
      mutate(
        statistic = abs(statistic) * sign(Median_group1 - Median_group2)
      ) %>%
      
      # Seleccionar las columnas finales
      select(
        .y., group1, group2, n1, n2,
        statistic, p, p.adj, p.adj.signif
      ) %>%
      
      # Filtrar solo las comparaciones significativas (P.adj < 0.05)
      filter(p.adj < 0.05)
    
    # 4. Imprimir y guardar la tabla corregida
    cat(paste0("\n--- Test Post-Hoc de Dunn: Comparaciones de Pares (SIGNO CORREGIDO, ", score_col, ") ---\n"))
    
    if (nrow(dunn_test_corrected) > 0) {
      print(dunn_test_corrected)
      # Guardar el resultado corregido en un CSV
      csv_filename <- paste0("dunn_test_corrected_", score_col, ".csv")
      write.csv(dunn_test_corrected, csv_filename, row.names = FALSE)
      cat(paste0("\nResultados guardados en: ", csv_filename, "\n"))
    } else {
      cat("No se encontraron diferencias significativas entre pares (ajuste de Bonferroni).\n")
    }
    
  } else {
    cat("\nKruskal-Wallis no es significativo. No es necesario realizar pruebas post-hoc.\n")
  }
  
  
  # --- c. VISUALIZACIÓN: VIOLIN PLOT Estandarizado ---
  
  # 1. Crear el dataframe auxiliar para el P-valor global
  # Se usa max(df_data[[score_col]], na.rm = TRUE) para manejar la columna dinámica
  max_score <- max(df_data[[score_col]], na.rm = TRUE)
  
  p_val_global_df <- data.frame(
    group1 = NA,
    group2 = NA,
    label = paste0("Kruskal-Wallis P = ", format.pval(kruskal_result$p.value, digits = 3)),
    y.position = max_score * 1.15,
    xmin = 1,
    xmax = length(unique(df_data$Tipo_Cancer))
  )
  
  # 2. Generación del gráfico
  plot_cancer <- ggplot(df_data, aes(x = Tipo_Cancer, y = !!score_sym, fill = Tipo_Cancer)) +
    geom_violin(trim = FALSE) +
    geom_boxplot(width = 0.2, fill = "white", alpha = 0.7) +
    geom_point(position = position_jitter(width = 0.1), alpha = 0.5) +
    labs(title = paste("Distribución del Score de Células (", score_col, ") por Tipo de Cáncer"),
         x = "Tipo de Cáncer",
         y = paste("Score de Células:", score_col)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none") +
    
    # Añadir el P-valor global de Kruskal-Wallis
    stat_pvalue_manual(
      data = p_val_global_df,
      label = "label",
      y.position = "y.position",
      xmin = "xmin",
      xmax = "xmax"
    )
  
  # Guardar el gráfico
  ggsave(paste0("violinplot_", score_col, "_cancer.png"), plot_cancer, width = 10, height = 6)
  
  cat(paste0("\nViolin Plot para ", score_col, " generado y guardado.\n"))
  
  return(NULL) # La función se centra en efectos secundarios (impresión/guardado de archivos)
}

# ==============================================================================
# 6. EJECUCIÓN DEL ANÁLISIS PARA TODAS LAS COLUMNAS DE CÉLULAS INMUNES
# ==============================================================================

# Usamos 'map' de purrr para aplicar la función a cada columna de la lista
map(scores_to_analyze, perform_analysis, df_data = df_filtrado)

cat("\nAnálisis completo (Kruskal-Wallis, Dunn y Violin Plots) generado para todas las células inmunes.\n")




# ==============================================================================
# 1. PREPARACIÓN Y CÁLCULO DE CORRELACIONES POR GRUPO
# ==============================================================================

# Se asume que los paquetes (tidyverse, rstatix) están cargados y 'df_filtrado' existe.

# 1.1. Calcular la correlación (R y P-valor) para cada Tipo_Cancer_Simplificado
correlation_summary <- df_filtrado %>%
  # Agrupar por el tipo de cáncer
  group_by(Tipo_Cancer) %>%
  # Asegurarse de tener suficientes puntos para una correlación robusta
  filter(n() >= 8) %>% 
  
  # Calcular la prueba de correlación de Spearman
  # La función cor_test de rstatix es ideal para esto
  cor_test(Num_Mutaciones, ImmuneScore, method = "spearman") %>%
  
  # Seleccionar y formatear los resultados para la anotación del gráfico
  mutate(
    label = paste0("R = ", format(cor, digits = 2), 
                   "\nP = ", format.pval(p, digits = 2, scientific = TRUE))
  ) %>%
  ungroup()

cat("\n--- Correlaciones Estratificadas (Num_Mutaciones vs ImmuneScore) ---\n")
print(correlation_summary)


# ==============================================================================
# 2. VISUALIZACIÓN: SCATTER PLOT FACETADO
# ==============================================================================

plot_stratified_cor <- ggplot(df_filtrado, aes(x = Num_Mutaciones, y = ImmuneScore)) +
  
  # 2.1. Puntos de datos y líneas de tendencia
  geom_point(aes(color = Tipo_Cancer), alpha = 0.7) +
  geom_smooth(method = "lm", color = "gray30", se = FALSE, linetype = "dashed") +
  
  # 2.2. Crear las facetas (un gráfico por tipo de cáncer)
  facet_wrap(~ Tipo_Cancer, scales = "free") +
  
  # 2.3. Añadir las anotaciones de R y P-valor a cada faceta
  geom_text(data = correlation_summary, 
            aes(x = Inf, y = Inf, label = label), # Colocar la etiqueta en la esquina superior derecha
            hjust = 1.1, vjust = 1.5, size = 3.5, 
            inherit.aes = FALSE) +
  
  # 2.4. Etiquetas y temas
  labs(title = "Relación entre Carga Mutacional y Score Inmune, Estratificada por Tumor",
       x = "Número de Mutaciones (Num_Mutaciones)",
       y = "Score Inmune (ESTIMATE)") +
  theme_bw() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "lightblue")) # Fondo de las etiquetas de faceta

# Guardar el gráfico
ggsave("faceted_correlation_immune.png", plot_stratified_cor, width = 12, height = 8)

cat("\nScatter Plot Facetado (Num_Mutaciones vs ImmuneScore) generado y guardado.\n")
# ==============================================================================

# ==============================================================================
# 1. CÁLCULO DE CORRELACIONES POR GRUPO: Mutaciones vs. Estroma
# ==============================================================================

# Se asume que los paquetes (tidyverse, rstatix) están cargados y 'df_filtrado' existe.

# 1.1. Calcular la correlación (R y P-valor) para cada Tipo_Cancer_Simplificado
correlation_stromal_summary <- df_filtrado %>%
  # Agrupar por el tipo de cáncer
  group_by(Tipo_Cancer) %>%
  filter(n() >= 8) %>% 
  
  # Calcular la prueba de correlación de Spearman
  cor_test(Num_Mutaciones, StromalScore, method = "spearman") %>%
  
  # Seleccionar y formatear los resultados para la anotación del gráfico
  mutate(
    label = paste0("R = ", format(cor, digits = 2), 
                   "\nP = ", format.pval(p, digits = 2, scientific = TRUE))
  ) %>%
  ungroup()

cat("\n--- Correlaciones Estratificadas (Num_Mutaciones vs StromalScore) ---\n")
print(correlation_stromal_summary)


# ==============================================================================
# 2. VISUALIZACIÓN: SCATTER PLOT FACETADO (Mutaciones vs. Estroma)
# ==============================================================================

plot_stratified_stromal_cor <- ggplot(df_filtrado, aes(x = Num_Mutaciones, y = StromalScore)) +
  
  # 2.1. Puntos de datos y líneas de tendencia
  geom_point(aes(color = Tipo_Cancer), alpha = 0.7) +
  geom_smooth(method = "lm", color = "darkgreen", se = FALSE, linetype = "dashed") +
  
  # 2.2. Crear las facetas (un gráfico por tipo de cáncer)
  facet_wrap(~ Tipo_Cancer, scales = "free") +
  
  # 2.3. Añadir las anotaciones de R y P-valor a cada faceta
  geom_text(data = correlation_stromal_summary, 
            aes(x = Inf, y = Inf, label = label), # Colocar la etiqueta en la esquina superior derecha
            hjust = 1.1, vjust = 1.5, size = 3.5, 
            inherit.aes = FALSE) +
  
  # 2.4. Etiquetas y temas
  labs(title = "Relación entre Carga Mutacional y Score Estromal, Estratificada por Tumor",
       x = "Número de Mutaciones (Num_Mutaciones)",
       y = "Score Estromal (ESTIMATE)") +
  theme_bw() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "lightgreen")) # Fondo de las etiquetas de faceta

# Guardar el gráfico
ggsave("faceted_correlation_stromal.png", plot_stratified_stromal_cor, width = 12, height = 8)

cat("\nScatter Plot Facetado (Num_Mutaciones vs StromalScore) generado y guardado.\n")
# ==============================================================================

# 1. Cargar librerías necesarias
library(ggplot2)
library(ggpubr)
library(readr)

# 2. Cargar los datos
df <- read_csv("df_analisis_final_inmunidad.csv")

# 3. Gráfico para Neoantígenos SB vs ImmuneScore
plot_sb <- ggplot(df, aes(x = N_SB, y = ImmuneScore, color = Tipo_Cancer)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, color = "black", size = 0.5) +
  facet_wrap(~Tipo_Cancer, scales = "free_x") + # "free_x" por si las escalas de N_SB varían mucho
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top") + # Añade R y p-valor
  labs(title = "Relación entre Neoantígenos SB e ImmuneScore",
       x = "Cantidad de Neoantígenos SB (N_SB)",
       y = "ImmuneScore") +
  theme_minimal() +
  theme(legend.position = "none") # Quitamos la leyenda porque ya está en los títulos de los paneles

# Mostrar gráfico SB
print(plot_sb)

# 4. Gráfico para Neoantígenos WB vs ImmuneScore
plot_wb <- ggplot(df, aes(x = N_WB, y = ImmuneScore, color = Tipo_Cancer)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, color = "black", size = 0.5) +
  facet_wrap(~Tipo_Cancer, scales = "free_x") +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top") +
  labs(title = "Relación entre Neoantígenos WB e ImmuneScore",
       x = "Cantidad de Neoantígenos WB (N_WB)",
       y = "ImmuneScore") +
  theme_minimal() +
  theme(legend.position = "none")

# Mostrar gráfico WB
print(plot_wb)

# 5. Opcional: Guardar los gráficos en alta resolución
ggsave("scatter_sb_stats.png", plot_sb, width = 12, height = 8, dpi = 300)
ggsave("scatter_wb_stats.png", plot_wb, width = 12, height = 8, dpi = 300)



