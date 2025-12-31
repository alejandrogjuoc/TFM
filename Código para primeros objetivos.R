########## OBJETIVO 1 ##########

# datos
data_clinical_patient <- read.delim2("C:/Users/aleja/OneDrive/Escritorio/Máster Bioinformática/TFM/brain_cptac_2020/data_clinical_patient.txt", comment.char="#") 
# la función comment.char identifica las líneas comentadas 
# dentro de la base de datos todas las que empiezan por "#"
data_clinical_sample <- read.delim("C:/Users/aleja/OneDrive/Escritorio/Máster Bioinformática/TFM/brain_cptac_2020/data_clinical_sample.txt", comment.char="#")
data_mrna_seq_v2_rsem <- read.delim("C:/Users/aleja/OneDrive/Escritorio/Máster Bioinformática/TFM/brain_cptac_2020/data_mrna_seq_v2_rsem.txt")
data_mutations <- read.delim("C:/Users/aleja/OneDrive/Escritorio/Máster Bioinformática/TFM/brain_cptac_2020/data_mutations.txt", comment.char="#")

# ver nombres de columnas
names(data_clinical_patient)
names(data_clinical_sample)
names(data_mrna_seq_v2_rsem)
names(data_mutations)

# función para corregir cambios de formato
# definición de la función
normalize_sample_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("^X", "", x)
  x <- gsub("^\\.", "", x)
  x <- gsub("[\\._]", "-", x)
  x <- gsub("\\s+", "", x)
  x
}
# aplicamos la función a las bases de datos que lo requieren
data_mutations_norm <- normalize_sample_id(unique(data_mutations$Tumor_Sample_Barcode))
data_mrna_seq_v2_rsem_norm <- normalize_sample_id(colnames(data_mrna_seq_v2_rsem)[-1])

# hacemos la tabla resumen para estudiar la N
library(dplyr)
library(stringr)
# identificamos las muestras que tienen datos de RNAseq y mutaciones
clin_sample <- data_clinical_sample %>%
  mutate(
    tiene_mut = SAMPLE_ID %in% data_mutations_norm,
    tiene_rna = SAMPLE_ID %in% data_mrna_seq_v2_rsem_norm
  )

# A nivel de paciente: si tiene al menos una muestra con mutación o RNAseq
paciente_nivel <- clin_sample %>%
  group_by(PATIENT_ID, CANCER_TYPE) %>%
  summarise(
    tiene_mut = any(tiene_mut),
    tiene_rna = any(tiene_rna),
    ambos = any(tiene_mut & tiene_rna),
    .groups = "drop"
  )

# creamos la tabla
tabla_resumen <- paciente_nivel %>%
  group_by(CANCER_TYPE) %>%
  summarise(
    N_pacientes = n_distinct(PATIENT_ID),
    N_pacientes_mut = sum(tiene_mut),
    N_pacientes_RNAseq = sum(tiene_rna),
    RNA_seq_y_mutaciones = sum(ambos),
    .groups = "drop"
  ) %>%
  arrange(desc(N_pacientes))

tabla_resumen

library(ggplot2)
library(dplyr)
library(forcats)
# gráfico para la variable SEX
data_clinical_patient %>%
  count(SEX) %>%
  mutate(perc = n/sum(n) * 100) %>%
  ggplot(aes(x= "", y = n, fill = SEX)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) +
  geom_text(aes(label = paste0(round(perc, 1), "%")),
            position = position_stack(vjust = 0.5)) +
  theme_void() +
  labs(title = "Sexo de los pacientes", fill = "Sexo")

# gráfico para la variable ETHNICITY
data_clinical_patient %>%
  count(ETHNICITY) %>%
  mutate(ETHNICITY = fct_reorder(ETHNICITY, n, .desc = TRUE)) %>%
  ggplot(aes(x= ETHNICITY, y = n, fill = ETHNICITY)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = n),
            vjust = -0.5, size = 5) +
  labs(title = "Etnia de los pacientes",
       x = "Etnia",
       y = "Número de pacientes",
       fill = "Etnia") +
  theme_minimal(base_line_size = 14) +
  theme(plot.title = element_text(hjust = 0.5))
# gráfico para la variable UPDATED_GRADE
data_clinical_patient %>%
  count(UPDATED_GRADE) %>%
  mutate(UPDATED_GRADE = fct_reorder(UPDATED_GRADE, n, .desc = TRUE)) %>%
  ggplot(aes(x= UPDATED_GRADE, y = n, fill = UPDATED_GRADE)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = n),
            vjust = -0.3, size = 5, color = "black") +
  labs(title = "Estadio de los tumores",
       x = "Estadio de los tumores",
       y = "Número de pacientes",
       fill = "Estadio de los pacientes") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5))
# gráfico para la variable OS_STATUS
data_clinical_patient %>%
  count(OS_STATUS) %>%
  mutate(perc = n/sum(n) * 100) %>%
  ggplot(aes(x= "", y = n, fill = OS_STATUS)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) +
  geom_text(aes(label = paste0(round(perc, 1), "%")),
            position = position_stack(vjust = 0.5)) +
  theme_void() +
  labs(title = "Estatus de los pacientes", fill = "Estatus")
# gráfico para la variable AGE
ggplot(data_clinical_patient, aes(x = AGE)) +
  geom_histogram(bins = 26, fill = "#4DAF4A", color = "white", alpha = 0.8) +
  labs(title = "Distribución de la edad de los pacientes",
       x = "Edad",
       y = "Número de pacientes") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5))

summary(data_clinical_patient$AGE)
cat("SD =", sd(data_clinical_patient$AGE))

# comprobamos que los nombres sean los mismos
clin_sample <- data_clinical_sample %>%
  rename(PATIENT_ID = PATIENT_ID, CANCER_TYPE = CANCER_TYPE) %>%
  distinct(PATIENT_ID, CANCER_TYPE)
# unimos los datos por paciente
clin_full <- clin_sample %>%
  left_join(data_clinical_patient, by = "PATIENT_ID")
# hacemos el resumen
clin_summary <- clin_full %>%
  group_by(CANCER_TYPE) %>%
  summarise(
    N_niñas = sum(SEX %in% c("Female"), na.rm = TRUE),
    N_niños = sum(SEX %in% c("Male"), na.rm = TRUE),
    Edad_media = round(mean(as.numeric(AGE), na.rm = TRUE), 1),
    Edad_mediana = round(median(as.numeric(AGE), na.rm = TRUE), 1),
    N_vivos = sum(OS_STATUS %in% c("LIVING"), na.rm = TRUE),
    N_fallecidos = sum(OS_STATUS %in% c("DECEASED"), na.rm = TRUE),
    .groups = "drop"
  )
# unimos a la tabla 
tabla_completa <- tabla_resumen %>%
  left_join(clin_summary, by = "CANCER_TYPE")

tabla_completa %>%
  select(CANCER_TYPE, N_niñas, N_niños, Edad_media, N_vivos, N_fallecidos)

# Aseguramos nombres y unimos datos clínicos
clin_full <- data_clinical_sample %>%
  select(PATIENT_ID, CANCER_TYPE) %>%
  distinct() %>%
  left_join(data_clinical_patient, by = "PATIENT_ID")

# Filtramos y limpiamos edad
clin_full <- clin_full %>%
  mutate(
    SEX = toupper(SEX),  # estandariza "Male"/"MALE" → "MALE"
    OS_STATUS = ifelse(grepl("DECEASED", OS_STATUS, ignore.case = TRUE), "DECEASED", "LIVING"),
    AGE = as.numeric(AGE)
  ) %>%
  filter(!is.na(AGE), !is.na(CANCER_TYPE), !is.na(SEX), !is.na(OS_STATUS))

# gráfico supervivencia por tipo de tumor 
ggplot(clin_full, aes(x = CANCER_TYPE, fill = OS_STATUS)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Proporción de supervivencia por tipo de tumor",
       x = "Tipo de tumor", y = "% de pacientes", fill = "Estado vital") +
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# gráfico distribución de sexo por tipo de tumor
ggplot(clin_full, aes(x = CANCER_TYPE, fill = SEX)) +
  geom_bar(position = "dodge") +
  labs(title = "Distribución del sexo por tipo de tumor",
       x = "Tipo de tumor", y = "Número de pacientes", fill = "Sexo") +
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# distribución de la edad por tipo de tumor
ggplot(clin_full, aes(x = CANCER_TYPE, y = AGE, fill = CANCER_TYPE)) +
  geom_boxplot(outlier.shape = 16, outlier.alpha = 0.5) +
  labs(
    title = "Distribución de la edad por tipo de tumor",
    x = "Tipo de tumor",
    y = "Edad (años)",
    fill = "Tipo de tumor"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5)
  )


# Tabla de contingencia 1
tabla_cancer_os <- table(clin_full$CANCER_TYPE, clin_full$OS_STATUS)

# Test Chi-cuadrado tipo de cáncer y supervivencia
chi_resultado_1 <- chisq.test(tabla_cancer_os)

chi_resultado_1

# Tabla contingencia 2

tabla_cancer_sex <- table(clin_full$CANCER_TYPE, clin_full$SEX)

# Test Chi-cuadrado tipo de cáncer sexo
chi_resultado_2 <- chisq.test(tabla_cancer_sex)

chi_resultado_2

# Test ANOVA edad con tipo de cáncer y supervivencia
anova_cancer_age <- aov(AGE ~ CANCER_TYPE, data = clin_full)
summary(anova_cancer_age)

library(car)
# Normalidad por grupo
by(clin_full$AGE, clin_full$CANCER_TYPE, shapiro.test)

# Homogeneidad de varianzas
bartlett.test(AGE ~ CANCER_TYPE, data = clin_full)
# o más robusto:

leveneTest(AGE ~ CANCER_TYPE, data = clin_full)

kruskal.test(AGE~CANCER_TYPE, data = clin_full)

########## OBJETIVO 2 ##########

library(dplyr)
# datos
data_mutations <- read.delim("C:/Users/aleja/OneDrive/Escritorio/Máster Bioinformática/TFM/brain_cptac_2020/data_mutations.txt", comment.char="#")
# filtrado de mutaciones missense
mut_missense <- data_mutations %>%
  filter(Variant_Classification == "Missense_Mutation")
# número total de mutaciones missense
cat("Total de mutaciones missense:", nrow(mut_missense), "\n")

# número de genes únicos afectados
cat("Número de genes distintos afectados:", length(unique(mut_missense$Hugo_Symbol)), "\n")

# 10 genes más afectados
mut_missense %>%
  count(Hugo_Symbol, sort = TRUE) %>%
  head(10)

# pacientes que tienen mutaciones
mut_missense_pacientes <- mut_missense %>%
  select(Tumor_Sample_Barcode, Hugo_Symbol) %>%
  distinct()
mut_missense_resumen <- mut_missense_pacientes %>%
  group_by(Tumor_Sample_Barcode) %>%
  summarise(N_genes_mutados = n_distinct(Hugo_Symbol))

# vinculamos con los datos clínicos
mut_missense <- mut_missense %>%
  mutate(SAMPLE_ID = normalize_sample_id(Tumor_Sample_Barcode))

clin_full <- clin_full %>%
  mutate(SAMPLE_ID = normalize_sample_id(PATIENT_ID))

# unimos
clin_missense <- clin_full %>%
  left_join(mut_missense, by = "SAMPLE_ID")
mut_missense_summary <- mut_missense %>%
  left_join(data_clinical_sample, by = c("Tumor_Sample_Barcode" = "SAMPLE_ID")) %>%
  group_by(CANCER_TYPE) %>%
  summarise(N_mutaciones = n(),
            N_muestras = n_distinct(Tumor_Sample_Barcode),
            N_genes = n_distinct(Hugo_Symbol)) %>%
  arrange(desc(N_mutaciones))
mut_missense_summary

# Carga de librerías
library(tidyverse)
# Para el análisis de varianza (ANOVA)
# Requiere instalación: install.packages("car")
# library(car) 

# --- A. CARGA Y PREPARACIÓN DE DATOS PARA ANÁLISIS ---

# Cargar el archivo generado
df_analisis <- read_csv("df_analisis_final_missense.csv", show_col_types = FALSE)

# Convertir tipos de datos para las pruebas estadísticas
df_analisis <- df_analisis %>%
  mutate(
    N_SB = as.numeric(N_SB),
    N_WB = as.numeric(N_WB),
    Num_Mutaciones = as.numeric(Num_Mutaciones),
    Edad = as.numeric(Edad),
    # Las variables categóricas deben ser factores para las pruebas T y ANOVA
    Sexo = as.factor(Sexo),
    Tipo_Cancer = as.factor(Tipo_Cancer),
    Tiene_SB = as.factor(Tiene_SB),
    Tiene_WB = as.factor(Tiene_WB)
  )

# NOTA: Agrupamos las categorías de cáncer con baja frecuencia para asegurar la
# robustez del ANOVA (grupos con menos de 5 pacientes se agrupan en 'Other/Rare').
cancer_counts <- table(df_analisis$Tipo_Cancer)
low_freq_cancers <- names(cancer_counts[cancer_counts < 5])
df_analisis <- df_analisis %>%
  mutate(Tipo_Cancer_Agrupado = ifelse(Tipo_Cancer %in% low_freq_cancers, "Other/Rare", as.character(Tipo_Cancer))) %>%
  mutate(Tipo_Cancer_Agrupado = as.factor(Tipo_Cancer_Agrupado))

length(df_analisis$Patient_ID)
# 1. Número total de SB y WB
print("--- 1. Conteo Total de Péptidos (N=138 pacientes) ---")
conteo_total <- df_analisis %>%
  summarise(
    N_Total_SB = sum(N_SB),
    N_Total_WB = sum(N_WB)
  )
print(conteo_total)

# 2. Número de pacientes con y sin SB y WB
print("\n--- 2. Conteo de Pacientes con/sin Unión ---")
conteo_pacientes <- df_analisis %>%
  summarise(
    Pacientes_Con_SB = sum(Tiene_SB == "Sí"),
    Pacientes_Sin_SB = sum(Tiene_SB == "No"),
    Pacientes_Con_WB = sum(Tiene_WB == "Sí"),
    Pacientes_Sin_WB = sum(Tiene_WB == "No")
  )
print(conteo_pacientes)



library(ggplot2)

# --- A. Correlación: N° SB vs. Número de Mutaciones ---
# SB vs. Mutaciones
cor_SB_Mut <- cor.test(df_analisis$N_SB, df_analisis$Num_Mutaciones, method = "pearson")
cat(sprintf("SB vs. Num_Mutaciones: r = %.4f, p = %.4f\n", cor_SB_Mut$estimate, cor_SB_Mut$p.value))

grafico_sb_mut <- df_analisis %>%
  ggplot(aes(x = Num_Mutaciones, y = N_SB)) +
  geom_point(alpha = 0.6, color = "#1B9E77") + # Puntos de datos
  geom_smooth(method = "lm", se = TRUE, color = "#7570B3") + # Línea de regresión lineal con intervalo de confianza
  labs(
    title = "Asociación entre N° de Péptidos SB y N° de Mutaciones Missense",
    x = "Número de Mutaciones Missense (por paciente)",
    y = "N° de Péptidos SB (Strong Binders)"
  ) +
  theme_minimal() +
  # Añadir el coeficiente de correlación (r) y el p-valor
  annotate("text", x = max(df_analisis$Num_Mutaciones) * 0.8, y = max(df_analisis$N_SB) * 0.9, 
           label = paste0("r = 0.3360\np < 0.001"), hjust = 1, size = 4)

print(grafico_sb_mut)


# SB vs. Edad
cor_SB_Edad <- cor.test(df_analisis$N_SB, df_analisis$Edad, method = "pearson")
cat(sprintf("SB vs. Edad: r = %.4f, p = %.4f\n", cor_SB_Edad$estimate, cor_SB_Edad$p.value))

# --- B. Correlación: N° SB vs. Edad ---
grafico_sb_edad <- df_analisis %>%
  ggplot(aes(x = Edad, y = N_SB)) +
  geom_point(alpha = 0.6, color = "#D95F02") +
  geom_smooth(method = "lm", se = TRUE, color = "#7570B3") +
  labs(
    title = "Asociación entre N° de Péptidos SB y Edad",
    x = "Edad (años)",
    y = "N° de Péptidos SB (Strong Binders)"
  ) +
  theme_minimal()

print(grafico_sb_edad)

# C.2. Asociación con Sexo (Prueba T de Student)
print("\n--- C.2. Prueba t: Péptidos vs. Sexo ---")

# SB vs. Sexo
prueba_t_SB_Sexo <- t.test(N_SB ~ Sexo, data = df_analisis)
cat(sprintf("SB vs. Sexo (Prueba T): p = %.4f\n", prueba_t_SB_Sexo$p.value))

# --- C. Prueba T: N° SB vs. Sexo ---
grafico_sb_sexo <- df_analisis %>%
  ggplot(aes(x = Sexo, y = N_SB, fill = Sexo)) +
  geom_boxplot(alpha = 0.7, width = 0.5, outlier.shape = NA) + # Ocultar outliers para usar geom_jitter
  geom_jitter(width = 0.2, alpha = 0.4, color = "black") + # Mostrar puntos individuales
  labs(
    title = "Distribución de Péptidos SB por Sexo",
    x = "Sexo",
    y = "N° de Péptidos SB"
  ) +
  scale_fill_manual(values = c("Male" = "#377EB8", "Female" = "#E41A1C")) +
  theme_minimal() +
  theme(legend.position = "none")

print(grafico_sb_sexo)

# C.3. Asociación con Tipo de Cáncer (ANOVA)
print("\n--- C.3. ANOVA: Péptidos vs. Tipo de Cáncer (Agrupado) ---")

# SB vs. Tipo_Cancer_Agrupado
anova_SB_Cancer <- aov(N_SB ~ Tipo_Cancer_Agrupado, data = df_analisis)
cat("SB vs. Tipo_Cancer_Agrupado:\n")
print(summary(anova_SB_Cancer))
# --- D. ANOVA: N° SB vs. Tipo de Cáncer Agrupado ---
# Usamos Tipo_Cancer_Agrupado
grafico_sb_cancer <- df_analisis %>%
  ggplot(aes(x = Tipo_Cancer_Agrupado, y = N_SB, fill = Tipo_Cancer_Agrupado)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.4, color = "black") +
  labs(
    title = "Distribución de Péptidos SB por Tipo de Cáncer",
    x = "Tipo de Cáncer (Agrupado)",
    y = "N° de Péptidos SB"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1) # Rotar etiquetas X
  )

print(grafico_sb_cancer)

# Carga de librerías
library(tidyverse)
library(survival)
library(survminer)
library(readr)

# --- 1. CARGA DE DATOS Y MERGE CON SUPERVIVENCIA (OS) ---

# Cargar el archivo de análisis generado
df_analisis <- read_csv("df_analisis_final_missense.csv", show_col_types = FALSE)

# Función para leer archivos CPTAC (Saltando líneas de metadata)
read_cptac_file <- function(file_path, first_data_row = 5) {
  df <- read_tsv(file_path, skip = first_data_row - 1, col_names = TRUE, show_col_types = FALSE)
  colnames(df)[1] <- sub("^#", "", colnames(df)[1])
  colnames(df) <- str_trim(colnames(df))
  return(df)
}
df_pacientes_raw <- read_cptac_file("data_clinical_patient.txt", first_data_row = 5)


# 1.1. Limpiar y seleccionar columnas de supervivencia
df_supervivencia <- df_pacientes_raw %>%
  rename(
    Patient_ID = PATIENT_ID,
    OS_Status = OS_STATUS,
    OS_Months = OS_MONTHS
  ) %>%
  mutate(OS_Months = as.numeric(OS_Months)) %>% 
  mutate(
    OS_Event = case_when(
      OS_Status == "DECEASED" ~ 1,
      OS_Status == "LIVING" ~ 0,
      TRUE ~ NA_real_ 
    )
  ) %>%
  select(Patient_ID, OS_Months, OS_Event) %>%
  drop_na(OS_Months, OS_Event)


# 1.2. Merge del análisis con los datos de supervivencia
df_analisis_os <- df_analisis %>%
  left_join(df_supervivencia, by = "Patient_ID") %>%
  drop_na(N_SB, N_WB, OS_Months, OS_Event) # Solo pacientes con conteo de péptidos y datos OS válidos


# --- 2. DISCRETIZACIÓN DE SB y WB Y ANÁLISIS KM ---

# 2.1. Definir los puntos de corte (medianas de N_SB y N_WB)
mediana_sb <- median(df_analisis_os$N_SB, na.rm = TRUE)
mediana_wb <- median(df_analisis_os$N_WB, na.rm = TRUE)

message(paste0("✅ Punto de corte para N_SB: Mediana = ", mediana_sb))
message(paste0("✅ Punto de corte para N_WB: Mediana = ", mediana_wb))


# 2.2. Crear los grupos binarios
df_analisis_os <- df_analisis_os %>%
  mutate(
    SB_Group = factor(ifelse(N_SB >= mediana_sb, 
                             paste0("Alto SB (>= ", mediana_sb, ")"), 
                             paste0("Bajo SB (< ", mediana_sb, ")"))),
    
    WB_Group = factor(ifelse(N_WB >= mediana_wb, 
                             paste0("Alto WB (>= ", mediana_wb, ")"), 
                             paste0("Bajo WB (< ", mediana_wb, ")")))
  )


# --- 3. ANÁLISIS DE KAPLAN-MEIER Y LOG-RANK TEST ---

# A. ANÁLISIS PARA STRONG BINDERS (N_SB)
km_fit_sb <- survfit(Surv(OS_Months, OS_Event) ~ SB_Group, data = df_analisis_os)
grafico_km_sb <- ggsurvplot(
  km_fit_sb,
  data = df_analisis_os,
  pval = TRUE, conf.int = FALSE, risk.table = TRUE, risk.table.col = "strata",
  legend.title = "N° Péptidos SB",
  legend.labs = levels(df_analisis_os$SB_Group),
  title = "Supervivencia Global (OS) según la carga de Péptidos SB",
  xlab = "Tiempo de Supervivencia (Meses)",
  ggtheme = theme_bw()
)
ggsave("Grafico_Kaplan_Meier_SB_OS.png", plot = grafico_km_sb$plot, width = 8, height = 6, dpi = 300)


# B. ANÁLISIS PARA WEAK BINDERS (N_WB)
km_fit_wb <- survfit(Surv(OS_Months, OS_Event) ~ WB_Group, data = df_analisis_os)
grafico_km_wb <- ggsurvplot(
  km_fit_wb,
  data = df_analisis_os,
  pval = TRUE, conf.int = FALSE, risk.table = TRUE, risk.table.col = "strata",
  legend.title = "N° Péptidos WB",
  legend.labs = levels(df_analisis_os$WB_Group),
  title = "Supervivencia Global (OS) según la carga de Péptidos WB",
  xlab = "Tiempo de Supervivencia (Meses)",
  ggtheme = theme_bw()
)
ggsave("Grafico_Kaplan_Meier_WB_OS.png", plot = grafico_km_wb$plot, width = 8, height = 6, dpi = 300)

print(grafico_km_sb)
print(grafico_km_wb)

# Re-ejecutar el anidamiento (si es necesario) y el primer mutate:
df_nested_sb <- df_analisis_os %>%
  mutate(Tipo_Cancer = as.factor(Tipo_Cancer)) %>%
  group_by(Tipo_Cancer) %>%
  nest() %>%
  mutate(km_fit = map(data, ~ survfit(Surv(OS_Months, OS_Event) ~ SB_Group, data = .)))


# Modelo SB
df_plots_sb <- df_nested_sb %>%
  mutate(
    # Usamos pmap para iterar sobre TRES columnas: km_fit, data, y Tipo_Cancer_Agrupado
    plot_object = pmap(list(km_fit, data, Tipo_Cancer), 
                       function(m, d, name) {
                         ggsurvplot(m, 
                                    data = d, # Aquí pasamos la data (d) correctamente
                                    pval = TRUE, conf.int = FALSE, risk.table = TRUE, 
                                    risk.table.col = "strata", 
                                    legend.labs = c("Alto SB", "Bajo SB"),
                                    title = paste("OS por Carga SB:", name), # Usamos el nombre (name) para el título
                                    xlab = "Tiempo de Supervivencia (Meses)",
                                    ggtheme = theme_bw(base_size = 10))$plot
                       })
  )

# El mismo ajuste para WB
df_nested_wb <- df_nested_sb # Reutilizamos el anidamiento
df_plots_wb <- df_nested_wb %>%
  mutate(km_fit = map(data, ~ survfit(Surv(OS_Months, OS_Event) ~ WB_Group, data = .))) %>%
  mutate(
    plot_object = pmap(list(km_fit, data, Tipo_Cancer), 
                       function(m, d, name) {
                         ggsurvplot(m, 
                                    data = d, # Aquí pasamos la data (d) correctamente
                                    pval = TRUE, conf.int = FALSE, risk.table = TRUE, 
                                    risk.table.col = "strata", 
                                    legend.labs = c("Alto WB", "Bajo WB"),
                                    title = paste("OS por Carga WB:", name), 
                                    xlab = "Tiempo de Supervivencia (Meses)",
                                    ggtheme = theme_bw(base_size = 10))$plot
                       })
  )




# A. GUARDADO PARA STRONG BINDERS (SB)

# 1. Crear la columna de filename
df_plots_sb_final <- df_plots_sb %>%
  mutate(
    filename = paste0("KM_SB_", gsub(" |/|\\(|\\)", "_", Tipo_Cancer), ".png")
  )

# 2. Guardar utilizando pwalk con la sintaxis simplificada y correcta
pwalk(.l = list(filename = df_plots_sb_final$filename, 
                plot_object = df_plots_sb_final$plot_object), 
      .f = function(filename, plot_object) {
        ggsave(filename = filename, 
               plot = plot_object, 
               width = 6, 
               height = 5, 
               dpi = 300)
      }
)



# B. GUARDADO PARA WEAK BINDERS (WB)

# 1. Crear la columna de filename
df_plots_wb_final <- df_plots_wb %>%
  mutate(
    filename = paste0("KM_WB_", gsub(" |/|\\(|\\)", "_", Tipo_Cancer), ".png")
  )

# 2. Guardar utilizando pwalk con la sintaxis simplificada y correcta
pwalk(.l = list(filename = df_plots_wb_final$filename, 
                plot_object = df_plots_wb_final$plot_object), 
      .f = function(filename, plot_object) {
        ggsave(filename = filename, 
               plot = plot_object, 
               width = 6, 
               height = 5, 
               dpi = 300)
      }
)

############ OBJETIVO 4 #################

library(tidyverse)
df_rsem <- read_tsv("data_mrna_seq_v2_rsem.txt", show_col_types = FALSE)
df_muestras_raw <- read_cptac_file("data_clinical_sample.txt", first_data_row = 5)
# Limpieza y mapeo
df_mapeo_muestra <- df_muestras_raw %>%
  rename(Patient_ID = PATIENT_ID, Sample_ID = SAMPLE_ID) %>%
  select(Patient_ID, Sample_ID) %>%
  drop_na()

# Transformar el dataframe RSEM:
df_rsem_limpio <- df_rsem %>%
  rename(Gene_ID = Hugo_Symbol)

# Filtrar solo las columnas de muestras que corresponden a tus pacientes analizados
# (Esto requiere una lista de Sample_ID válidos. Usaremos el mapeo.)
muestras_validas <- df_mapeo_muestra$Sample_ID

df_rsem_final <- df_rsem_limpio %>%
  # Seleccionar solo la columna de Gene_ID y las Sample_ID que coinciden con tus pacientes
  select(Gene_ID, any_of(muestras_validas)) %>%
  # Si quedan valores duplicados de Gene_ID (ej. isoformas), se promedian
  group_by(Gene_ID) %>%
  summarise(across(everything(), mean), .groups = 'drop') %>%
  # Asegurar que Gene_ID sea la primera columna
  ungroup()

cat(paste("Total de genes en RSEM:", nrow(df_rsem_final), "\n"))
cat(paste("Total de muestras en RSEM:", ncol(df_rsem_final) - 1, "\n"))

