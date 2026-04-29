## Analisiside  estudios longitudinales #
## 10.09.2025 #
# Realizar Cross tabla del tiempo basal de todas las variables 
# #recuperar memoria ram
rm(list = ls())
#.rs.restartR()

library(arsenal)
library(foreign) # llamar bases de datos de tipo SPSS++++
library(finalfit)
library(dplyr)

library(tibble) # for rownames_to_column() function
library(stringr) # for str_squish()
library(flextable)
library(officer)
library(forcats)
library(tableone)
#source("customtab.R")

#llamar base de datos spss
# Cargar CSV de forma estándar
data <- read.csv("MexicanDiet_SyntheticData.csv", header = TRUE, sep = ",", dec = ".", stringsAsFactors = FALSE)

# Verificar estructura
str(data)
head(data)
#summary(data)analisis general
# craer una tabla resumen, bajo los criterios de la libreria arsenal
my_controls<- tableby.control(
  test=T,
  total = T,
  numeric.test = "kwt", cat.test = "chisq", # pruebas estadisticas dependiendo si son numeros o categorias (fequencias)
  numeric.stats = c("meansd", "medianq1q3", "range", "Nmiss2"), # valores para calcular
  cat.stats = c("countpct", "Nmiss2"),
  stats.labels = list(
    meansd= "Mean (SD)", # valores numericos expresados en media y desv est
    medianq1q3= "Median (Q1, Q3)", # expresion alternativa en mediana y cuartil q1 y q3, q2, es la mediana
    range= " Min - Max", # mostrar tambien los rangos
    Nmiss2= "Missing" # mostraran los datos perdidos, es el tratamiento que les da la libreria arsenal
  )
)

#??tableby.control

# comandos para crear las etiquetas de filas de la tabla, en este caso mustrara el SEXO, EDAD y carga viral segun la base de spss
# Crear etiquetas de filas para tu nueva base
my_labels <- list(
  PatientID           = "Patient ID",
  Cite                = "Clinical site",
  BaselineDate        = "Baseline date",
  AppointmentDate     = "Appointment date",
  Day_followup        = "Follow-up (days)",
  TG                  = "Triglycerides (mg/dL)",
  Insulin             = "Insulin (µU/mL)",
  Cholesterol         = "Total cholesterol (mg/dL)",
  Glucose             = "Glucose (mg/dL)",
  HbA1c               = "HbA1c (%)",
  HOMA_IR             = "HOMA-IR index",
  HDL                 = "HDL cholesterol (mg/dL)",
  LDL                 = "LDL cholesterol (mg/dL)",
  ALT                 = "ALT (IU/L)",
  AST                 = "AST (IU/L)",
  BloodPressureSys    = "Systolic blood pressure (mmHg)",
  BloodPressureDia    = "Diastolic blood pressure (mmHg)",
  CRP                 = "C-reactive protein (mg/dL)",
  Weight              = "Weight (kg)",
  BMI                 = "BMI (kg/m²)",
  Waist               = "Waist circumference (cm)",
  Hip                 = "Hip circumference (cm)",
  WHR                 = "Waist-to-hip ratio",
  MaizeIntake         = "Maize intake (servings/day)",
  SugaryBeverages     = "Sugary beverages (servings/day)",
  LegumeIntake        = "Legume intake (servings/day)",
  FastFoodFrequency   = "Fast food frequency (per week)",
  FruitVegetableIntake= "Fruit & vegetable intake (servings/day)",
  AlcoholIntake       = "Alcohol intake (units/week)",
  Gender              = "Gender",
  PhysicalActivity    = "Physical activity level",
  SmokingStatus       = "Smoking status",
  MedicationUse       = "Medication use",
  Comorbidity         = "Comorbidity status"
)

names(data)

# --- Filtrar únicamente Cite0 ---
data_cite0 <- data %>%
  mutate(Cite = trimws(as.character(Cite))) %>%
  filter(tolower(Cite) %in% c("cite0","0"))

# --- Tabla descriptiva SOLO Cite0 (sin estratificar por Cite) ---
table_two <- tableby(
  ~ Gender + TG + Insulin + Cholesterol + Glucose + HbA1c + HOMA_IR +
    HDL + LDL + ALT + AST + BloodPressureSys + BloodPressureDia + CRP +
    Weight + BMI + Waist + Hip + WHR,
  data      = data_cite0,
  control   = my_controls,
  total     = TRUE,
  total.pos = "before"
)

# --- Guardar tabla (tableby → summary) ---
tab <- summary(
  table_two,
  labelTranslations = my_labels,
  text        = TRUE,
  pfootnote   = FALSE,   # sin pruebas → sin notas de p
  digits      = 1,
  digits.pct  = 1L,
  title       = "Summary Statistic"
)

# --- Convertir a data.frame y renombrar primera columna ---
tab1_df  <- as.data.frame(tab)
names(tab1_df)[1] <- "Variable"

# --- Encabezado y pie para SOLO basal ---
header <- str_squish(str_remove(
  "Table 1. Baseline (Cite0) descriptive statistics — GENOMEX cohort", "\n"
))
footer <- str_squish(str_remove(
  "Note: Baseline only (Cite0). No longitudinal tests applied.", "\n"
))

# --- Estilos de flextable ---
customtab_defaults <- function(){
  set_flextable_defaults(
    font.family = "Times New Roman",
    font.size   = 10,
    border.color = "black"
  )
}
customtab_defaults()

custom_tab <- function(df, header, footer){
  flextable(df) %>%
    add_header_lines(header) %>%
    add_footer_lines(footer) %>%
    bold(i = 1, part = "header") %>%
    hline_top(part = "header",
              border = fp_border(color = "red", width = 3, style = "solid")) %>%
    hline(i = 1, part = "header",
          border = fp_border(color = "black", width = 0.25, style = "solid")) %>%
    hline_top(part = "body",
              border = fp_border(color = "black", width = 0.25, style = "solid")) %>%
    hline_bottom(part = "body",
                 border = fp_border(color = "black", width = 0.25, style = "solid")) %>%
    hline_bottom(part = "footer",
                 border = fp_border(color = "black", width = 0.25, style = "solid")) %>%
    border_inner_h(part = "body",
                   border = fp_border(color = "black", width = 0.25, style = "dotted")) %>%
    bg(part = "body", bg = "#f5f5f5") %>%
    align(part = "all", align = "center") %>%
    align(j = 1, part = "all", align = "left") %>%
    autofit()
}

flextable_1 <- custom_tab(tab1_df, header, footer)
flextable_1

# --- Exportar a Word ---
save_as_docx(
  "Table1_Longitudinal" = flextable_1,
  path = "Table1_Longitudinal.docx",
  pr_section = prop_section(
    page_size = page_size(orient = "portrait"),
    type = "continuous"
  )
)

### PASO 2 ####################################################################
## REALIZAR TEST DE NORMALIDAD POR VARIABLES ##################################
###############################################################################

# Librerias necesarias para este paso:
library(foreign) # llamar bases de datos de tipo SPSS++++
library(finalfit)# tablas y pruebas estadisticas, analisis de regresion univariante y multivariante
library(arsenal) 
library(dplyr)
library(ggpubr)
library(ggsignif)
library(RColorBrewer)
library(ggprism)
library(nortest)
library(car)
library(ggpubr)
library(rstatix)

# Define variables bioquímicas
biomarkers <- c("Glucose","TG","Cholesterol","HDL","LDL","HbA1c","HOMA_IR","AST","ALT","CRP","BMI")

# Mantener solo las que existen en tu dataset
biomarkers <- biomarkers[biomarkers %in% names(data)]

# Función segura para Shapiro
shapiro_safe <- function(x){
  x <- x[is.finite(x)]
  n <- length(x)
  if(n >= 3 && n <= 5000) shapiro.test(x)$p.value else NA_real_
}

# Función segura para Lilliefors
lillie_safe <- function(x){
  x <- x[is.finite(x)]
  if(length(x) >= 5) lillie.test(x)$p.value else NA_real_
}

# Calcular pruebas de normalidad por variable y cita
normalidad_por_cita <- lapply(biomarkers, function(var){
  data %>%
    group_by(Cite) %>%
    summarise(
      variable = var,
      n = sum(!is.na(.data[[var]])),
      p_shapiro = shapiro_safe(.data[[var]]),
      p_lillie  = lillie_safe(.data[[var]]),
      .groups="drop"
    )
}) %>% bind_rows()

# Ver resultados
print(normalidad_por_cita)

# Guardar a .txt
write.table(normalidad_por_cita, "normalidad_por_variable_por_cita.txt", sep="\t", row.names = FALSE, quote=F)


## PASO 3 #####################################################################
## Visualización de variables bioquímicas por citas
## ===== Longitudinal: Glucose por cita (Friedman + pairwise Wilcoxon) =====
# instructions: Minimal, robust workflow for longitudinal glucose with paired Wilcoxon tests.

# instructions: Load required libraries for data wrangling, stats, and plotting.
library(dplyr)
library(tidyr)     # pivot_wider to reshape wide format
library(ggpubr)
library(rstatix)

# 1) Prepare data -------------------------------------------------------------
# instructions: Order visits (Cite0–Cite5); cast PatientID as factor; coerce Glucose to numeric; drop NAs.
df <- data %>%
  mutate(
    Cite        = factor(Cite, levels = paste0("Cite", 0:5), ordered = TRUE),
    PatientID   = factor(PatientID),
    Glucose_num = as.numeric(Glucose)
  ) %>%
  filter(!is.na(Cite), !is.na(PatientID), !is.na(Glucose_num))

# 2) Build wide panel ---------------------------------------------------------
# instructions: Reshape to wide format (one row per PatientID, one column per Cite).
wide <- df %>%
  select(PatientID, Cite, Glucose_num) %>%
  pivot_wider(names_from = Cite, values_from = Glucose_num)

# 3) All pairwise Wilcoxon tests ---------------------------------------------
lvls  <- levels(df$Cite)
pairs <- combn(lvls, 2, simplify = FALSE)

pw <- lapply(pairs, function(pr) {
  x <- wide[[pr[1]]]; y <- wide[[pr[2]]]
  idx <- !is.na(x) & !is.na(y)
  if (sum(idx) < 2) return(NULL)  # need ≥2 subjects for paired test
  p  <- wilcox.test(x[idx], y[idx], paired = TRUE, exact = FALSE)$p.value
  data.frame(group1 = pr[1], group2 = pr[2], p = p, n_pairs = sum(idx))
}) %>% bind_rows()

# 4) Adjust p-values and build bracket positions -----------------------------
if (nrow(pw) > 0) {
  pw <- pw %>%
    mutate(p.adj = p.adjust(p, method = "BH")) %>%
    add_significance("p.adj")
  
  ymax_by_cite <- df %>%
    group_by(Cite) %>%
    summarise(ymax = max(Glucose_num, na.rm = TRUE), .groups = "drop")
  
  base_y <- function(g1, g2) {
    max(ymax_by_cite$ymax[ymax_by_cite$Cite %in% c(g1, g2)], na.rm = TRUE)
  }
  
  # Option A: more vertical spacing (15% instead of 6%)
  ystep <- diff(range(df$Glucose_num, na.rm = TRUE)) * 0.15
  
  pw <- pw %>%
    arrange(group1, group2) %>%
    mutate(y.position = mapply(base_y, group1, group2) + row_number() * ystep,
           label = paste0("p=", signif(p.adj, 3), " ", p.adj.signif))
}

# 5) Plot ---------------------------------------------------------------------
p <- ggboxplot(df, x = "Cite", y = "Glucose_num",
               color = "Cite", palette = "jco", width = 0.5) +
  labs(x = "", y = "Glucose (mg/dL)", title = "Glucose by visit (Cite0–Cite5)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.40)))  # more headroom

if (nrow(pw) > 0) {
  p <- p + stat_pvalue_manual(
    pw,
    label      = "label",   # custom label with p-value + stars
    tip.length = 0.01,
    hide.ns    = FALSE
  )
} else {
  message("No pairwise comparisons had ≥2 matched subjects; showing boxplot without p-values.")
}

print(p)

## Export plot as high-resolution TIFF ----------------------------------------
ggsave("Glucose_by_visit.tiff", p,
       width = 7, height = 6, units = "in",   # adjust size as needed
       dpi = 450,                             # resolution (dots per inch)
       compression = "lzw")                   # TIFF compression for smaller file


