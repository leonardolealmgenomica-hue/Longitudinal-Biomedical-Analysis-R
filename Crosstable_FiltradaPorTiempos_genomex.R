## FLUJO DE TRABAJO PARA EL ANALISIS DE ESTUDIOS LONGITUDINALES ##
## SEPTIEMBRE 2025 ##
## CROSSTABLE FILTRADA POR TIEMPO BASAL DPLYR ##

#recuperar memoria ram
rm(list = ls())
#.rs.restartR()

#install.packages("expss")
#install.packages("car")
#install.packages("carData")
#install.packages("expss")
#install.packages("nortest")  # Install the package
#install.packages("car")# Load the package
#install.packages("ggstatsplot")
#source("customtab.R")

# Librerias necesarias para el analisis 
library(arsenal)
library(foreign)
library(finalfit)
library(dplyr)
library(tibble) 
library(stringr) 
library(flextable)
library(officer)
library(forcats)
library(tableone)
library(gt)
library(expss)("maditr")
library(maditr)
library(car)
library(carData)
library(dplyr)
library(nortest)
library(expss)
library(nortest)
library(car)
library(ggstatsplot)
library(dplyr)
library(stringr)
library(arsenal)
library(flextable)
library(officer)

# 1) Leer datos
data <- read.csv("MexicanDiet_SyntheticData.csv", header = TRUE, sep = ",")

# 2) Filtrar SOLO cite0
data <- data %>% mutate(Cite = tolower(Cite))
cita_filtrada <- data %>% filter(Cite == "cite0")

# 3) Controles para tableby
my_controls <- tableby.control(
  test = TRUE,
  total = TRUE,
  numeric.test = "kwt",
  cat.test = "chisq",
  numeric.stats = c("meansd", "medianq1q3", "range", "Nmiss2"),
  cat.stats = c("countpct", "Nmiss2"),
  stats.labels = list(
    meansd = "Mean (SD)",
    medianq1q3 = "Median (Q1, Q3)",
    range = "Min - Max",
    Nmiss2 = "Missing"
  )
)

# 4) Etiquetas legibles en español
my_labels <- list(
  PatientID = "ID del paciente",
  Cite = "Sede / Centro de atención",
  BaselineDate = "Fecha basal",
  AppointmentDate = "Fecha de cita",
  Day_followup = "Día de seguimiento",
  TG = "Triglicéridos",
  Insulin = "Insulina",
  Cholesterol = "Colesterol total",
  Glucose = "Glucosa",
  HbA1c = "Hemoglobina glicosilada (HbA1c)",
  HOMA_IR = "HOMA-IR",
  HDL = "Colesterol HDL",
  LDL = "Colesterol LDL",
  ALT = "ALT (TGP)",
  AST = "AST (TGO)",
  BloodPressureSys = "Presión arterial sistólica",
  BloodPressureDia = "Presión arterial diastólica",
  CRP = "Proteína C reactiva (PCR)",
  Weight = "Peso (kg)",
  BMI = "Índice de masa corporal (IMC)",
  Waist = "Circunferencia de cintura (cm)",
  Hip = "Circunferencia de cadera (cm)",
  WHR = "Relación cintura-cadera (RCC)",
  MaizeIntake = "Consumo de maíz",
  SugaryBeverages = "Bebidas azucaradas",
  LegumeIntake = "Consumo de leguminosas",
  FastFoodFrequency = "Frecuencia de comida rápida",
  FruitVegetableIntake = "Consumo de frutas y verduras",
  AlcoholIntake = "Consumo de alcohol",
  Gender = "Sexo",
  PhysicalActivity = "Actividad física",
  SmokingStatus = "Tabaquismo",
  MedicationUse = "Uso de medicación",
  Comorbidity = "Comorbilidades"
)

# 5) Tabla: comparar variables bioquímicas por cite0
table_two <- tableby(
  ~ TG + Insulin + Cholesterol + Glucose + HbA1c + HOMA_IR +
    HDL + LDL + ALT + AST + CRP + 
    BloodPressureSys + BloodPressureDia +
    Weight + BMI + Waist + Hip + WHR +
    MaizeIntake + SugaryBeverages + LegumeIntake + FastFoodFrequency +
    FruitVegetableIntake + AlcoholIntake +
    Gender + PhysicalActivity + SmokingStatus + MedicationUse + Comorbidity,
  data = cita_filtrada,
  control = my_controls,
  total = TRUE,
  total.pos = "before"
)

tab <- summary(
  table_two,
  labelTranslations = my_labels,
  text = TRUE,
  pfootnote = TRUE,
  digits = 1,
  digits.pct = 1L,
  title = "Estadistica descriptiva de la Cita Basal Genomex"
)

# 6) A data.frame para formatear
tab1_df <- as.data.frame(tab)

# Renombrar primera columna de forma segura
names(tab1_df)[1] <- "Variable"

# 7) Flextable
header <- "Tabla 1. Caracteristicas generales, metabolicas y antropometricas de los pacientes de la intervencion Genomex"
footer <- "(1) Chi-squared or Fisher's exact test; (2) Kruskal–Wallis test"

set_flextable_defaults(font.family = "Times New Roman",
                       font.size = 11,
                       border.color = "black")

custom_tab <- function(df, header, footer){
  flextable(df) %>%
    add_header_lines(header) %>%
    add_footer_lines(footer) %>%
    bold(i = 1, part = "header") %>%
    hline_top(part = "header",
              border = fp_border(color = "black", width = 3)) %>%
    hline(i = 1, part = "header",
          border = fp_border(color = "black", width = 0.25)) %>%
    hline_top(part = "body",
              border = fp_border(color = "black", width = 0.25)) %>%
    hline_bottom(part = "body",
                 border = fp_border(color = "black", width = 0.25)) %>%
    hline_bottom(part = "footer",
                 border = fp_border(color = "black", width = 0.25)) %>%
    border_inner_h(part = "body",
                   border = fp_border(color = "black", width = 0.25, style = "dotted")) %>%
    autofit(part = "body") %>%
    bg(part = "body", bg = "#f5f5f5") %>%
    align(part = "all", align = "center") %>%
    align(j = 1, part = "all", align = "left")
}

flextable_1 <- custom_tab(tab1_df, header, footer)
flextable_1
# Save as word .docx
save_as_docx(flextable_1, path = "table1_Basal_Genomex.docx",
             pr_section =
               prop_section(page_size = page_size(orient = "portrait"),
                            type = "continuous"))