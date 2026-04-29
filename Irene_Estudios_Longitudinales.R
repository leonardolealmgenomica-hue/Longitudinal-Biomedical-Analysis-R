#recuperar memoria ram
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
library(gt)
#install.packages("expss")
library(expss)
install.packages("maditr")
library(maditr)
#install.packages("car")
library(car)
#install.packages("carData")
library(carData)
library(dplyr)
library(nortest)
#install.packages("expss")
library(expss)
#install.packages("nortest")  # Install the package
library(nortest)
#install.packages("car")# Load the package
library(car)
#install.packages("ggstatsplot")
library(ggstatsplot)


#source("customtab.R")

# Paquetes
library(dplyr)
library(stringr)
library(arsenal)
library(flextable)
library(officer)

# 1) Leer datos
data <- read.csv("C:/Users/irene/OneDrive/Escritorio/Escuela/Bioinformática/Estudios longitudinales/MexicanDiet_SyntheticData.csv",
                 header = TRUE, sep = ",")

# 2) Filtrar SOLO visitas basales (cite0)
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

# 4) Etiquetas legibles
my_labels <- list(
  TG = "TG",
  Insulin = "Insulin",
  Cholesterol = "Cholesterol",
  Glucose = "Glucose",
  HbA1c = "HbA1c",
  HOMA_IR = "HOMA-IR",
  HDL = "HDL",
  LDL = "LDL",
  AST = "AST",
  ALT = "ALT",
  BloodPressureSys = "Blood Pressure (Sys)",
  BloodPressureDia = "Blood Pressure (Dia)",
  CRP = "CRP",
  Weight = "Weight",
  BMI = "BMI",
  Waist = "Waist",
  Hip = "Hip",
  WHR = "WHR",
  MaizeIntake = "Maize Intake",
  SugaryBeverages = "Sugary Beverages",
  LegumeIntake = "Legume Intake",
  FastFoodFrequency = "Fast Food Frequency",
  FruitVegetableIntake = "Fruit & Vegetable Intake",
  AlcoholIntake = "Alcohol Intake",
  Gender = "Gender",
  PhysicalActivity = "Physical Activity"
)

# 5) Tabla: comparar variables bioquímicas por (ej.) Gender en SOLO basales
table_two <- tableby(
  ~ TG + Insulin + Cholesterol +
    Glucose + HbA1c + HOMA_IR + HDL + LDL +
    AST + ALT,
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
  title = "Summary Statistics (Baseline only: cite0)"
)

# 6) A data.frame para formatear
tab1_df <- as.data.frame(tab)
# Renombrar primera columna de forma segura
names(tab1_df)[1] <- "Variable"

# 7) Flextable bonito
header <- "Table 1. Biochemical profile at baseline (cite0) by Gender"
footer <- "(1) Chi-squared or Fisher's exact test; (2) Kruskal–Wallis test"

set_flextable_defaults(font.family = "Times New Roman",
                       font.size = 10,
                       border.color = "black")

custom_tab <- function(df, header, footer){
  flextable(df) %>%
    add_header_lines(header) %>%
    add_footer_lines(footer) %>%
    bold(i = 1, part = "header") %>%
    hline_top(part = "header",
              border = fp_border(color = "red", width = 3)) %>%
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
save_as_docx(flextable_1, path = "table_1.2.docx",
             pr_section =
               prop_section(page_size = page_size(orient = "portrait"),
                            type = "continuous"))

#2 Checar normalidad 
library(foreign) # llamar bases de datos de tipo SPSS++++
library(finalfit)# tablas y pruebas estadisticas, analisis de regresion univariante y multivariante
library(arsenal) 
library(ggplot2)
library(dplyr)
library(ggpubr)
library(ggsignif)
library(RColorBrewer)
library(ggprism)
library(nortest)
library(carData)
library(car)
library(ggpubr)
library(rstatix)

data
library(dplyr)
library(nortest)  # para lillie.test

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

# Guardar a CSV
write.csv(normalidad_por_cita, "normalidad_por_variable_por_cita.csv", row.names = FALSE)

#NUEVO MODELOS LINEALES MIXTOS
# Instala si hace falta:
# install.packages(c("tidyverse","lme4","lmerTest","broom.mixed","performance","survival","survminer"))

library(tidyverse)
library(lme4)
library(lmerTest)     # para p-values en lmer
library(broom.mixed)  # tidy() de modelos mixtos
library(performance)  # chequeos rápidos
library(survival)     # Cox / KM
library(survminer)    # plots (opcional)
#install.packages("future")
library(future)

df <- readr::read_csv("MexicanDiet_SyntheticData.csv") %>%
  mutate(
    # Uniformar nombres
    Cite = as.factor(Cite),
    Gender = factor(Gender),
    SmokingStatus = factor(SmokingStatus),
    PhysicalActivity = factor(PhysicalActivity),
    MedicationUse = factor(MedicationUse),
    Comorbidity = factor(Comorbidity)
  )

# Lista de biomarcadores (ajústala si quieres menos/más)
biomarkers <- c("TG","Insulin","Cholesterol","Glucose","HbA1c","HOMA_IR",
                "HDL","LDL","ALT","AST","CRP","Weight","BMI","Waist","Hip","WHR")

diet_vars <- c("MaizeIntake","SugaryBeverages","LegumeIntake",
               "FastFoodFrequency","FruitVegetableIntake","AlcoholIntake")

# Función que ajusta el modelo para un biomarcador dado
fit_one <- function(var){
  form <- as.formula(
    paste0(var, " ~ Day_followup + ",
           paste(diet_vars, collapse = " + "),
           " + (1|PatientID)")
  )
  m <- lmer(form, data = df, REML = FALSE)
  # p-values de los términos fijos
  coefs <- broom.mixed::tidy(m, effects = "fixed") %>%
    select(term, estimate, std.error, statistic, p.value)
  # marcar si algún término de dieta es significativo (FDR para múltiples pruebas)
  diet_p <- coefs %>% filter(term %in% diet_vars) %>% pull(p.value)
  tibble(
    biomarker = var,
    any_diet_sig_raw = any(diet_p < 0.05, na.rm = TRUE),
    min_p_diet_raw = suppressWarnings(min(diet_p, na.rm = TRUE)),
    model = list(m),
    coefs = list(coefs)
  )
}

results_list <- purrr::map_df(biomarkers, fit_one)

# Ajuste por FDR a nivel de biomarcador usando el p mínimo de dieta
results <- results_list %>%
  mutate(min_p_diet_fdr = p.adjust(min_p_diet_raw, method = "fdr")) %>%
  arrange(min_p_diet_fdr)

# Tabla de resumen: ¿qué biomarcadores muestran algún efecto de dieta?
results %>%
  transmute(biomarker, min_p_diet_raw, min_p_diet_fdr,
            affected_by_diet = min_p_diet_fdr < 0.05) %>%
  print(n = Inf)

#ANOVA DE MEDIDAS REPETIDAS
# Instala si falta:
# install.packages(c("tidyverse","afex","emmeans"))

library(tidyverse)
library(afex)     # aov_ez
install.packages("emmeans")
library(emmeans)  # post-hoc

# 1) Cargar datos
df <- readr::read_csv("MexicanDiet_SyntheticData.csv")

# 2) Asegurar que Cite sea factor ordenado (Cite0 < Cite1 < ... )
df <- df %>%
  mutate(
    Cite = factor(Cite, levels = paste0("Cite", sort(unique(readr::parse_number(Cite))))),
    PatientID = factor(PatientID)
  )

# 3) Lista de biomarcadores a probar (puedes editar)
biomarkers <- c("TG","Insulin","Cholesterol","Glucose","HbA1c","HOMA_IR",
                "HDL","LDL","ALT","AST","CRP")

# 4) Función para ANOVA RM por biomarcador, manteniendo solo sujetos completos
run_rm_anova <- function(bio){
  levs <- levels(df$Cite)
  k <- length(levs)
  
  dat <- df %>%
    select(PatientID, Cite, all_of(bio)) %>%
    filter(!is.na(.data[[bio]])) %>%
    group_by(PatientID) %>%
    # conservar sujetos con todas las citas (balanceado)
    filter(n_distinct(Cite) == k) %>%
    ungroup()
  
  if(n_distinct(dat$PatientID) < 2){
    message("Muy pocos sujetos completos para ", bio)
    return(NULL)
  }
  
  # ANOVA RM (Type III), reporta Mauchly y correcciones GG/HF
  aov_afex <- afex::aov_ez(
    id = "PatientID",
    dv = bio,
    within = "Cite",
    data = dat,
    type = 3,
    anova_table = list(correction = "GG", es = "ges") # generalized eta^2
  )
  
  print(paste0("=== ", bio, " ==="))
  print(aov_afex$anova_table)   # incluye Mauchly y GG/HF si aplica
  # Post-hoc (comparaciones por pares entre citas) con ajuste Bonferroni
  ph <- emmeans(aov_afex, ~ Cite)
  print(pairs(ph, adjust = "bonferroni"))
  
  invisible(list(model = aov_afex, posthoc = ph, data_used = dat))
}

# 5) Correr en todos los biomarcadores
results <- lapply(biomarkers, run_rm_anova)
names(results) <- biomarkers
print(names)



stars <- function(p){
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    p < 0.1   ~ ".",
    TRUE ~ ""
  )
}

anova_summary <- map_df(names(results), function(bio){
  at <- results[[bio]]$model$anova_table
  row <- at["Cite", , drop = FALSE]
  tibble(
    biomarker = bio,
    num_df = as.numeric(row$`num Df`),
    den_df = as.numeric(row$`den Df`),
    MSE    = as.numeric(row$MSE),
    F      = as.numeric(row$F),
    ges    = as.numeric(row$ges),
    p      = as.numeric(row$`Pr(>F)`),
    sig    = stars(as.numeric(row$`Pr(>F)`))
  )
}) %>% arrange(p)

anova_summary
# Si quieres imprimir con menos decimales:
anova_summary %>% mutate(across(c(MSE,F,ges,p), ~signif(.x,3)))

posthoc_table <- function(bio, adjust = "bonferroni"){
  stopifnot(bio %in% names(results))
  cmp <- pairs(results[[bio]]$posthoc, adjust = adjust) %>% as.data.frame()
  # cmp$contrast es "CiteX - CiteY"
  cmp %>%
    separate(contrast, into = c("A","B"), sep = " - ", remove = FALSE) %>%
    select(A, B, estimate, SE, df, t.ratio, p.value) %>%
    mutate(biomarker = bio)
}

# Ejemplo: heatmap para TG
ph_TG <- posthoc_table("TG", adjust = "bonferroni")

ggplot(ph_TG, aes(x = A, y = B, fill = -log10(p.value))) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(p.value < 0.001, "***",
                               ifelse(p.value < 0.01, "**",
                                      ifelse(p.value < 0.05, "*",""))))) +
  scale_fill_gradient(name = "-log10(p Bonf.)") +
  labs(title = "TG – Comparaciones por pares (Bonferroni)",
       x = "Nivel Cite", y = "Nivel Cite") +
  theme_minimal()

# TIP: repite con "Insulin", "HOMA_IR", etc.

mean_se_by_cite <- function(bio){
  d <- results[[bio]]$data_used
  d %>%
    group_by(Cite) %>%
    summarise(
      mean = mean(.data[[bio]], na.rm = TRUE),
      sd   = sd(.data[[bio]], na.rm = TRUE),
      n    = n(),
      se   = sd / sqrt(n),
      .groups = "drop"
    ) %>%
    mutate(biomarker = bio)
}

plot_biomarker <- function(bio){
  ms <- mean_se_by_cite(bio)
  ggplot(ms, aes(x = Cite, y = mean, group = 1)) +
    geom_line() +
    geom_point(size = 2) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.15) +
    labs(title = paste0(bio, ": media ± EE por cita"),
         y = bio, x = "Cita (Cite)") +
    theme_minimal()
}

# Ejemplos:
plot_biomarker("TG")
plot_biomarker("Insulin")
plot_biomarker("HOMA_IR")
plot_biomarker("Cholesterol")


#3 dos parametros significativos (TGC, INSULINA)
# install.packages(c("tidyverse","survival","survminer"))
library(tidyverse)
library(survival)
install.packages("survminer")
library(survminer)

df <- readr::read_csv("MexicanDiet_SyntheticData.csv") %>%
  mutate(
    PatientID = factor(PatientID),
    Cite = factor(Cite, levels = paste0("Cite", sort(unique(readr::parse_number(Cite)))))
  )

# Umbrales (ajusta si tu profesor pide otros)
TG_thr <- 150         # mg/dL
Insulin_thr <- 10     # µU/mL

# Función genérica para construir dataset de supervivencia (tiempo a normalizar)
prep_time_to_normal <- function(data, biomarker, threshold, direction = "lower"){
  # direction: "lower" si normal = valor < threshold; "higher" si normal = valor >= threshold
  stopifnot(direction %in% c("lower","higher"))
  cond <- if (direction == "lower") {
    function(x) x < threshold
  } else {
    function(x) x >= threshold
  }
  
  data %>%
    arrange(PatientID, Day_followup) %>%
    group_by(PatientID) %>%
    summarise(
      time_to_norm = if(any(cond(.data[[biomarker]]), na.rm = TRUE))
        min(Day_followup[cond(.data[[biomarker]])], na.rm = TRUE)
      else
        max(Day_followup, na.rm = TRUE),
      event = as.integer(any(cond(.data[[biomarker]]), na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    mutate(biomarker = biomarker)
}

# Construir datasets de supervivencia para TG e Insulina
surv_TG  <- prep_time_to_normal(df, "TG", TG_thr, direction = "lower")
surv_INS <- prep_time_to_normal(df, "Insulin", Insulin_thr, direction = "lower")

km_summary <- function(surv_df){
  fit <- survfit(Surv(time_to_norm, event) ~ 1, data = surv_df)
  out <- summary(fit)$table
  tibble(
    n         = as.numeric(out["n"]),
    events    = as.numeric(out["events"]),
    median    = as.numeric(out["median"]),
    lcl       = as.numeric(out["0.95LCL"]),
    ucl       = as.numeric(out["0.95UCL"])
  )
}

km_TG  <- km_summary(surv_TG)  %>% mutate(biomarker = "TG")
km_INS <- km_summary(surv_INS) %>% mutate(biomarker = "Insulin")

bind_rows(km_TG, km_INS) %>%
  select(biomarker, n, events, median, lcl, ucl) %>%
  arrange(biomarker)

# TG
fit_TG <- survfit(Surv(time_to_norm, event) ~ 1, data = surv_TG)
g1 <- ggsurvplot(
  fit_TG, data = surv_TG,
  conf.int = TRUE,
  xlab = "Días desde baseline",
  ylab = "Probabilidad de NO haber normalizado (S(t))",
  title = paste0("Tiempo a normalización de TG (umbral <", TG_thr, " mg/dL)"),
  risk.table = TRUE
)
print(g1)

# Insulina
fit_INS <- survfit(Surv(time_to_norm, event) ~ 1, data = surv_INS)
g2 <- ggsurvplot(
  fit_INS, data = surv_INS,
  conf.int = TRUE,
  xlab = "Días desde baseline",
  ylab = "Probabilidad de NO haber normalizado (S(t))",
  title = paste0("Tiempo a normalización de Insulina (umbral <", Insulin_thr, " µU/mL)"),
  risk.table = TRUE
)
print(g2)

# TG
by_pt_TG <- surv_TG %>%
  mutate(
    normalized = ifelse(event == 1, "Sí", "No (censurado)"),
    note = ifelse(event == 1,
                  paste("Normaliza en día", time_to_norm),
                  paste("No normaliza; censurado en día", time_to_norm))
  )
# Insulina
by_pt_INS <- surv_INS %>%
  mutate(
    normalized = ifelse(event == 1, "Sí", "No (censurado)"),
    note = ifelse(event == 1,
                  paste("Normaliza en día", time_to_norm),
                  paste("No normaliza; censurado en día", time_to_norm))
  )

# Muestra rápida en consola
head(by_pt_TG)
head(by_pt_INS)

# (Opcional) Exporta CSV para tu informe
readr::write_csv(by_pt_TG,  "tiempo_normalizacion_TG_por_paciente.csv")
readr::write_csv(by_pt_INS, "tiempo_normalizacion_Insulina_por_paciente.csv")

# Elige biomarcador
target <- "TG"
thr    <- TG_thr

# Dataset supervivencia (ya lo tenemos como surv_TG). Tómalo genérico:
surv_df <- if (target == "TG") surv_TG else surv_INS

# Covariables de baseline (Cite0)
base <- df %>%
  filter(Cite == "Cite0") %>%
  select(PatientID, BMI, Gender, SmokingStatus, PhysicalActivity,
         MaizeIntake, SugaryBeverages, LegumeIntake, FastFoodFrequency,
         FruitVegetableIntake, AlcoholIntake,
         bio_baseline = all_of(target)) %>%
  mutate(
    Gender = factor(Gender),
    SmokingStatus = factor(SmokingStatus),
    PhysicalActivity = factor(PhysicalActivity)
  )

cox_df <- surv_df %>% left_join(base, by = "PatientID")

# Modelo de Cox
cox_fit <- coxph(Surv(time_to_norm, event) ~
                   bio_baseline + BMI + Gender + SmokingStatus + PhysicalActivity +
                   MaizeIntake + SugaryBeverages + LegumeIntake +
                   FastFoodFrequency + FruitVegetableIntake + AlcoholIntake,
                 data = cox_df)
summary(cox_fit)

# Proporcionalidad (asunción de PH)
cox.zph(cox_fit)


#EJERCICIO 4
# Paquetes
# install.packages(c("tidyverse","survival","survminer"))
library(tidyverse)
library(survival)
library(survminer)

# 1) Datos y umbral
TG_thr <- 150

df <- readr::read_csv("MexicanDiet_SyntheticData.csv") %>%
  mutate(
    PatientID = factor(PatientID),
    Cite = factor(Cite, levels = paste0("Cite", sort(unique(readr::parse_number(Cite)))))
  )

# 2) Dataset de supervivencia para TG
surv_TG <- df %>%
  arrange(PatientID, Day_followup) %>%
  group_by(PatientID) %>%
  summarise(
    time_to_norm = if(any(TG < TG_thr, na.rm = TRUE))
      min(Day_followup[TG < TG_thr], na.rm = TRUE)
    else
      max(Day_followup, na.rm = TRUE),
    event = as.integer(any(TG < TG_thr, na.rm = TRUE)),
    .groups = "drop"
  )

# 3) Covariables de baseline
baseline <- df %>%
  filter(Cite == "Cite0") %>%
  select(PatientID, TG, BMI, Gender, SmokingStatus, PhysicalActivity,
         MaizeIntake, SugaryBeverages, LegumeIntake,
         FastFoodFrequency, FruitVegetableIntake, AlcoholIntake) %>%
  rename(TG_baseline = TG) %>%
  mutate(
    Gender = factor(Gender),
    SmokingStatus = factor(SmokingStatus),
    PhysicalActivity = factor(PhysicalActivity)
  )

# 4) Merge supervivencia + baseline
cox_df <- surv_TG %>% left_join(baseline, by = "PatientID")

# 5) Modelo de Cox
cox_fit <- coxph(Surv(time_to_norm, event) ~
                   TG_baseline + BMI + Gender + SmokingStatus + PhysicalActivity +
                   MaizeIntake + SugaryBeverages + LegumeIntake +
                   FastFoodFrequency + FruitVegetableIntake + AlcoholIntake,
                 data = cox_df)

summary(cox_fit)

# 6) Revisar asunción de proporcionalidad
cox.zph(cox_fit)

# 7) Gráfica de supervivencia estratificada (ej. por sexo)
fit_gender <- survfit(Surv(time_to_norm, event) ~ Gender, data = cox_df)
ggsurvplot(fit_gender, data = cox_df,
           conf.int = TRUE,
           risk.table = TRUE,
           title = "Tiempo a normalización de TG por sexo",
           xlab = "Días", ylab = "Probabilidad de NO normalizar")

