# Longitudinal Biomedical Data Analysis in R 📈⏳

A comprehensive analytical framework for the study of clinical biomarkers over time, featuring data cleaning, longitudinal statistical testing, and automated reporting for cohort studies.

## Project Overview
This repository provides a robust pipeline for analyzing longitudinal health data (e.g., the GENOMEX cohort). It tracks metabolic markers (Glucose, Lipids, Insulin) across multiple clinical visits (Cite0 to Cite5), identifying significant changes and trends through rigorous statistical methods.

## Key Features
- **Automated Clinical Reporting:**
    - Generation of professional Table 1 for baseline characteristics.
    - Export-ready tables using `arsenal` and `flextable` (formatted for Microsoft Word).
- **Longitudinal Statistical Pipeline:**
    - Normality assessment across all time points (Shapiro-Wilk and Lilliefors).
    - Non-parametric testing for paired samples (Friedman test & Paired Wilcoxon).
    - Multi-comparison p-value adjustment (Benjamini-Hochberg).
- **High-Impact Visualization:**
    - Longitudinal boxplots showing biomarker evolution across visits.
    - Automated significance brackets and p-value annotation using `ggpubr` and `rstatix`.
    - High-resolution output (TIFF/PNG) ready for publication.

## Directory Structure
- `Oficial_Workflow_Longitudinal.R`: Main analytical pipeline for table generation and visualization.
- `AnalisisNormalidad_genomex.R`: Detailed normality testing per visit and biomarker.
- `MexicanDiet_SyntheticData.csv`: Synthetic dataset representing nutritional and clinical follow-up data.

## Requirements
- **R** (Version 4.0+)
- Key Libraries: `tidyverse`, `ggpubr`, `arsenal`, `flextable`, `rstatix`, `nortest`.

## Usage
1. Load the `MexicanDiet_SyntheticData.csv` file.
2. Run the main workflow script to generate the baseline table (`Table1_Longitudinal.docx`).
3. Execute the longitudinal scripts to visualize biomarker trends and calculate p-values across visits.

## Author
- **Leal-Mercado L.**
- *Bioinformatics and Clinical Data Analyst*

---
*Note: This project demonstrates the integration of epidemiological monitoring and biostatistical analysis for modern biomedical cohorts.*
