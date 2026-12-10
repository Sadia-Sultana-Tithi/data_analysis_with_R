# Data Analysis with R: Diabetes Risk Factors

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![RStudio](https://img.shields.io/badge/RStudio-project-75AADB?logo=rstudioide&logoColor=white)
![R Markdown](https://img.shields.io/badge/R%20Markdown-report-blue)

An end-to-end statistical analysis of the **Diabetes Prediction Dataset** (100,000 patient records), written in **R Markdown**.
The project covers the whole workflow: data cleaning, descriptive statistics, visualisation, hypothesis testing, regression,
machine learning and unsupervised learning.

**Read the report:** [`diabetes_analysis.md`](diabetes_analysis.md) renders directly on GitHub. Download
[`diabetes_analysis.html`](diabetes_analysis.html) for the interactive version with a floating table of contents and
foldable code.

## Dataset

| Variable | Description |
|---|---|
| `gender` | Female / Male / Other |
| `age` | Age in years |
| `hypertension`, `heart_disease` | 0 = no, 1 = yes |
| `smoking_history` | never, former, current, not current, ever, No Info |
| `bmi` | Body-mass index (kg/m²) |
| `HbA1c_level` | Glycated haemoglobin (%) |
| `blood_glucose_level` | Blood glucose (mg/dL) |
| `diabetes` | **Outcome**: 0 = no, 1 = yes |

## What the analysis covers

| Area | Techniques and R packages |
|---|---|
| **Data preparation** | `readr`, `dplyr`, `forcats`: duplicate removal, recoding, WHO/ADA clinical categories |
| **Descriptive statistics** | `skimr`, `psych::describe`, a "Table 1" by diabetes status (`kableExtra`) |
| **Visualisation** | `ggplot2`, `patchwork`, `ggridges`, `ggpubr`, `corrplot`, `GGally::ggpairs`, `vcd::mosaic`: histograms, ridgelines, violins, prevalence charts with CIs, heat maps, scatter plots with GAM smoothers |
| **Hypothesis testing** | Shapiro-Wilk + Q-Q plots, Welch t-test, Wilcoxon, χ², Fisher's exact test, ANOVA, Levene, Kruskal-Wallis, Dunn post-hoc (`rstatix`), effect sizes (`effectsize`: Cohen's d, Cramér's V, η²), Pearson and Spearman correlation tests |
| **Linear regression** | `lm`, `broom`, `car::vif`, diagnostic plots |
| **Logistic regression** | odds ratios + forest plot, likelihood-ratio tests, interaction term (age × BMI), `MASS::stepAIC` |
| **Machine learning** | `caret` stratified split, logistic regression, decision tree (`rpart`, cost-complexity pruning), random forest, LASSO (`glmnet`); ROC/AUC with CIs (`pROC`), Youden threshold, confusion matrices, variable importance |
| **Unsupervised learning** | PCA (`prcomp`, `factoextra` biplot), k-means with elbow and silhouette methods, cluster profiles |

## Key findings

- After removing **3,854 duplicate rows**, the analysis set has 96,128 patients, of whom **8.8 % are diabetic**.
- Diabetes risk rises steeply with **age** and **BMI**. **Hypertension** and **heart disease** each roughly double the adjusted odds.
- The diagnosis tracks the lab values closely. **Every** patient with HbA1c > 6.6 % or glucose > 200 mg/dL is diabetic, so models
  that use these values reach AUC ≈ 0.96.
- A **screening model without lab tests** (age, BMI, sex, smoking, comorbidities) still reaches AUC ≈ 0.83.
- With about 96,000 records almost everything is "significant". Effect sizes separate what matters from what does not.

| | |
|---|---|
| ![Prevalence](figures/prevalence-1.png) | ![ROC](figures/roc-1.png) |
| ![Odds ratios](figures/forest-1.png) | ![PCA](figures/pca-1.png) |

## Repository structure

```
data_analysis_with_R/
├── diabetes_analysis.Rmd          # source: all code and text
├── diabetes_analysis.md           # rendered report (GitHub view)
├── diabetes_analysis.html         # rendered report (interactive)
├── figures/                       # plots produced by the report
├── diabetes_prediction_dataset.csv
├── install_packages.R             # installs every required package
└── data_analysis_with_R.Rproj     # RStudio project
```

## How to reproduce

1. Open `data_analysis_with_R.Rproj` in **RStudio**.
2. Run `source("install_packages.R")` once.
3. Open `diabetes_analysis.Rmd` and click **Knit**, or run:
   ```r
   rmarkdown::render("diabetes_analysis.Rmd", output_format = "all")
   ```
   A full render takes a few minutes, mostly for the random forest and k-means.

## Author

**Sadia Sultana**
