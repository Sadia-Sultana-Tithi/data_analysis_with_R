Diabetes Risk Factors: A Complete Statistical and Machine-Learning
Analysis in R
================
Sadia Sultana Tithi
10 December 2026

- [1. Introduction](#1-introduction)
- [2. Data import and preparation](#2-data-import-and-preparation)
  - [2.1 Data quality checks](#21-data-quality-checks)
- [3. Descriptive statistics](#3-descriptive-statistics)
  - [3.1 Table 1: patient characteristics by diabetes
    status](#31-table-1-patient-characteristics-by-diabetes-status)
- [4. Exploratory visualisation](#4-exploratory-visualisation)
  - [4.1 Outcome and univariate
    distributions](#41-outcome-and-univariate-distributions)
  - [4.2 Diabetes prevalence across
    groups](#42-diabetes-prevalence-across-groups)
  - [4.3 Clinical thresholds](#43-clinical-thresholds)
  - [4.4 Relationships between numeric
    variables](#44-relationships-between-numeric-variables)
- [5. Statistical inference](#5-statistical-inference)
  - [5.1 Normality](#51-normality)
  - [5.2 Comparing diabetic and non-diabetic
    patients](#52-comparing-diabetic-and-non-diabetic-patients)
  - [5.3 Associations between categorical
    variables](#53-associations-between-categorical-variables)
  - [5.4 More than two groups: BMI across smoking
    history](#54-more-than-two-groups-bmi-across-smoking-history)
  - [5.5 Correlation tests](#55-correlation-tests)
- [6. Regression modelling](#6-regression-modelling)
  - [6.1 Multiple linear regression: what explains
    HbA1c?](#61-multiple-linear-regression-what-explains-hba1c)
  - [6.2 Logistic regression: risk factors for
    diabetes](#62-logistic-regression-risk-factors-for-diabetes)
- [7. Machine learning](#7-machine-learning)
- [8. Unsupervised learning](#8-unsupervised-learning)
  - [8.1 Principal component analysis](#81-principal-component-analysis)
  - [8.2 k-means clustering](#82-k-means-clustering)
- [9. Conclusions](#9-conclusions)

# 1. Introduction

This report analyses the **Diabetes Prediction Dataset**: 100,000
patient records with demographic and clinical variables plus a diabetes
diagnosis. It uses the main analysis tools available in R / RStudio:

| Part                   | Methods                                                                                                                               |
|------------------------|---------------------------------------------------------------------------------------------------------------------------------------|
| Data preparation       | import, cleaning, recoding, clinical categories, duplicate and missing-data checks                                                    |
| Descriptive statistics | summary tables, distribution shape, grouped summaries                                                                                 |
| Visualisation          | histograms, density and ridgeline plots, box/violin plots, bar and mosaic plots, scatter plots, correlation matrix, pairs plot        |
| Inferential statistics | normality checks, t-test / Wilcoxon, χ² and Fisher tests, ANOVA / Kruskal-Wallis with post-hoc tests, effect sizes, correlation tests |
| Regression             | multiple linear regression with diagnostics; logistic regression with odds ratios, interaction, stepwise AIC and ROC                  |
| Machine learning       | train/test split, decision tree, random forest, LASSO; ROC comparison and variable importance                                         |
| Unsupervised learning  | principal component analysis (PCA), k-means clustering                                                                                |

**Variables.**

| Variable              | Description                                                       |
|-----------------------|-------------------------------------------------------------------|
| `gender`              | Female / Male / Other                                             |
| `age`                 | Age in years (0.08–80)                                            |
| `hypertension`        | 1 = has hypertension                                              |
| `heart_disease`       | 1 = has heart disease                                             |
| `smoking_history`     | never, former, current, not current, ever, No Info                |
| `bmi`                 | Body-mass index (kg/m²)                                           |
| `HbA1c_level`         | Glycated haemoglobin (%), average blood sugar over about 3 months |
| `blood_glucose_level` | Blood glucose (mg/dL) at measurement                              |
| `diabetes`            | **Outcome**, 1 = diabetic                                         |

``` r
library(tidyverse)     # dplyr, ggplot2, tidyr, readr, forcats, purrr
library(knitr)
library(kableExtra)
library(skimr)
library(psych)
library(scales)
library(patchwork)
library(ggridges)
library(ggpubr)
library(corrplot)
library(GGally)
library(vcd)
library(rstatix)
library(effectsize)
library(broom)
library(car)
library(MASS, exclude = "select")
library(pROC)
library(caret)
library(rpart)
library(randomForest)
library(glmnet)
library(cluster)
library(factoextra)

# A consistent palette and theme for every plot
pal2 <- c("No diabetes" = "#257de0", "Diabetes" = "#f47230")
theme_set(theme_minimal(base_size = 12) +
          theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
                legend.position = "top"))
```

# 2. Data import and preparation

``` r
raw <- read_csv("diabetes_prediction_dataset.csv", show_col_types = FALSE)
dim(raw)
```

    ## [1] 100000      9

``` r
glimpse(raw)
```

    ## Rows: 100,000
    ## Columns: 9
    ## $ gender              <chr> "Female", "Female", "Male", "Female", "Male", "Female", "Female", "Female", "Mal~
    ## $ age                 <dbl> 80, 54, 28, 36, 76, 20, 44, 79, 42, 32, 53, 54, 78, 67, 76, 78, 15, 42, 42, 37, ~
    ## $ hypertension        <dbl> 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,~
    ## $ heart_disease       <dbl> 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1,~
    ## $ smoking_history     <chr> "never", "No Info", "never", "current", "current", "never", "never", "No Info", ~
    ## $ bmi                 <dbl> 25.19, 27.32, 27.32, 23.45, 20.14, 27.32, 19.31, 23.86, 33.64, 27.32, 27.32, 54.~
    ## $ HbA1c_level         <dbl> 6.6, 6.6, 5.7, 5.0, 4.8, 6.6, 6.5, 5.7, 4.8, 5.0, 6.1, 6.0, 5.0, 5.8, 5.0, 6.6, ~
    ## $ blood_glucose_level <dbl> 140, 80, 158, 155, 155, 85, 200, 85, 145, 100, 85, 100, 130, 200, 160, 126, 200,~
    ## $ diabetes            <dbl> 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1,~

## 2.1 Data quality checks

``` r
tibble(check = c("Missing values (all columns)", "Exact duplicate rows", "Gender = 'Other'",
                 "Smoking history = 'No Info'", "Age < 1 year"),
       count = c(sum(is.na(raw)), sum(duplicated(raw)), sum(raw$gender == "Other"),
                 sum(raw$smoking_history == "No Info"), sum(raw$age < 1))) %>%
  mutate(percent = percent(count / nrow(raw), accuracy = 0.01)) %>%
  kable(caption = "Data quality summary") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Data quality summary
</caption>
<thead>
<tr>
<th style="text-align:left;">
check
</th>
<th style="text-align:right;">
count
</th>
<th style="text-align:left;">
percent
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
Missing values (all columns)
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:left;">
0.00%
</td>
</tr>
<tr>
<td style="text-align:left;">
Exact duplicate rows
</td>
<td style="text-align:right;">
3854
</td>
<td style="text-align:left;">
3.85%
</td>
</tr>
<tr>
<td style="text-align:left;">
Gender = ‘Other’
</td>
<td style="text-align:right;">
18
</td>
<td style="text-align:left;">
0.02%
</td>
</tr>
<tr>
<td style="text-align:left;">
Smoking history = ‘No Info’
</td>
<td style="text-align:right;">
35816
</td>
<td style="text-align:left;">
35.82%
</td>
</tr>
<tr>
<td style="text-align:left;">
Age \< 1 year
</td>
<td style="text-align:right;">
911
</td>
<td style="text-align:left;">
0.91%
</td>
</tr>
</tbody>
</table>

There are **no missing values**, but there are **3,854 exact duplicate
rows**. We remove them, because repeated records would make tests look
more precise than they are and would leak between train and test sets.
The 18 records with `gender = "Other"` are too few to analyse as a
group, so they are excluded. *No Info* in smoking history is kept as its
own category: it is common (about a third of records) and not missing at
random.

``` r
df <- raw %>%
  distinct() %>%
  filter(gender != "Other") %>%
  mutate(
    gender          = factor(gender),
    hypertension    = factor(hypertension, levels = 0:1, labels = c("No", "Yes")),
    heart_disease   = factor(heart_disease, levels = 0:1, labels = c("No", "Yes")),
    smoking_history = fct_collapse(smoking_history,
                                   "Never" = "never", "Current" = "current",
                                   "Former" = c("former", "not current", "ever"),
                                   "No info" = "No Info") %>%
                      fct_relevel("Never", "Former", "Current", "No info"),
    diabetes        = factor(diabetes, levels = 0:1, labels = c("No diabetes", "Diabetes")),
    # clinical categories
    age_group   = cut(age, c(0, 18, 30, 45, 60, 81), right = FALSE,
                      labels = c("<18", "18-29", "30-44", "45-59", "60+")),
    bmi_cat     = cut(bmi, c(0, 18.5, 25, 30, Inf), right = FALSE,
                      labels = c("Underweight", "Normal", "Overweight", "Obese")),
    hba1c_cat   = cut(HbA1c_level, c(0, 5.7, 6.5, Inf), right = FALSE,
                      labels = c("Normal (<5.7)", "Prediabetes (5.7-6.4)", "Diabetic range (>=6.5)")),
    glucose_cat = cut(blood_glucose_level, c(0, 140, 200, Inf), right = FALSE,
                      labels = c("<140", "140-199", ">=200"))
  )
cat("Analysis dataset:", format(nrow(df), big.mark = ","), "rows,", ncol(df), "columns\n")
```

    ## Analysis dataset: 96,128 rows, 13 columns

# 3. Descriptive statistics

``` r
skim_without_charts(df %>% select(age, bmi, HbA1c_level, blood_glucose_level, gender, hypertension,
                                  heart_disease, smoking_history, diabetes))
```

|                                                  |         |
|:-------------------------------------------------|:--------|
| Name                                             | %\>%(…) |
| Number of rows                                   | 96128   |
| Number of columns                                | 9       |
| \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_   |         |
| Column type frequency:                           |         |
| factor                                           | 5       |
| numeric                                          | 4       |
| \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_ |         |
| Group variables                                  | None    |

Data summary

**Variable type: factor**

| skim_variable   | n_missing | complete_rate | ordered | n_unique | top_counts                                    |
|:----------------|----------:|--------------:|:--------|---------:|:----------------------------------------------|
| gender          |         0 |             1 | FALSE   |        2 | Fem: 56161, Mal: 39967                        |
| hypertension    |         0 |             1 | FALSE   |        2 | No: 88667, Yes: 7461                          |
| heart_disease   |         0 |             1 | FALSE   |        2 | No: 92205, Yes: 3923                          |
| smoking_history |         0 |             1 | FALSE   |        4 | Nev: 34395, No : 32881, For: 19655, Cur: 9197 |
| diabetes        |         0 |             1 | FALSE   |        2 | No : 87646, Dia: 8482                         |

**Variable type: numeric**

| skim_variable       | n_missing | complete_rate |   mean |    sd |    p0 |   p25 |    p50 |    p75 |   p100 |
|:--------------------|----------:|--------------:|-------:|------:|------:|------:|-------:|-------:|-------:|
| age                 |         0 |             1 |  41.80 | 22.46 |  0.08 |  24.0 |  43.00 |  59.00 |  80.00 |
| bmi                 |         0 |             1 |  27.32 |  6.77 | 10.01 |  23.4 |  27.32 |  29.86 |  95.69 |
| HbA1c_level         |         0 |             1 |   5.53 |  1.07 |  3.50 |   4.8 |   5.80 |   6.20 |   9.00 |
| blood_glucose_level |         0 |             1 | 138.22 | 40.91 | 80.00 | 100.0 | 140.00 | 159.00 | 300.00 |

``` r
df %>% select(age, bmi, HbA1c_level, blood_glucose_level) %>%
  psych::describe() %>% as.data.frame() %>%
  select(n, mean, sd, median, min, max, skew, kurtosis) %>%
  round(2) %>% kable(caption = "Distribution of numeric variables") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Distribution of numeric variables
</caption>
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:right;">
n
</th>
<th style="text-align:right;">
mean
</th>
<th style="text-align:right;">
sd
</th>
<th style="text-align:right;">
median
</th>
<th style="text-align:right;">
min
</th>
<th style="text-align:right;">
max
</th>
<th style="text-align:right;">
skew
</th>
<th style="text-align:right;">
kurtosis
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
age
</td>
<td style="text-align:right;">
96128
</td>
<td style="text-align:right;">
41.80
</td>
<td style="text-align:right;">
22.46
</td>
<td style="text-align:right;">
43.00
</td>
<td style="text-align:right;">
0.08
</td>
<td style="text-align:right;">
80.00
</td>
<td style="text-align:right;">
-0.06
</td>
<td style="text-align:right;">
-1.00
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi
</td>
<td style="text-align:right;">
96128
</td>
<td style="text-align:right;">
27.32
</td>
<td style="text-align:right;">
6.77
</td>
<td style="text-align:right;">
27.32
</td>
<td style="text-align:right;">
10.01
</td>
<td style="text-align:right;">
95.69
</td>
<td style="text-align:right;">
1.02
</td>
<td style="text-align:right;">
3.27
</td>
</tr>
<tr>
<td style="text-align:left;">
HbA1c_level
</td>
<td style="text-align:right;">
96128
</td>
<td style="text-align:right;">
5.53
</td>
<td style="text-align:right;">
1.07
</td>
<td style="text-align:right;">
5.80
</td>
<td style="text-align:right;">
3.50
</td>
<td style="text-align:right;">
9.00
</td>
<td style="text-align:right;">
-0.05
</td>
<td style="text-align:right;">
0.24
</td>
</tr>
<tr>
<td style="text-align:left;">
blood_glucose_level
</td>
<td style="text-align:right;">
96128
</td>
<td style="text-align:right;">
138.22
</td>
<td style="text-align:right;">
40.91
</td>
<td style="text-align:right;">
140.00
</td>
<td style="text-align:right;">
80.00
</td>
<td style="text-align:right;">
300.00
</td>
<td style="text-align:right;">
0.84
</td>
<td style="text-align:right;">
1.76
</td>
</tr>
</tbody>
</table>

## 3.1 Table 1: patient characteristics by diabetes status

``` r
num_summary <- df %>%
  pivot_longer(c(age, bmi, HbA1c_level, blood_glucose_level)) %>%
  group_by(name, diabetes) %>%
  summarise(v = sprintf("%.1f (%.1f)", mean(value), sd(value))) %>%
  pivot_wider(names_from = diabetes, values_from = v) %>%
  mutate(name = paste0(name, ", mean (SD)"))

cat_summary <- df %>%
  select(diabetes, gender, hypertension, heart_disease, smoking_history, bmi_cat) %>%
  pivot_longer(-diabetes) %>%
  count(name, value, diabetes) %>%
  group_by(name, diabetes) %>% mutate(p = n / sum(n)) %>% ungroup() %>%
  mutate(v = sprintf("%s (%.1f%%)", format(n, big.mark = ","), 100 * p)) %>%
  select(-n, -p) %>%
  pivot_wider(names_from = diabetes, values_from = v) %>%
  mutate(name = paste0(name, ": ", value)) %>% select(-value)

bind_rows(num_summary, cat_summary) %>%
  rename(Characteristic = name) %>%
  kable(caption = sprintf("Patient characteristics (n = %s; diabetes prevalence = %.1f%%)",
                          format(nrow(df), big.mark = ","), 100 * mean(df$diabetes == "Diabetes"))) %>%
  kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Patient characteristics (n = 96,128; diabetes prevalence = 8.8%)
</caption>
<thead>
<tr>
<th style="text-align:left;">
Characteristic
</th>
<th style="text-align:left;">
No diabetes
</th>
<th style="text-align:left;">
Diabetes
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
HbA1c_level, mean (SD)
</td>
<td style="text-align:left;">
5.4 (1.0)
</td>
<td style="text-align:left;">
6.9 (1.1)
</td>
</tr>
<tr>
<td style="text-align:left;">
age, mean (SD)
</td>
<td style="text-align:left;">
39.9 (22.2)
</td>
<td style="text-align:left;">
60.9 (14.5)
</td>
</tr>
<tr>
<td style="text-align:left;">
blood_glucose_level, mean (SD)
</td>
<td style="text-align:left;">
132.8 (34.2)
</td>
<td style="text-align:left;">
194.0 (58.6)
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi, mean (SD)
</td>
<td style="text-align:left;">
26.9 (6.5)
</td>
<td style="text-align:left;">
32.0 (7.6)
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi_cat: Underweight
</td>
<td style="text-align:left;">
8,425 (9.6%)
</td>
<td style="text-align:left;">
64 (0.8%)
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi_cat: Normal
</td>
<td style="text-align:left;">
21,342 (24.4%)
</td>
<td style="text-align:left;">
863 (10.2%)
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi_cat: Overweight
</td>
<td style="text-align:left;">
38,587 (44.0%)
</td>
<td style="text-align:left;">
3,323 (39.2%)
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi_cat: Obese
</td>
<td style="text-align:left;">
19,292 (22.0%)
</td>
<td style="text-align:left;">
4,232 (49.9%)
</td>
</tr>
<tr>
<td style="text-align:left;">
gender: Female
</td>
<td style="text-align:left;">
51,714 (59.0%)
</td>
<td style="text-align:left;">
4,447 (52.4%)
</td>
</tr>
<tr>
<td style="text-align:left;">
gender: Male
</td>
<td style="text-align:left;">
35,932 (41.0%)
</td>
<td style="text-align:left;">
4,035 (47.6%)
</td>
</tr>
<tr>
<td style="text-align:left;">
heart_disease: No
</td>
<td style="text-align:left;">
84,990 (97.0%)
</td>
<td style="text-align:left;">
7,215 (85.1%)
</td>
</tr>
<tr>
<td style="text-align:left;">
heart_disease: Yes
</td>
<td style="text-align:left;">
2,656 (3.0%)
</td>
<td style="text-align:left;">
1,267 (14.9%)
</td>
</tr>
<tr>
<td style="text-align:left;">
hypertension: No
</td>
<td style="text-align:left;">
82,271 (93.9%)
</td>
<td style="text-align:left;">
6,396 (75.4%)
</td>
</tr>
<tr>
<td style="text-align:left;">
hypertension: Yes
</td>
<td style="text-align:left;">
5,375 (6.1%)
</td>
<td style="text-align:left;">
2,086 (24.6%)
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_history: Never
</td>
<td style="text-align:left;">
31,058 (35.4%)
</td>
<td style="text-align:left;">
3,337 (39.3%)
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_history: Former
</td>
<td style="text-align:left;">
16,903 (19.3%)
</td>
<td style="text-align:left;">
2,752 (32.4%)
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_history: Current
</td>
<td style="text-align:left;">
8,249 (9.4%)
</td>
<td style="text-align:left;">
948 (11.2%)
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_history: No info
</td>
<td style="text-align:left;">
31,436 (35.9%)
</td>
<td style="text-align:left;">
1,445 (17.0%)
</td>
</tr>
</tbody>
</table>

# 4. Exploratory visualisation

## 4.1 Outcome and univariate distributions

``` r
df %>% count(diabetes) %>% mutate(p = n / sum(n)) %>%
  ggplot(aes(diabetes, n, fill = diabetes)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%s (%.1f%%)", comma(n), 100 * p)), vjust = -0.4) +
  scale_fill_manual(values = pal2) + scale_y_continuous(labels = comma, expand = expansion(c(0, 0.12))) +
  labs(title = "Diabetes is the minority class", x = NULL, y = "patients")
```

<img src="figures/outcome-1.png" style="display: block; margin: auto;" />

``` r
num_vars <- c("age", "bmi", "HbA1c_level", "blood_glucose_level")
plots <- map(num_vars, ~ ggplot(df, aes(.data[[.x]], fill = diabetes)) +
               geom_histogram(bins = 40, position = "identity", alpha = 0.65) +
               scale_fill_manual(values = pal2) + scale_y_continuous(labels = comma) +
               labs(x = .x, y = "count", fill = NULL))
wrap_plots(plots, ncol = 2, guides = "collect") +
  plot_annotation(title = "Distributions of numeric variables by diabetes status") &
  theme(legend.position = "top")
```

<img src="figures/hist-1.png" style="display: block; margin: auto;" />

HbA1c and blood glucose are recorded at only a few distinct values (18
and 18 respectively). That is why their histograms look like spikes. BMI
has a large spike at 27.32, which looks like a mean value used to fill
in missing BMI in the source data.

``` r
ggplot(df, aes(x = bmi, y = smoking_history, fill = diabetes)) +
  geom_density_ridges(alpha = 0.6, scale = 1.1, rel_min_height = 0.005) +
  scale_fill_manual(values = pal2) + coord_cartesian(xlim = c(10, 60)) +
  labs(title = "BMI distribution by smoking history and diabetes status", x = "BMI (kg/m²)", y = NULL, fill = NULL)
```

<img src="figures/density-ridges-1.png" style="display: block; margin: auto;" />

``` r
df %>% select(diabetes, age, bmi, HbA1c_level, blood_glucose_level) %>%
  pivot_longer(-diabetes) %>%
  ggplot(aes(diabetes, value, fill = diabetes)) +
  geom_violin(alpha = 0.5, colour = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  facet_wrap(~ name, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = pal2, guide = "none") +
  labs(title = "Diabetic patients are older, heavier and have much higher HbA1c and glucose", x = NULL, y = NULL)
```

<img src="figures/violin-1.png" style="display: block; margin: auto;" />

## 4.2 Diabetes prevalence across groups

``` r
prev_plot <- function(var, title) {
  df %>% group_by(level = .data[[var]]) %>%
    summarise(n = n(), p = mean(diabetes == "Diabetes"),
              lo = binom.test(sum(diabetes == "Diabetes"), n())$conf.int[1],
              hi = binom.test(sum(diabetes == "Diabetes"), n())$conf.int[2]) %>%
    ggplot(aes(level, p)) +
    geom_col(fill = "#f47230", width = 0.65) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, colour = "grey40") +
    geom_hline(yintercept = mean(df$diabetes == "Diabetes"), linetype = 2, colour = "grey40") +
    scale_y_continuous(labels = percent) + labs(title = title, x = NULL, y = "diabetes prevalence") +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
}
(prev_plot("age_group", "Age group") | prev_plot("bmi_cat", "BMI category") | prev_plot("gender", "Gender")) /
(prev_plot("hypertension", "Hypertension") | prev_plot("heart_disease", "Heart disease") |
   prev_plot("smoking_history", "Smoking history")) +
  plot_annotation(title = "Diabetes prevalence (95% CI) by patient group; dashed line = overall")
```

<img src="figures/prevalence-1.png" style="display: block; margin: auto;" />

``` r
vcd::mosaic(~ hypertension + heart_disease + diabetes, data = df, shade = TRUE, legend = TRUE,
            main = "Mosaic plot: hypertension × heart disease × diabetes (shaded by Pearson residuals)")
```

<img src="figures/mosaic-1.png" style="display: block; margin: auto;" />

## 4.3 Clinical thresholds

``` r
df %>% count(hba1c_cat, glucose_cat, diabetes) %>%
  group_by(hba1c_cat, glucose_cat) %>% summarise(n = sum(n), p = sum(n[diabetes == "Diabetes"]) / sum(n)) %>%
  ggplot(aes(glucose_cat, hba1c_cat, fill = p)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.0f%%\n(n=%s)", 100 * p, comma(n))), size = 3.5) +
  scale_fill_gradient(low = "#e8f1fc", high = "#1757ac", labels = percent, name = "diabetes") +
  labs(title = "Diabetes prevalence by HbA1c and blood-glucose category",
       x = "blood glucose (mg/dL)", y = "HbA1c (%)")
```

<img src="figures/thresholds-1.png" style="display: block; margin: auto;" />

The table hides a sharper pattern. **Every** patient with HbA1c above
6.6 % or blood glucose above 200 mg/dL is labelled diabetic, and **no**
patient with HbA1c below 5.7 % or glucose of 100 mg/dL or less is. The
label therefore seems to be partly *derived from* these two laboratory
values. This matters for the modelling below: those two features will
dominate any model.

``` r
df %>% summarise(
  `HbA1c > 6.6 or glucose > 200: % diabetic`  = percent(mean(diabetes[HbA1c_level > 6.6 | blood_glucose_level > 200] == "Diabetes")),
  `HbA1c < 5.7 or glucose <= 100: % diabetic` = percent(mean(diabetes[HbA1c_level < 5.7 | blood_glucose_level <= 100] == "Diabetes"), 0.01),
  `in between: % diabetic` = percent(mean(diabetes[between(HbA1c_level, 5.7, 6.6) & between(blood_glucose_level, 101, 200)] == "Diabetes"), 0.1)) %>%
  kable() %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
HbA1c \> 6.6 or glucose \> 200: % diabetic
</th>
<th style="text-align:left;">
HbA1c \< 5.7 or glucose \<= 100: % diabetic
</th>
<th style="text-align:left;">
in between: % diabetic
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
100%
</td>
<td style="text-align:left;">
0.00%
</td>
<td style="text-align:left;">
7.3%
</td>
</tr>
</tbody>
</table>

## 4.4 Relationships between numeric variables

``` r
cor_mat <- df %>%
  transmute(age, bmi, HbA1c_level, blood_glucose_level,
            hypertension = as.numeric(hypertension == "Yes"), heart_disease = as.numeric(heart_disease == "Yes"),
            diabetes = as.numeric(diabetes == "Diabetes")) %>%
  cor(method = "spearman")
corrplot(cor_mat, method = "color", type = "lower", addCoef.col = "black", number.cex = 0.75,
         tl.col = "black", tl.srt = 45, col = COL2("RdBu", 200), diag = FALSE,
         title = "Spearman correlation matrix", mar = c(0, 0, 2, 0))
```

<img src="figures/corr-1.png" style="display: block; margin: auto;" />

``` r
df %>% slice_sample(n = 3000) %>%
  select(age, bmi, HbA1c_level, blood_glucose_level, diabetes) %>%
  ggpairs(aes(colour = diabetes, alpha = 0.4), columns = 1:4,
          upper = list(continuous = wrap("cor", size = 3)),
          lower = list(continuous = wrap("points", size = 0.6))) +
  scale_colour_manual(values = pal2) + scale_fill_manual(values = pal2) +
  labs(title = "Pairs plot (random sample of 3,000 patients)")
```

<img src="figures/pairs-1.png" style="display: block; margin: auto;" />

``` r
df %>% slice_sample(n = 8000) %>%
  ggplot(aes(age, bmi, colour = diabetes)) +
  geom_point(alpha = 0.25, size = 0.8) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), linewidth = 1.2, se = TRUE) +
  scale_colour_manual(values = pal2) +
  labs(title = "BMI rises with age until about 50, and diabetics sit higher at every age",
       subtitle = "Random sample of 8,000 patients, GAM smoother", colour = NULL)
```

<img src="figures/scatter-1.png" style="display: block; margin: auto;" />

# 5. Statistical inference

## 5.1 Normality

With large samples, formal normality tests reject even trivial
departures from normality. Shapiro-Wilk is also limited to 5,000
observations, so we test a random sample and rely mainly on Q-Q plots.

``` r
smp <- df %>% slice_sample(n = 5000)
map_dfr(num_vars, ~ tidy(shapiro.test(smp[[.x]])) %>% mutate(variable = .x)) %>%
  select(variable, W = statistic, p.value) %>% kable(digits = 4, caption = "Shapiro-Wilk test (n = 5,000 sample)") %>%
  kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Shapiro-Wilk test (n = 5,000 sample)
</caption>
<thead>
<tr>
<th style="text-align:left;">
variable
</th>
<th style="text-align:right;">
W
</th>
<th style="text-align:right;">
p.value
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
age
</td>
<td style="text-align:right;">
0.9666
</td>
<td style="text-align:right;">
0
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi
</td>
<td style="text-align:right;">
0.9340
</td>
<td style="text-align:right;">
0
</td>
</tr>
<tr>
<td style="text-align:left;">
HbA1c_level
</td>
<td style="text-align:right;">
0.9336
</td>
<td style="text-align:right;">
0
</td>
</tr>
<tr>
<td style="text-align:left;">
blood_glucose_level
</td>
<td style="text-align:right;">
0.8978
</td>
<td style="text-align:right;">
0
</td>
</tr>
</tbody>
</table>

``` r
smp %>% pivot_longer(all_of(num_vars)) %>%
  ggplot(aes(sample = value)) + stat_qq(size = 0.5, colour = "#257de0") + stat_qq_line(colour = "#f47230") +
  facet_wrap(~ name, scales = "free", nrow = 1) + labs(title = "Normal Q-Q plots")
```

<img src="figures/normality-1.png" style="display: block; margin: auto;" />

None of the variables is normally distributed, so we report
**non-parametric tests alongside the parametric ones**.

## 5.2 Comparing diabetic and non-diabetic patients

``` r
two_group <- map_dfr(num_vars, function(v) {
  f <- as.formula(paste(v, "~ diabetes"))
  t <- t.test(f, data = df)
  w <- wilcox.test(f, data = df)
  d <- cohens_d(f, data = df)
  tibble(variable = v,
         `mean (no diabetes)` = t$estimate[1], `mean (diabetes)` = t$estimate[2],
         `Welch t` = t$statistic, `t-test p` = t$p.value, `Wilcoxon p` = w$p.value,
         `Cohen's d` = -d$Cohens_d, magnitude = as.character(interpret_cohens_d(-d$Cohens_d)))
})
two_group %>% kable(digits = 3, caption = "Two-group comparisons") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Two-group comparisons
</caption>
<thead>
<tr>
<th style="text-align:left;">
variable
</th>
<th style="text-align:right;">
mean (no diabetes)
</th>
<th style="text-align:right;">
mean (diabetes)
</th>
<th style="text-align:right;">
Welch t
</th>
<th style="text-align:right;">
t-test p
</th>
<th style="text-align:right;">
Wilcoxon p
</th>
<th style="text-align:right;">
Cohen’s d
</th>
<th style="text-align:left;">
magnitude
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
age
</td>
<td style="text-align:right;">
39.945
</td>
<td style="text-align:right;">
60.926
</td>
<td style="text-align:right;">
-119.976
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0.969
</td>
<td style="text-align:left;">
large
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi
</td>
<td style="text-align:right;">
26.869
</td>
<td style="text-align:right;">
31.998
</td>
<td style="text-align:right;">
-60.327
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0.776
</td>
<td style="text-align:left;">
medium
</td>
</tr>
<tr>
<td style="text-align:left;">
HbA1c_level
</td>
<td style="text-align:right;">
5.397
</td>
<td style="text-align:right;">
6.935
</td>
<td style="text-align:right;">
-126.685
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
1.568
</td>
<td style="text-align:left;">
large
</td>
</tr>
<tr>
<td style="text-align:left;">
blood_glucose_level
</td>
<td style="text-align:right;">
132.817
</td>
<td style="text-align:right;">
194.026
</td>
<td style="text-align:right;">
-94.600
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
1.652
</td>
<td style="text-align:left;">
large
</td>
</tr>
</tbody>
</table>

## 5.3 Associations between categorical variables

``` r
cat_vars <- c("gender", "hypertension", "heart_disease", "smoking_history", "age_group", "bmi_cat")
map_dfr(cat_vars, function(v) {
  tab <- table(df[[v]], df$diabetes)
  ch  <- chisq.test(tab)
  tibble(variable = v, `chi-squared` = unname(ch$statistic), df = unname(ch$parameter), p.value = ch$p.value,
         `Cramér's V` = cramers_v(tab)$Cramers_v_adjusted)
}) %>% arrange(desc(`Cramér's V`)) %>%
  kable(digits = 4, caption = "Pearson χ² tests of independence with diabetes") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Pearson <u><u> tests of independence with diabetes</u></u>
</caption>
<thead>
<tr>
<th style="text-align:left;">
variable
</th>
<th style="text-align:right;">
chi-squared
</th>
<th style="text-align:right;">
df
</th>
<th style="text-align:right;">
p.value
</th>
<th style="text-align:right;">
Cramér’s V
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
age_group
</td>
<td style="text-align:right;">
7169.0936
</td>
<td style="text-align:right;">
4
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0.2730
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi_cat
</td>
<td style="text-align:right;">
3858.5153
</td>
<td style="text-align:right;">
3
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0.2003
</td>
</tr>
<tr>
<td style="text-align:left;">
hypertension
</td>
<td style="text-align:right;">
3678.8332
</td>
<td style="text-align:right;">
1
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0.1957
</td>
</tr>
<tr>
<td style="text-align:left;">
heart_disease
</td>
<td style="text-align:right;">
2798.0202
</td>
<td style="text-align:right;">
1
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0.1707
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_history
</td>
<td style="text-align:right;">
1514.8989
</td>
<td style="text-align:right;">
3
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0.1254
</td>
</tr>
<tr>
<td style="text-align:left;">
gender
</td>
<td style="text-align:right;">
137.3494
</td>
<td style="text-align:right;">
1
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:right;">
0.0377
</td>
</tr>
</tbody>
</table>

``` r
# 2x2 tables: odds ratios with exact (Fisher) confidence intervals
map_dfr(c("hypertension", "heart_disease"), function(v) {
  ft <- fisher.test(table(df[[v]], df$diabetes))
  tibble(exposure = v, `odds ratio` = ft$estimate, `95% CI low` = ft$conf.int[1],
         `95% CI high` = ft$conf.int[2], p.value = ft$p.value)
}) %>% kable(digits = 3, caption = "Fisher's exact test: crude odds ratios") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Fisher’s exact test: crude odds ratios
</caption>
<thead>
<tr>
<th style="text-align:left;">
exposure
</th>
<th style="text-align:right;">
odds ratio
</th>
<th style="text-align:right;">
95% CI low
</th>
<th style="text-align:right;">
95% CI high
</th>
<th style="text-align:right;">
p.value
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
hypertension
</td>
<td style="text-align:right;">
4.991
</td>
<td style="text-align:right;">
4.714
</td>
<td style="text-align:right;">
5.284
</td>
<td style="text-align:right;">
0
</td>
</tr>
<tr>
<td style="text-align:left;">
heart_disease
</td>
<td style="text-align:right;">
5.619
</td>
<td style="text-align:right;">
5.229
</td>
<td style="text-align:right;">
6.037
</td>
<td style="text-align:right;">
0
</td>
</tr>
</tbody>
</table>

## 5.4 More than two groups: BMI across smoking history

``` r
aov_fit <- aov(bmi ~ smoking_history, data = df)
summary(aov_fit)
```

    ##                    Df  Sum Sq Mean Sq F value              Pr(>F)    
    ## smoking_history     3  241321   80440    1858 <0.0000000000000002 ***
    ## Residuals       96124 4161609      43                                
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
eta_squared(aov_fit)
```

<div class="kable-table">

| Parameter       |      Eta2 |   CI |    CI_low | CI_high |
|:----------------|----------:|-----:|----------:|--------:|
| smoking_history | 0.0548092 | 0.95 | 0.0524953 |       1 |

</div>

``` r
leveneTest(bmi ~ smoking_history, data = df)        # equal variances?
```

<div class="kable-table">

|       |    Df |  F value | Pr(\>F) |
|:------|------:|---------:|--------:|
| group |     3 | 56.17892 |       0 |
|       | 96124 |       NA |      NA |

</div>

``` r
kruskal_test(df, bmi ~ smoking_history)              # non-parametric alternative
```

<div class="kable-table">

| .y. |     n | statistic |  df |   p | method         |
|:----|------:|----------:|----:|----:|:---------------|
| bmi | 96128 |  4992.521 |   3 |   0 | Kruskal-Wallis |

</div>

``` r
kruskal_effsize(df, bmi ~ smoking_history)
```

<div class="kable-table">

| .y. |     n |   effsize | method    | magnitude |
|:----|------:|----------:|:----------|:----------|
| bmi | 96128 | 0.0519071 | eta2\[H\] | small     |

</div>

``` r
df %>% dunn_test(bmi ~ smoking_history, p.adjust.method = "holm") %>%
  select(group1, group2, statistic, p.adj, p.adj.signif) %>%
  kable(digits = 4, caption = "Dunn post-hoc test (Holm-adjusted)") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Dunn post-hoc test (Holm-adjusted)
</caption>
<thead>
<tr>
<th style="text-align:left;">
group1
</th>
<th style="text-align:left;">
group2
</th>
<th style="text-align:right;">
statistic
</th>
<th style="text-align:right;">
p.adj
</th>
<th style="text-align:left;">
p.adj.signif
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
Never
</td>
<td style="text-align:left;">
Former
</td>
<td style="text-align:right;">
18.2724
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:left;">
\*\*\*\*
</td>
</tr>
<tr>
<td style="text-align:left;">
Never
</td>
<td style="text-align:left;">
Current
</td>
<td style="text-align:right;">
5.8356
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:left;">
\*\*\*\*
</td>
</tr>
<tr>
<td style="text-align:left;">
Never
</td>
<td style="text-align:left;">
No info
</td>
<td style="text-align:right;">
-52.2873
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:left;">
\*\*\*\*
</td>
</tr>
<tr>
<td style="text-align:left;">
Former
</td>
<td style="text-align:left;">
Current
</td>
<td style="text-align:right;">
-7.5100
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:left;">
\*\*\*\*
</td>
</tr>
<tr>
<td style="text-align:left;">
Former
</td>
<td style="text-align:left;">
No info
</td>
<td style="text-align:right;">
-62.8500
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:left;">
\*\*\*\*
</td>
</tr>
<tr>
<td style="text-align:left;">
Current
</td>
<td style="text-align:left;">
No info
</td>
<td style="text-align:right;">
-39.9955
</td>
<td style="text-align:right;">
0
</td>
<td style="text-align:left;">
\*\*\*\*
</td>
</tr>
</tbody>
</table>

``` r
ggboxplot(df %>% slice_sample(n = 20000), x = "smoking_history", y = "bmi", fill = "smoking_history",
          palette = c("#257de0", "#00b894", "#f47230", "#bbbbbb"), outlier.shape = NA) +
  coord_cartesian(ylim = c(10, 50)) +
  stat_compare_means(method = "kruskal.test", label.y = 49) +
  labs(title = "BMI by smoking history (Kruskal-Wallis)", x = NULL, y = "BMI") + theme(legend.position = "none")
```

<img src="figures/posthoc-plot-1.png" style="display: block; margin: auto;" />

The differences are statistically significant, but the effect size (η² from ANOVA and η²(H) from Kruskal-Wallis, both about 0.05) is **small**. With about 96,000 patients, almost any
difference reaches p \< 0.05, so effect sizes, not p-values, show what
matters.

## 5.5 Correlation tests

``` r
pairs_to_test <- list(c("age", "bmi"), c("age", "HbA1c_level"), c("bmi", "blood_glucose_level"),
                      c("HbA1c_level", "blood_glucose_level"))
map_dfr(pairs_to_test, function(p) {
  pe <- cor.test(df[[p[1]]], df[[p[2]]], method = "pearson")
  sp <- suppressWarnings(cor.test(df[[p[1]]], df[[p[2]]], method = "spearman", exact = FALSE))
  tibble(pair = paste(p, collapse = " × "), `Pearson r` = pe$estimate, `95% CI` = sprintf("%.3f to %.3f", pe$conf.int[1], pe$conf.int[2]),
         `Spearman ρ` = sp$estimate, p.value = pe$p.value)
}) %>% kable(digits = 3, caption = "Correlation tests") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Correlation tests
</caption>
<thead>
<tr>
<th style="text-align:left;">
pair
</th>
<th style="text-align:right;">
Pearson r
</th>
<th style="text-align:left;">
95% CI
</th>
<th style="text-align:right;">
Spearman ρ
</th>
<th style="text-align:right;">
p.value
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
age \<U+00D7\> bmi
</td>
<td style="text-align:right;">
0.345
</td>
<td style="text-align:left;">
0.339 to 0.350
</td>
<td style="text-align:right;">
0.361
</td>
<td style="text-align:right;">
0
</td>
</tr>
<tr>
<td style="text-align:left;">
age \<U+00D7\> HbA1c_level
</td>
<td style="text-align:right;">
0.107
</td>
<td style="text-align:left;">
0.100 to 0.113
</td>
<td style="text-align:right;">
0.088
</td>
<td style="text-align:right;">
0
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi \<U+00D7\> blood_glucose_level
</td>
<td style="text-align:right;">
0.093
</td>
<td style="text-align:left;">
0.086 to 0.099
</td>
<td style="text-align:right;">
0.060
</td>
<td style="text-align:right;">
0
</td>
</tr>
<tr>
<td style="text-align:left;">
HbA1c_level \<U+00D7\> blood_glucose_level
</td>
<td style="text-align:right;">
0.172
</td>
<td style="text-align:left;">
0.166 to 0.178
</td>
<td style="text-align:right;">
0.094
</td>
<td style="text-align:right;">
0
</td>
</tr>
</tbody>
</table>

# 6. Regression modelling

## 6.1 Multiple linear regression: what explains HbA1c?

``` r
lm_fit <- lm(HbA1c_level ~ age + bmi + gender + hypertension + heart_disease + smoking_history, data = df)
tidy(lm_fit, conf.int = TRUE) %>% kable(digits = 4, caption = "Linear model for HbA1c (%)") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Linear model for HbA1c (%)
</caption>
<thead>
<tr>
<th style="text-align:left;">
term
</th>
<th style="text-align:right;">
estimate
</th>
<th style="text-align:right;">
std.error
</th>
<th style="text-align:right;">
statistic
</th>
<th style="text-align:right;">
p.value
</th>
<th style="text-align:right;">
conf.low
</th>
<th style="text-align:right;">
conf.high
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
(Intercept)
</td>
<td style="text-align:right;">
5.1438
</td>
<td style="text-align:right;">
0.0163
</td>
<td style="text-align:right;">
315.3223
</td>
<td style="text-align:right;">
0.0000
</td>
<td style="text-align:right;">
5.1118
</td>
<td style="text-align:right;">
5.1758
</td>
</tr>
<tr>
<td style="text-align:left;">
age
</td>
<td style="text-align:right;">
0.0031
</td>
<td style="text-align:right;">
0.0002
</td>
<td style="text-align:right;">
17.2612
</td>
<td style="text-align:right;">
0.0000
</td>
<td style="text-align:right;">
0.0027
</td>
<td style="text-align:right;">
0.0034
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi
</td>
<td style="text-align:right;">
0.0081
</td>
<td style="text-align:right;">
0.0005
</td>
<td style="text-align:right;">
14.7748
</td>
<td style="text-align:right;">
0.0000
</td>
<td style="text-align:right;">
0.0070
</td>
<td style="text-align:right;">
0.0091
</td>
</tr>
<tr>
<td style="text-align:left;">
genderMale
</td>
<td style="text-align:right;">
0.0417
</td>
<td style="text-align:right;">
0.0070
</td>
<td style="text-align:right;">
5.9344
</td>
<td style="text-align:right;">
0.0000
</td>
<td style="text-align:right;">
0.0279
</td>
<td style="text-align:right;">
0.0554
</td>
</tr>
<tr>
<td style="text-align:left;">
hypertensionYes
</td>
<td style="text-align:right;">
0.2057
</td>
<td style="text-align:right;">
0.0133
</td>
<td style="text-align:right;">
15.4383
</td>
<td style="text-align:right;">
0.0000
</td>
<td style="text-align:right;">
0.1796
</td>
<td style="text-align:right;">
0.2319
</td>
</tr>
<tr>
<td style="text-align:left;">
heart_diseaseYes
</td>
<td style="text-align:right;">
0.2246
</td>
<td style="text-align:right;">
0.0180
</td>
<td style="text-align:right;">
12.4950
</td>
<td style="text-align:right;">
0.0000
</td>
<td style="text-align:right;">
0.1894
</td>
<td style="text-align:right;">
0.2598
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_historyFormer
</td>
<td style="text-align:right;">
0.0139
</td>
<td style="text-align:right;">
0.0096
</td>
<td style="text-align:right;">
1.4441
</td>
<td style="text-align:right;">
0.1487
</td>
<td style="text-align:right;">
-0.0050
</td>
<td style="text-align:right;">
0.0328
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_historyCurrent
</td>
<td style="text-align:right;">
-0.0045
</td>
<td style="text-align:right;">
0.0125
</td>
<td style="text-align:right;">
-0.3589
</td>
<td style="text-align:right;">
0.7197
</td>
<td style="text-align:right;">
-0.0290
</td>
<td style="text-align:right;">
0.0200
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_historyNo info
</td>
<td style="text-align:right;">
-0.0121
</td>
<td style="text-align:right;">
0.0085
</td>
<td style="text-align:right;">
-1.4282
</td>
<td style="text-align:right;">
0.1532
</td>
<td style="text-align:right;">
-0.0288
</td>
<td style="text-align:right;">
0.0045
</td>
</tr>
</tbody>
</table>

``` r
glance(lm_fit) %>% select(r.squared, adj.r.squared, sigma, AIC, nobs) %>% kable(digits = 4)
```

| r.squared | adj.r.squared |  sigma |    AIC |  nobs |
|----------:|--------------:|-------:|-------:|------:|
|    0.0189 |        0.0188 | 1.0631 | 284569 | 96128 |

``` r
vif(lm_fit)     # multicollinearity: (G)VIF near 1 means no problem
```

    ##                     GVIF Df GVIF^(1/(2*Df))
    ## age             1.340087  1        1.157621
    ## bmi             1.163708  1        1.078753
    ## gender          1.017912  1        1.008916
    ## hypertension    1.081533  1        1.039968
    ## heart_disease   1.075754  1        1.037185
    ## smoking_history 1.157533  3        1.024681

``` r
par(mfrow = c(2, 2)); plot(lm_fit, which = 1:4, pch = ".", col = "#257de080"); par(mfrow = c(1, 1))
```

<img src="figures/lm-diag-1.png" style="display: block; margin: auto;" />

Age, BMI, hypertension and heart disease are significant predictors of
HbA1c, but **R² is very small**. Among non-diabetic patients, HbA1c is
close to random noise around 5.5 %. The diagnostic plots show a
non-normal, spiky residual distribution, as expected for a lab value
recorded at only a few levels.

## 6.2 Logistic regression: risk factors for diabetes

We fit two models: - **Model A, “clinical risk factors”**: demographic
and comorbidity variables only. This answers *who is at risk*. - **Model
B, “full”**: adds HbA1c and glucose. This mainly shows that the
diagnosis follows these lab values.

``` r
mA <- glm(diabetes ~ age + bmi + gender + hypertension + heart_disease + smoking_history,
          data = df, family = binomial)
mB <- update(mA, . ~ . + HbA1c_level + blood_glucose_level)

or_table <- tidy(mA, conf.int = TRUE, exponentiate = TRUE) %>% filter(term != "(Intercept)")
or_table %>% kable(digits = 3, caption = "Model A: adjusted odds ratios (per year of age, per BMI unit)") %>%
  kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Model A: adjusted odds ratios (per year of age, per BMI unit)
</caption>
<thead>
<tr>
<th style="text-align:left;">
term
</th>
<th style="text-align:right;">
estimate
</th>
<th style="text-align:right;">
std.error
</th>
<th style="text-align:right;">
statistic
</th>
<th style="text-align:right;">
p.value
</th>
<th style="text-align:right;">
conf.low
</th>
<th style="text-align:right;">
conf.high
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
age
</td>
<td style="text-align:right;">
1.049
</td>
<td style="text-align:right;">
0.001
</td>
<td style="text-align:right;">
59.031
</td>
<td style="text-align:right;">
0.000
</td>
<td style="text-align:right;">
1.048
</td>
<td style="text-align:right;">
1.051
</td>
</tr>
<tr>
<td style="text-align:left;">
bmi
</td>
<td style="text-align:right;">
1.093
</td>
<td style="text-align:right;">
0.002
</td>
<td style="text-align:right;">
51.041
</td>
<td style="text-align:right;">
0.000
</td>
<td style="text-align:right;">
1.089
</td>
<td style="text-align:right;">
1.096
</td>
</tr>
<tr>
<td style="text-align:left;">
genderMale
</td>
<td style="text-align:right;">
1.352
</td>
<td style="text-align:right;">
0.025
</td>
<td style="text-align:right;">
11.988
</td>
<td style="text-align:right;">
0.000
</td>
<td style="text-align:right;">
1.287
</td>
<td style="text-align:right;">
1.421
</td>
</tr>
<tr>
<td style="text-align:left;">
hypertensionYes
</td>
<td style="text-align:right;">
2.054
</td>
<td style="text-align:right;">
0.031
</td>
<td style="text-align:right;">
22.982
</td>
<td style="text-align:right;">
0.000
</td>
<td style="text-align:right;">
1.931
</td>
<td style="text-align:right;">
2.184
</td>
</tr>
<tr>
<td style="text-align:left;">
heart_diseaseYes
</td>
<td style="text-align:right;">
2.023
</td>
<td style="text-align:right;">
0.040
</td>
<td style="text-align:right;">
17.676
</td>
<td style="text-align:right;">
0.000
</td>
<td style="text-align:right;">
1.870
</td>
<td style="text-align:right;">
2.187
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_historyFormer
</td>
<td style="text-align:right;">
1.030
</td>
<td style="text-align:right;">
0.030
</td>
<td style="text-align:right;">
0.984
</td>
<td style="text-align:right;">
0.325
</td>
<td style="text-align:right;">
0.971
</td>
<td style="text-align:right;">
1.093
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_historyCurrent
</td>
<td style="text-align:right;">
1.242
</td>
<td style="text-align:right;">
0.042
</td>
<td style="text-align:right;">
5.164
</td>
<td style="text-align:right;">
0.000
</td>
<td style="text-align:right;">
1.143
</td>
<td style="text-align:right;">
1.348
</td>
</tr>
<tr>
<td style="text-align:left;">
smoking_historyNo info
</td>
<td style="text-align:right;">
0.624
</td>
<td style="text-align:right;">
0.035
</td>
<td style="text-align:right;">
-13.473
</td>
<td style="text-align:right;">
0.000
</td>
<td style="text-align:right;">
0.582
</td>
<td style="text-align:right;">
0.668
</td>
</tr>
</tbody>
</table>

``` r
ggplot(or_table, aes(estimate, fct_reorder(term, estimate))) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2, colour = "grey40") +
  geom_point(size = 3, colour = "#f47230") +
  scale_x_log10() +
  labs(title = "Adjusted odds ratios for diabetes (Model A)", x = "odds ratio (log scale, 95% CI)", y = NULL)
```

<img src="figures/forest-1.png" style="display: block; margin: auto;" />

``` r
anova(mA, mB, test = "LRT")
```

<div class="kable-table">

| Resid. Df | Resid. Dev |  Df | Deviance | Pr(\>Chi) |
|----------:|-----------:|----:|---------:|----------:|
|     96119 |   45615.62 |  NA |       NA |        NA |
|     96117 |   22366.22 |   2 | 23249.41 |         0 |

</div>

``` r
tibble(model = c("A: clinical risk factors", "B: + HbA1c and glucose"),
       AIC = c(AIC(mA), AIC(mB)),
       `McFadden R²` = c(1 - mA$deviance / mA$null.deviance, 1 - mB$deviance / mB$null.deviance)) %>%
  kable(digits = 3) %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
model
</th>
<th style="text-align:right;">
AIC
</th>
<th style="text-align:right;">
McFadden R²
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
A: clinical risk factors
</td>
<td style="text-align:right;">
45633.62
</td>
<td style="text-align:right;">
0.205
</td>
</tr>
<tr>
<td style="text-align:left;">
B: + HbA1c and glucose
</td>
<td style="text-align:right;">
22388.22
</td>
<td style="text-align:right;">
0.610
</td>
</tr>
</tbody>
</table>

**Does the effect of BMI depend on age?** We test an interaction term:

``` r
mI <- update(mA, . ~ . + age:bmi)
anova(mA, mI, test = "LRT")
```

<div class="kable-table">

| Resid. Df | Resid. Dev |  Df | Deviance | Pr(\>Chi) |
|----------:|-----------:|----:|---------:|----------:|
|     96119 |   45615.62 |  NA |       NA |        NA |
|     96118 |   45553.63 |   1 | 61.99011 |         0 |

</div>

``` r
new <- expand_grid(age = c(30, 50, 70), bmi = seq(18, 45, 0.5), gender = "Female", hypertension = "No",
                   heart_disease = "No", smoking_history = "Never")
new$p <- predict(mI, new, type = "response")
ggplot(new, aes(bmi, p, colour = factor(age))) + geom_line(linewidth = 1.2) +
  scale_colour_manual(values = c("#257de0", "#00b894", "#f47230"), name = "age") +
  scale_y_continuous(labels = percent) +
  labs(title = "Predicted diabetes risk by BMI at three ages (interaction model)",
       subtitle = "Female, never-smoker, no hypertension or heart disease", y = "predicted probability")
```

<img src="figures/interaction-1.png" style="display: block; margin: auto;" />

**Stepwise selection (AIC):**

``` r
step_fit <- stepAIC(mI, direction = "both", trace = FALSE)
formula(step_fit)
```

    ## diabetes ~ age + bmi + gender + hypertension + heart_disease + 
    ##     smoking_history + age:bmi

# 7. Machine learning

We split the data 70/30 with stratification, train every model on the
training set, and evaluate it on the untouched test set. Because the
outcome is imbalanced (about 9 % diabetic), we report **ROC-AUC,
sensitivity and specificity**, not just accuracy.

``` r
ml <- df %>% select(gender, age, hypertension, heart_disease, smoking_history, bmi, HbA1c_level,
                    blood_glucose_level, diabetes)
idx   <- createDataPartition(ml$diabetes, p = 0.7, list = FALSE)
train <- ml[idx, ]; test <- ml[-idx, ]
c(train = nrow(train), test = nrow(test), `prevalence train` = mean(train$diabetes == "Diabetes"),
  `prevalence test` = mean(test$diabetes == "Diabetes"))
```

    ##            train             test prevalence train  prevalence test 
    ##    67291.0000000    28837.0000000        0.0882436        0.0882200

``` r
# 1) Logistic regression
glm_m  <- glm(diabetes ~ ., data = train, family = binomial)
p_glm  <- predict(glm_m, test, type = "response")

# 2) Decision tree (complexity parameter chosen by internal cross-validation)
tree_m <- rpart(diabetes ~ ., data = train, method = "class", control = rpart.control(cp = 0.001, xval = 10))
best_cp <- tree_m$cptable[which.min(tree_m$cptable[, "xerror"]), "CP"]
tree_m <- prune(tree_m, cp = best_cp)
p_tree <- predict(tree_m, test, type = "prob")[, "Diabetes"]

# 3) Random forest (trained on a 25,000-row stratified subsample for speed)
rf_idx <- createDataPartition(train$diabetes, p = min(1, 25000 / nrow(train)), list = FALSE)
rf_m   <- randomForest(diabetes ~ ., data = train[rf_idx, ], ntree = 300, importance = TRUE)
p_rf   <- predict(rf_m, test, type = "prob")[, "Diabetes"]

# 4) LASSO logistic regression (lambda by 10-fold CV)
x_tr <- model.matrix(diabetes ~ ., train)[, -1]; x_te <- model.matrix(diabetes ~ ., test)[, -1]
lasso_cv <- cv.glmnet(x_tr, train$diabetes, family = "binomial", alpha = 1, type.measure = "auc")
p_lasso  <- as.numeric(predict(lasso_cv, x_te, s = "lambda.1se", type = "response"))

preds <- list(`Logistic regression` = p_glm, `Decision tree` = p_tree, `Random forest` = p_rf, LASSO = p_lasso)
```

``` r
evaluate <- function(p, name) {
  r   <- roc(test$diabetes, p, levels = c("No diabetes", "Diabetes"), direction = "<", quiet = TRUE)
  thr <- coords(r, "best", best.method = "youden", ret = "threshold")$threshold[1]
  cm  <- confusionMatrix(factor(ifelse(p >= thr, "Diabetes", "No diabetes"), levels = levels(test$diabetes)),
                         test$diabetes, positive = "Diabetes")
  tibble(model = name, AUC = as.numeric(auc(r)),
         `AUC 95% CI` = paste(sprintf("%.3f", ci.auc(r)[c(1, 3)]), collapse = " – "),
         threshold = thr, sensitivity = cm$byClass["Sensitivity"], specificity = cm$byClass["Specificity"],
         `balanced acc.` = cm$byClass["Balanced Accuracy"], accuracy = cm$overall["Accuracy"])
}
results <- imap_dfr(preds, evaluate) %>% arrange(desc(AUC))
results %>% kable(digits = 3, caption = "Test-set performance (threshold = Youden's J)") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Test-set performance (threshold = Youden’s J)
</caption>
<thead>
<tr>
<th style="text-align:left;">
model
</th>
<th style="text-align:right;">
AUC
</th>
<th style="text-align:left;">
AUC 95% CI
</th>
<th style="text-align:right;">
threshold
</th>
<th style="text-align:right;">
sensitivity
</th>
<th style="text-align:right;">
specificity
</th>
<th style="text-align:right;">
balanced acc.
</th>
<th style="text-align:right;">
accuracy
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
Random forest
</td>
<td style="text-align:right;">
0.963
</td>
<td style="text-align:left;">
0.959 \<U+2013\> 0.967
</td>
<td style="text-align:right;">
0.055
</td>
<td style="text-align:right;">
0.882
</td>
<td style="text-align:right;">
0.915
</td>
<td style="text-align:right;">
0.898
</td>
<td style="text-align:right;">
0.912
</td>
</tr>
<tr>
<td style="text-align:left;">
Logistic regression
</td>
<td style="text-align:right;">
0.960
</td>
<td style="text-align:left;">
0.957 \<U+2013\> 0.963
</td>
<td style="text-align:right;">
0.084
</td>
<td style="text-align:right;">
0.874
</td>
<td style="text-align:right;">
0.888
</td>
<td style="text-align:right;">
0.881
</td>
<td style="text-align:right;">
0.887
</td>
</tr>
<tr>
<td style="text-align:left;">
LASSO
</td>
<td style="text-align:right;">
0.959
</td>
<td style="text-align:left;">
0.956 \<U+2013\> 0.962
</td>
<td style="text-align:right;">
0.084
</td>
<td style="text-align:right;">
0.899
</td>
<td style="text-align:right;">
0.858
</td>
<td style="text-align:right;">
0.879
</td>
<td style="text-align:right;">
0.862
</td>
</tr>
<tr>
<td style="text-align:left;">
Decision tree
</td>
<td style="text-align:right;">
0.831
</td>
<td style="text-align:left;">
0.822 \<U+2013\> 0.841
</td>
<td style="text-align:right;">
0.515
</td>
<td style="text-align:right;">
0.663
</td>
<td style="text-align:right;">
1.000
</td>
<td style="text-align:right;">
0.831
</td>
<td style="text-align:right;">
0.970
</td>
</tr>
</tbody>
</table>

``` r
rocs <- imap(preds, ~ roc(test$diabetes, .x, levels = c("No diabetes", "Diabetes"), direction = "<", quiet = TRUE))
ggroc(rocs, legacy.axes = TRUE, linewidth = 1) +
  geom_abline(linetype = 2, colour = "grey60") +
  scale_colour_manual(values = c("#257de0", "#f47230", "#00b894", "#f2a600"),
                      labels = sprintf("%s (AUC %.3f)", names(rocs), map_dbl(rocs, ~ as.numeric(auc(.x))))) +
  labs(title = "ROC curves on the test set", x = "1 − specificity", y = "sensitivity", colour = NULL) +
  theme(legend.position = c(0.7, 0.25))
```

<img src="figures/roc-1.png" style="display: block; margin: auto;" />

``` r
plot(tree_m, uniform = TRUE, margin = 0.05, main = "Pruned decision tree")
text(tree_m, use.n = FALSE, all = FALSE, cex = 0.7, pretty = 0)
```

<img src="figures/tree-plot-1.png" style="display: block; margin: auto;" />

``` r
imp <- importance(rf_m, type = 1) %>% as.data.frame() %>% rownames_to_column("variable")
p1 <- ggplot(imp, aes(MeanDecreaseAccuracy, fct_reorder(variable, MeanDecreaseAccuracy))) +
  geom_col(fill = "#257de0") + labs(title = "Random forest importance", x = "mean decrease in accuracy", y = NULL)
lasso_coef <- coef(lasso_cv, s = "lambda.1se") %>% as.matrix() %>% as.data.frame() %>%
  rownames_to_column("term") %>% rename(coef = 2) %>% filter(term != "(Intercept)", coef != 0)
p2 <- ggplot(lasso_coef, aes(coef, fct_reorder(term, coef), fill = coef > 0)) + geom_col(show.legend = FALSE) +
  scale_fill_manual(values = c("#257de0", "#f47230")) +
  labs(title = "LASSO coefficients (λ 1-SE)", x = "log-odds per unit", y = NULL)
p1 | p2
```

<img src="figures/importance-1.png" style="display: block; margin: auto;" />

**Without the lab values:** how well can routine information alone (age,
BMI, sex, smoking, hypertension, heart disease) screen for diabetes?

``` r
glm_screen <- glm(diabetes ~ age + bmi + gender + hypertension + heart_disease + smoking_history, data = train, family = binomial)
evaluate(predict(glm_screen, test, type = "response"), "Logistic regression, no lab values") %>%
  kable(digits = 3) %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
model
</th>
<th style="text-align:right;">
AUC
</th>
<th style="text-align:left;">
AUC 95% CI
</th>
<th style="text-align:right;">
threshold
</th>
<th style="text-align:right;">
sensitivity
</th>
<th style="text-align:right;">
specificity
</th>
<th style="text-align:right;">
balanced acc.
</th>
<th style="text-align:right;">
accuracy
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
Logistic regression, no lab values
</td>
<td style="text-align:right;">
0.831
</td>
<td style="text-align:left;">
0.824 \<U+2013\> 0.839
</td>
<td style="text-align:right;">
0.086
</td>
<td style="text-align:right;">
0.814
</td>
<td style="text-align:right;">
0.709
</td>
<td style="text-align:right;">
0.761
</td>
<td style="text-align:right;">
0.718
</td>
</tr>
</tbody>
</table>

# 8. Unsupervised learning

## 8.1 Principal component analysis

``` r
pca_data <- df %>% select(age, bmi, HbA1c_level, blood_glucose_level)
pca <- prcomp(pca_data, scale. = TRUE)
summary(pca)
```

    ## Importance of components:
    ##                           PC1    PC2    PC3    PC4
    ## Standard deviation     1.2147 1.0209 0.9100 0.8088
    ## Proportion of Variance 0.3689 0.2606 0.2070 0.1635
    ## Cumulative Proportion  0.3689 0.6294 0.8365 1.0000

``` r
pca_smp <- sample(nrow(df), 4000)
fviz_eig(pca, addlabels = TRUE, barfill = "#257de0", barcolor = "#257de0") + labs(title = "Variance explained") |
fviz_pca_biplot(pca, geom.ind = "point", select.ind = list(name = as.character(pca_smp)),
                habillage = df$diabetes, palette = unname(pal2), alpha.ind = 0.3, col.var = "black", repel = TRUE,
                addEllipses = FALSE, title = "PCA biplot (4,000-patient sample)")
```

<img src="figures/pca-1.png" style="display: block; margin: auto;" />

## 8.2 k-means clustering

``` r
km_smp <- df %>% slice_sample(n = 5000)
km_x   <- scale(km_smp %>% select(age, bmi, HbA1c_level, blood_glucose_level))
fviz_nbclust(km_x, kmeans, method = "wss", k.max = 8, nstart = 20) + labs(title = "Elbow method") |
fviz_nbclust(km_x, kmeans, method = "silhouette", k.max = 8, nstart = 20) + labs(title = "Silhouette method")
```

<img src="figures/kmeans-k-1.png" style="display: block; margin: auto;" />

``` r
km <- kmeans(km_x, centers = 3, nstart = 50)
km_smp$cluster <- factor(km$cluster)
fviz_cluster(km, data = km_x, geom = "point", ellipse.type = "convex", alpha = 0.3, ggtheme = theme_minimal(),
             palette = c("#257de0", "#00b894", "#f47230"), main = "k-means clusters (k = 3) in PCA space")
```

<img src="figures/kmeans-1.png" style="display: block; margin: auto;" />

``` r
km_smp %>% group_by(cluster) %>%
  summarise(n = n(), age = mean(age), bmi = mean(bmi), HbA1c = mean(HbA1c_level),
            glucose = mean(blood_glucose_level), `hypertension %` = 100 * mean(hypertension == "Yes"),
            `diabetes %` = 100 * mean(diabetes == "Diabetes")) %>%
  kable(digits = 1, caption = "Cluster profiles") %>% kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>
Cluster profiles
</caption>
<thead>
<tr>
<th style="text-align:left;">
cluster
</th>
<th style="text-align:right;">
n
</th>
<th style="text-align:right;">
age
</th>
<th style="text-align:right;">
bmi
</th>
<th style="text-align:right;">
HbA1c
</th>
<th style="text-align:right;">
glucose
</th>
<th style="text-align:right;">
hypertension %
</th>
<th style="text-align:right;">
diabetes %
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
1
</td>
<td style="text-align:right;">
1427
</td>
<td style="text-align:right;">
48.1
</td>
<td style="text-align:right;">
28.6
</td>
<td style="text-align:right;">
4.3
</td>
<td style="text-align:right;">
131.5
</td>
<td style="text-align:right;">
7.4
</td>
<td style="text-align:right;">
0.0
</td>
</tr>
<tr>
<td style="text-align:left;">
2
</td>
<td style="text-align:right;">
2031
</td>
<td style="text-align:right;">
56.0
</td>
<td style="text-align:right;">
30.2
</td>
<td style="text-align:right;">
6.3
</td>
<td style="text-align:right;">
150.2
</td>
<td style="text-align:right;">
12.7
</td>
<td style="text-align:right;">
20.0
</td>
</tr>
<tr>
<td style="text-align:left;">
3
</td>
<td style="text-align:right;">
1542
</td>
<td style="text-align:right;">
17.6
</td>
<td style="text-align:right;">
22.3
</td>
<td style="text-align:right;">
5.7
</td>
<td style="text-align:right;">
128.1
</td>
<td style="text-align:right;">
0.5
</td>
<td style="text-align:right;">
0.7
</td>
</tr>
</tbody>
</table>

# 9. Conclusions

1.  **Prevalence and data quality.** After removing duplicate records,
    8.8% of patients are diabetic. The data has no missing values, but
    BMI shows signs of imputation (a spike at 27.32), and HbA1c and
    glucose are recorded at only a few levels.
2.  **Risk factors.** Diabetes is strongly associated with **age, BMI,
    hypertension and heart disease**. In the adjusted logistic model
    (Model A) each extra year of age raises the odds by about 5 % and
    each BMI unit by about 9 %. Hypertension and heart disease each
    roughly **double** the odds, and men have about 35 % higher odds
    than women. Former smokers have the highest *crude* prevalence (about 14 %), but they are also the oldest group: after adjustment, former
    smoking is no longer significant, while current smoking keeps a
    modest effect (OR ≈ 1.24).
3.  **Lab values define the label.** HbA1c above 6.6 % or glucose above
    200 mg/dL always means “diabetes” in this data, so models that
    include these values reach very high discrimination (test AUC ≈ 0.96
    for logistic regression, LASSO and random forest). Those scores
    reflect how the diagnosis was defined, not true early prediction.
4.  **Screening without lab tests** still works reasonably well (test
    AUC ≈ 0.83) using only age, BMI, sex, smoking and comorbidities.
    That is the more realistic use case: deciding who should be tested.
5.  **Statistical vs practical significance.** With about 96,000 records
    almost every test gives p \< 0.001. Effect sizes (Cohen’s d,
    Cramér’s V, η²) put this in proportion: for example, smoking history
    explains only about 5 % of the variance in BMI (η² ≈ 0.05).
6.  **Unsupervised structure.** k-means (k = 3) on age, BMI, HbA1c and
    glucose separates a *young, lean* group, a *middle-aged group with
    low HbA1c* and an *older, heavier group with higher HbA1c and
    glucose*. Almost all diabetic patients fall in the last group (see
    the cluster profile table).

**Limitations.** The data is cross-sectional with no information on its
provenance, so the associations are not causal. The outcome appears to
be derived from the lab values, and ‘No info’ smoking status is common.

``` r
sessionInfo()
```

    ## R version 4.3.3 (2024-02-29)
    ## Platform: x86_64-pc-linux-gnu (64-bit)
    ## Running under: Ubuntu 24.04.5 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0
    ## 
    ## locale:
    ## [1] C
    ## 
    ## time zone: Europe/Paris
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] grid      stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] factoextra_1.0.7     cluster_2.1.6        glmnet_4.1-8         Matrix_1.6-5         randomForest_4.7-1.1
    ##  [6] rpart_4.1.23         caret_6.0-94         lattice_0.22-5       pROC_1.18.5          MASS_7.3-60.0.1     
    ## [11] car_3.1-2            carData_3.0-5        broom_1.0.5          effectsize_0.8.6     rstatix_0.7.2       
    ## [16] vcd_1.4-12           GGally_2.2.1         corrplot_0.92        ggpubr_0.6.0         ggridges_0.5.6      
    ## [21] patchwork_1.2.0      scales_1.3.0         psych_2.4.1          skimr_2.1.5          kableExtra_1.4.0    
    ## [26] knitr_1.45           lubridate_1.9.3      forcats_1.0.0        stringr_1.5.1        dplyr_1.1.4         
    ## [31] purrr_1.0.2          readr_2.1.5          tidyr_1.3.1          tibble_3.2.1         ggplot2_3.4.4       
    ## [36] tidyverse_2.0.0     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] RColorBrewer_1.1-3   rstudioapi_0.15.0    jsonlite_1.8.8       shape_1.4.6          datawizard_0.9.1    
    ##  [6] magrittr_2.0.3       TH.data_1.1-2        estimability_1.4.1   farver_2.1.1         rmarkdown_2.25      
    ## [11] vctrs_0.6.5          base64enc_0.1-3      htmltools_0.5.7      parallelly_1.37.1    plyr_1.8.9          
    ## [16] sandwich_3.1-0       emmeans_1.10.0       zoo_1.8-12           lifecycle_1.0.4      iterators_1.0.14    
    ## [21] pkgconfig_2.0.3      R6_2.5.1             fastmap_1.1.1        future_1.33.1        digest_0.6.34       
    ## [26] colorspace_2.1-0     labeling_0.4.3       fansi_1.0.5          timechange_0.3.0     mgcv_1.9-1          
    ## [31] abind_1.4-5          compiler_4.3.3       proxy_0.4-27         bit64_4.0.5          withr_2.5.0         
    ## [36] backports_1.4.1      ggstats_0.5.1        highr_0.10           ggsignif_0.6.4       lava_1.7.3          
    ## [41] ModelMetrics_1.2.2.2 tools_4.3.3          lmtest_0.9-40        future.apply_1.11.1  nnet_7.3-19         
    ## [46] glue_1.7.0           nlme_3.1-164         reshape2_1.4.4       generics_0.1.3       recipes_1.0.9       
    ## [51] gtable_0.3.4         tzdb_0.4.0           class_7.3-22         data.table_1.14.10   hms_1.1.3           
    ## [56] xml2_1.3.6           utf8_1.2.4           ggrepel_0.9.5        foreach_1.5.2        pillar_1.9.0        
    ## [61] vroom_1.6.5          splines_4.3.3        bit_4.0.5            survival_3.5-8       tidyselect_1.2.0    
    ## [66] svglite_2.1.3        stats4_4.3.3         xfun_0.41            hardhat_1.3.1        timeDate_4032.109   
    ## [71] stringi_1.8.3        yaml_2.3.8           evaluate_0.23        codetools_0.2-19     cli_3.6.2           
    ## [76] xtable_1.8-4         parameters_0.21.5    systemfonts_1.0.5    repr_1.1.6           munsell_0.5.0       
    ## [81] Rcpp_1.0.12          globals_0.16.2       coda_0.19-4.1        parallel_4.3.3       ellipsis_0.3.2      
    ## [86] gower_1.0.1          bayestestR_0.13.1    listenv_0.9.1        viridisLite_0.4.2    mvtnorm_1.2-4       
    ## [91] ipred_0.9-14         e1071_1.7-14         prodlim_2023.08.28   crayon_1.5.2         insight_0.19.8      
    ## [96] rlang_1.1.3          multcomp_1.4-25      mnormt_2.1.1
