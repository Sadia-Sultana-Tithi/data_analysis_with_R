# Installs every package used by diabetes_analysis.Rmd (run once).
pkgs <- c("tidyverse", "rmarkdown", "knitr", "kableExtra", "skimr", "psych", "scales", "patchwork",
          "ggridges", "ggpubr", "corrplot", "GGally", "vcd", "rstatix", "effectsize", "broom", "car",
          "MASS", "pROC", "caret", "rpart", "randomForest", "glmnet", "cluster", "factoextra")
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing)
message("All packages are installed.")
