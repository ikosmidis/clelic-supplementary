# Biosa et al. (2020), Tables 3 and 4.
# DOI: 10.3389/fchem.2020.00738

library("brglm2")
library("detectseparation")

base_path <- "."
data_file <- file.path(base_path, "data/Alcohol.txt")

## Using the fork of
## https://github.com/DianaGiurghita/Forensic-Classification
if (!file.exists(data_file)) {
    download.file("https://raw.githubusercontent.com/ikosmidis/Forensic-Classification/master/ForensicApp/Alcohol.txt", data_file)
}

alcohol <- read.table(data_file, header = TRUE)

alcohol$Class <- factor(alcohol$Class)
alcohol_fit <- glm(Class ~ FAEEs + EtG + AST + ALT + GGT + MCV + CDT + BMI,
          data = alcohol, family = binomial)

## Check estimates against Biosa et al. (2020), Tables 3 and 4
biosa_tab3 <- c(-80.353, 30.792, 2.654, -0.127, -0.197, 0.210, 0.055, 0.246, -0.605)
biosa_tab4 <- c(0.171, 3.053, 0.185, 0.118, 0.014, -0.020, -0.057, -1.087, -0.162)

all.equal(biosa_tab3, round(coef(alcohol_fit), 3), check.attributes = FALSE, tolerance = 1e-06)
all.equal(biosa_tab4, round(coef(update(alcohol_fit, method = brglm_fit)), 3), check.attributes = FALSE, tolerance = 1e-06)

## Classify maximum likelihood estimates
update(alcohol_fit, method = detect_separation)
