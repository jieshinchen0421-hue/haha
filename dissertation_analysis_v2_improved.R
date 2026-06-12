# install first (only need once)
install.packages("plm")
install.packages("lmtest")
install.packages("sandwich")
install.packages("car")
install.packages("stargazer")

library(plm)
library(lmtest)
library(sandwich)
library(car)
library(stargazer)

# load data
# main sample = all industries (clean_data_all.csv)
# robustness  = excluding financials and utilities (clean_data_excl.csv)
# change the file name below and re-run the whole script for the second sample
df <- read.csv("clean_data_all.csv")
print(nrow(df))
print(length(unique(df$gvkey)))
print(head(df))

# ============ DESCRIPTIVE STATISTICS ============

variables <- c("book_leverage", "rd_intensity", "fempro", "critical_mass",
               "total_directors", "board_independence", "ceo_duality",
               "firm_size", "roa", "mtb", "sales_growth",
               "capex", "surplus_cash", "cash_holdings", "firm_age", "dividend", "director_connectedness")

print(summary(df[variables]))

# correlation
corr_matrix <- round(cor(df[variables], use = "complete.obs"), 3)
print(corr_matrix)
write.csv(corr_matrix, "correlation_matrix.csv")

# ============ DATA PREPARATION ============

controls <- c("total_directors", "board_independence", "ceo_duality",
              "firm_size", "roa", "mtb", "sales_growth",
              "capex", "surplus_cash", "cash_holdings", "firm_age", "dividend", "director_connectedness")

df_original <- df

df <- na.omit(df[, c("gvkey", "year", "sic", "book_leverage", "rd_intensity",
                      "fempro", "critical_mass", "fempro_iv", "cm_iv",
                      controls)])

print(nrow(df))
print(length(unique(df$gvkey)))
cat("dropped rows:", nrow(df_original) - nrow(df), "\n")

# panel data format
pdata <- pdata.frame(df, index = c("gvkey", "year"))

# ============ DESCRIPTIVE STATISTICS BY YEAR ============
cat("\n=== DESCRIPTIVE STATS BY YEAR ===\n")
print(aggregate(df[, c("book_leverage", "rd_intensity", "fempro", "critical_mass")], 
                by = list(year = df$year), FUN = mean, na.rm = TRUE))

# ============ FORMULAS ============

# OLS formulas (year fixed effects via factor(year), no firm FE)
f1_ols <- book_leverage ~ fempro + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year)

f2_ols <- book_leverage ~ critical_mass + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year)

f3_ols <- rd_intensity ~ fempro + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year)

f4_ols <- rd_intensity ~ critical_mass + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year)

# FE formulas (firm + year FE handled by effect = "twoways")
f1 <- book_leverage ~ fempro + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness

f2 <- book_leverage ~ critical_mass + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness

f3 <- rd_intensity ~ fempro + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness

f4 <- rd_intensity ~ critical_mass + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness

# IV-FE formulas (CORRECTED: effect = "twoways" for both firm and year FE)
# instrument for fempro = industry-year average of fempro (leave-one-out, 2-digit SIC)
# instrument for critical_mass = industry-year average of critical_mass
f1_iv <- book_leverage ~ fempro + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year) |
  fempro_iv + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year)

f2_iv <- book_leverage ~ critical_mass + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year) |
  cm_iv + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year)

f3_iv <- rd_intensity ~ fempro + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year) |
  fempro_iv + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year)

f4_iv <- rd_intensity ~ critical_mass + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year) |
  cm_iv + total_directors + board_independence +
  ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness + factor(year)

# Dynamic GMM formulas (Blundell-Bond system GMM, like xtabond2 in Stata)
# transformation = "ld" uses both level and difference equations (system GMM)
# collapse = TRUE limits instrument proliferation (Roodman 2009), like xtabond2's collapse option
# lag(y, 2:4) = lags 2, 3, and 4 of the dependent variable (as GMM instruments, deeper lags all exogenous)
# NOTE: All lagged variables use 2:4 consistently across all models
f1_gmm <- book_leverage ~ lag(book_leverage, 2:4) + fempro + total_directors +
  board_independence + ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness |
  lag(book_leverage, 2:4)

f2_gmm <- book_leverage ~ lag(book_leverage, 2:4) + critical_mass + total_directors +
  board_independence + ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness |
  lag(book_leverage, 2:4)

f3_gmm <- rd_intensity ~ lag(rd_intensity, 2:4) + fempro + total_directors +
  board_independence + ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness |
  lag(rd_intensity, 2:4)

f4_gmm <- rd_intensity ~ lag(rd_intensity, 2:4) + critical_mass + total_directors +
  board_independence + ceo_duality + firm_size + roa + mtb + sales_growth +
  capex + surplus_cash + cash_holdings + firm_age + dividend + director_connectedness |
  lag(rd_intensity, 2:4)


# ============ HAUSMAN TEST (FE vs RE, justification for FE) ============

cat("\n========== HAUSMAN TEST (Model 1) ==========\n")
fe_test_1 <- plm(f1, data = pdata, model = "within", effect = "twoways")
re_test_1 <- plm(f1, data = pdata, model = "random")
print(phtest(fe_test_1, re_test_1))

cat("\n========== HAUSMAN TEST (Model 2) ==========\n")
fe_test_2 <- plm(f2, data = pdata, model = "within", effect = "twoways")
re_test_2 <- plm(f2, data = pdata, model = "random")
print(phtest(fe_test_2, re_test_2))

cat("\n========== HAUSMAN TEST (Model 3) ==========\n")
fe_test_3 <- plm(f3, data = pdata, model = "within", effect = "twoways")
re_test_3 <- plm(f3, data = pdata, model = "random")
print(phtest(fe_test_3, re_test_3))

cat("\n========== HAUSMAN TEST (Model 4) ==========\n")
fe_test_4 <- plm(f4, data = pdata, model = "within", effect = "twoways")
re_test_4 <- plm(f4, data = pdata, model = "random")
print(phtest(fe_test_4, re_test_4))


# ============ Model 1: fempro -> book_leverage ============

cat("\n========== MODEL 1: fempro -> book_leverage ==========\n")

# (1) OLS
cat("\n--- OLS (Model 1) ---\n")
ols_f1 <- lm(f1_ols, data = df)
print(coeftest(ols_f1, vcov = vcovHC(ols_f1, type = "HC3")))
cat("N =", nobs(ols_f1), "\n")
cat("R-squared =", summary(ols_f1)$r.squared, "\n")
cat("Adj R-squared =", summary(ols_f1)$adj.r.squared, "\n")

# VIF check for OLS
cat("\n--- Multicollinearity Check (VIF) for OLS Model 1 ---\n")
print(vif(ols_f1))

# (2) FE
cat("\n--- FE (Model 1) ---\n")
fe_f1 <- plm(f1, data = pdata, model = "within", effect = "twoways")
print(coeftest(fe_f1, vcov = vcovHC(fe_f1, type = "HC3", cluster = "group")))
cat("N =", nobs(fe_f1), "\n")
cat("R-squared (within) =", summary(fe_f1)$r.squared[1], "\n")

# (3) IV-FE (FIXED: effect = "twoways" to include year FE)
cat("\n--- IV-FE (Model 1, CORRECTED with twoways FE) ---\n")
iv_f1 <- plm(f1_iv, data = pdata, model = "within", effect = "twoways")
print(coeftest(iv_f1, vcov = vcovHC(iv_f1, type = "HC3", cluster = "group")))
cat("N =", nobs(iv_f1), "\n")
cat("R-squared (within) =", summary(iv_f1)$r.squared[1], "\n")

# (4) Dynamic GMM (Blundell-Bond system GMM, two-step, with time dummies)
# summary includes Sargan/Hansen test and AR(1)/AR(2) tests
cat("\n--- Dynamic GMM (Model 1) ---\n")
gmm_f1 <- pgmm(f1_gmm, data = pdata, effect = "twoways", model = "twosteps",
               transformation = "ld", collapse = TRUE)
print(summary(gmm_f1, robust = TRUE))


# ============ Model 2: critical_mass -> book_leverage ============

cat("\n========== MODEL 2: critical_mass -> book_leverage ==========\n")

cat("\n--- OLS (Model 2) ---\n")
ols_f2 <- lm(f2_ols, data = df)
print(coeftest(ols_f2, vcov = vcovHC(ols_f2, type = "HC3")))
cat("N =", nobs(ols_f2), "\n")
cat("R-squared =", summary(ols_f2)$r.squared, "\n")
cat("Adj R-squared =", summary(ols_f2)$adj.r.squared, "\n")

cat("\n--- Multicollinearity Check (VIF) for OLS Model 2 ---\n")
print(vif(ols_f2))

cat("\n--- FE (Model 2) ---\n")
fe_f2 <- plm(f2, data = pdata, model = "within", effect = "twoways")
print(coeftest(fe_f2, vcov = vcovHC(fe_f2, type = "HC3", cluster = "group")))
cat("N =", nobs(fe_f2), "\n")
cat("R-squared (within) =", summary(fe_f2)$r.squared[1], "\n")

cat("\n--- IV-FE (Model 2, CORRECTED with twoways FE) ---\n")
iv_f2 <- plm(f2_iv, data = pdata, model = "within", effect = "twoways")
print(coeftest(iv_f2, vcov = vcovHC(iv_f2, type = "HC3", cluster = "group")))
cat("N =", nobs(iv_f2), "\n")
cat("R-squared (within) =", summary(iv_f2)$r.squared[1], "\n")

cat("\n--- Dynamic GMM (Model 2) ---\n")
gmm_f2 <- pgmm(f2_gmm, data = pdata, effect = "twoways", model = "twosteps",
               transformation = "ld", collapse = TRUE)
print(summary(gmm_f2, robust = TRUE))


# ============ Model 3: fempro -> rd_intensity ============

cat("\n========== MODEL 3: fempro -> rd_intensity ==========\n")

cat("\n--- OLS (Model 3) ---\n")
ols_f3 <- lm(f3_ols, data = df)
print(coeftest(ols_f3, vcov = vcovHC(ols_f3, type = "HC3")))
cat("N =", nobs(ols_f3), "\n")
cat("R-squared =", summary(ols_f3)$r.squared, "\n")
cat("Adj R-squared =", summary(ols_f3)$adj.r.squared, "\n")

cat("\n--- Multicollinearity Check (VIF) for OLS Model 3 ---\n")
print(vif(ols_f3))

cat("\n--- FE (Model 3) ---\n")
fe_f3 <- plm(f3, data = pdata, model = "within", effect = "twoways")
print(coeftest(fe_f3, vcov = vcovHC(fe_f3, type = "HC3", cluster = "group")))
cat("N =", nobs(fe_f3), "\n")
cat("R-squared (within) =", summary(fe_f3)$r.squared[1], "\n")

cat("\n--- IV-FE (Model 3, CORRECTED with twoways FE) ---\n")
iv_f3 <- plm(f3_iv, data = pdata, model = "within", effect = "twoways")
print(coeftest(iv_f3, vcov = vcovHC(iv_f3, type = "HC3", cluster = "group")))
cat("N =", nobs(iv_f3), "\n")
cat("R-squared (within) =", summary(iv_f3)$r.squared[1], "\n")

cat("\n--- Dynamic GMM (Model 3) ---\n")
gmm_f3 <- pgmm(f3_gmm, data = pdata, effect = "twoways", model = "twosteps",
               transformation = "ld", collapse = TRUE)
print(summary(gmm_f3, robust = TRUE))


# ============ Model 4: critical_mass -> rd_intensity ============

cat("\n========== MODEL 4: critical_mass -> rd_intensity ==========\n")

cat("\n--- OLS (Model 4) ---\n")
ols_f4 <- lm(f4_ols, data = df)
print(coeftest(ols_f4, vcov = vcovHC(ols_f4, type = "HC3")))
cat("N =", nobs(ols_f4), "\n")
cat("R-squared =", summary(ols_f4)$r.squared, "\n")
cat("Adj R-squared =", summary(ols_f4)$adj.r.squared, "\n")

cat("\n--- Multicollinearity Check (VIF) for OLS Model 4 ---\n")
print(vif(ols_f4))

cat("\n--- FE (Model 4) ---\n")
fe_f4 <- plm(f4, data = pdata, model = "within", effect = "twoways")
print(coeftest(fe_f4, vcov = vcovHC(fe_f4, type = "HC3", cluster = "group")))
cat("N =", nobs(fe_f4), "\n")
cat("R-squared (within) =", summary(fe_f4)$r.squared[1], "\n")

cat("\n--- IV-FE (Model 4, CORRECTED with twoways FE) ---\n")
iv_f4 <- plm(f4_iv, data = pdata, model = "within", effect = "twoways")
print(coeftest(iv_f4, vcov = vcovHC(iv_f4, type = "HC3", cluster = "group")))
cat("N =", nobs(iv_f4), "\n")
cat("R-squared (within) =", summary(iv_f4)$r.squared[1], "\n")

cat("\n--- Dynamic GMM (Model 4) ---\n")
gmm_f4 <- pgmm(f4_gmm, data = pdata, effect = "twoways", model = "twosteps",
               transformation = "ld", collapse = TRUE)
print(summary(gmm_f4, robust = TRUE))

cat("\n========== DIAGNOSTIC SUMMARY TABLE ==========\n")
diagnostic_summary <- data.frame(
  Model = c("Model 1", "Model 2", "Model 3", "Model 4"),
  N_OLS = c(nobs(ols_f1), nobs(ols_f2), nobs(ols_f3), nobs(ols_f4)),
  N_FE = c(nobs(fe_f1), nobs(fe_f2), nobs(fe_f3), nobs(fe_f4)),
  N_IV_FE = c(nobs(iv_f1), nobs(iv_f2), nobs(iv_f3), nobs(iv_f4)),
  R2_OLS = round(c(summary(ols_f1)$r.squared, summary(ols_f2)$r.squared, 
                   summary(ols_f3)$r.squared, summary(ols_f4)$r.squared), 4),
  R2_FE = round(c(summary(fe_f1)$r.squared[1], summary(fe_f2)$r.squared[1],
                  summary(fe_f3)$r.squared[1], summary(fe_f4)$r.squared[1]), 4),
  R2_IV_FE = round(c(summary(iv_f1)$r.squared[1], summary(iv_f2)$r.squared[1],
                     summary(iv_f3)$r.squared[1], summary(iv_f4)$r.squared[1]), 4)
)
print(diagnostic_summary)
write.csv(diagnostic_summary, "diagnostic_summary.csv", row.names = FALSE)

cat("\ndone!\n")

# ============ JOURNAL-STYLE TABLES WITH STARGAZER ============
# outputs HTML files that can be opened directly in Word
# note: stargazer does not support pgmm, so the GMM column is added manually
# important: robust SEs must be passed explicitly, otherwise stargazer shows non-robust ones

cat("\n========== GENERATING STARGAZER TABLES ==========\n")

se_ols_f1 <- sqrt(diag(vcovHC(ols_f1, type = "HC3")))
se_fe_f1  <- sqrt(diag(vcovHC(fe_f1, type = "HC3", cluster = "group")))
se_iv_f1  <- sqrt(diag(vcovHC(iv_f1, type = "HC3", cluster = "group")))
stargazer(ols_f1, fe_f1, iv_f1,
          se = list(se_ols_f1, se_fe_f1, se_iv_f1),
          column.labels = c("OLS", "FE", "IV-FE"),
          omit = "factor\\(year\\)",
          add.lines = list(c("Firm FE", "No", "Yes", "Yes"),
                           c("Year FE", "Yes", "Yes", "Yes")),
          dep.var.labels = "Book Leverage",
          title = "Table 1: Female Proportion and Book Leverage",
          type = "html", out = "table_f1.html")

se_ols_f2 <- sqrt(diag(vcovHC(ols_f2, type = "HC3")))
se_fe_f2  <- sqrt(diag(vcovHC(fe_f2, type = "HC3", cluster = "group")))
se_iv_f2  <- sqrt(diag(vcovHC(iv_f2, type = "HC3", cluster = "group")))
stargazer(ols_f2, fe_f2, iv_f2,
          se = list(se_ols_f2, se_fe_f2, se_iv_f2),
          column.labels = c("OLS", "FE", "IV-FE"),
          omit = "factor\\(year\\)",
          add.lines = list(c("Firm FE", "No", "Yes", "Yes"),
                           c("Year FE", "Yes", "Yes", "Yes")),
          dep.var.labels = "Book Leverage",
          title = "Table 2: Critical Mass and Book Leverage",
          type = "html", out = "table_f2.html")

se_ols_f3 <- sqrt(diag(vcovHC(ols_f3, type = "HC3")))
se_fe_f3  <- sqrt(diag(vcovHC(fe_f3, type = "HC3", cluster = "group")))
se_iv_f3  <- sqrt(diag(vcovHC(iv_f3, type = "HC3", cluster = "group")))
stargazer(ols_f3, fe_f3, iv_f3,
          se = list(se_ols_f3, se_fe_f3, se_iv_f3),
          column.labels = c("OLS", "FE", "IV-FE"),
          omit = "factor\\(year\\)",
          add.lines = list(c("Firm FE", "No", "Yes", "Yes"),
                           c("Year FE", "Yes", "Yes", "Yes")),
          dep.var.labels = "R&D Intensity",
          title = "Table 3: Female Proportion and R&D Intensity",
          type = "html", out = "table_f3.html")

se_ols_f4 <- sqrt(diag(vcovHC(ols_f4, type = "HC3")))
se_fe_f4  <- sqrt(diag(vcovHC(fe_f4, type = "HC3", cluster = "group")))
se_iv_f4  <- sqrt(diag(vcovHC(iv_f4, type = "HC3", cluster = "group")))
stargazer(ols_f4, fe_f4, iv_f4,
          se = list(se_ols_f4, se_fe_f4, se_iv_f4),
          column.labels = c("OLS", "FE", "IV-FE"),
          omit = "factor\\(year\\)",
          add.lines = list(c("Firm FE", "No", "Yes", "Yes"),
                           c("Year FE", "Yes", "Yes", "Yes")),
          dep.var.labels = "R&D Intensity",
          title = "Table 4: Critical Mass and R&D Intensity",
          type = "html", out = "table_f4.html")

cat("tables saved!\n")
