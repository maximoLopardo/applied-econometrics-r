# ==============================================================================
# MODULE 1: Exchange Rate Regimes & International Transmission of Business Cycles
# Replication & Diagnostic Extension of Choudhri & Kochin (1980)
# Sample: 8 European Economies vs. U.S. Reference (1928-1932, N = 40)
# ==============================================================================

rm(list = ls())

# Required packages (uncomment once if not installed):
# install.packages(c("lmtest", "car", "sandwich", "tseries"))

library(lmtest)   # Ramsey RESET, Breusch-Pagan, coeftest
library(car)      # VIF and joint linear hypothesis (Wald/F) tests
library(sandwich) # Heteroskedasticity-consistent (HC1) standard errors
library(tseries)  # Jarque-Bera normality test

# ------------------------------------------------------------------------------
# 1. Dataset Construction (League of Nations indices, Base 1929 = 100)
# ------------------------------------------------------------------------------
df <- data.frame(
  obs_id = 1:40,
  Country = rep(c("Spain", "Netherlands", "Belgium", "Italy", "Poland",
                  "Denmark", "Finland", "Norway"), each = 5),
  Year = rep(1928:1932, times = 8),
  YF = c(89.2, 100.0, 98.6, 93.2, 88.4,   # Spain (Flexible)
         97.5, 100.0, 91.4, 79.0, 62.3,   # Netherlands (Gold Standard)
         98.9, 100.0, 88.8, 81.1, 69.1,   # Belgium (Gold Standard)
         91.6, 100.0, 91.9, 77.6, 66.9,   # Italy (Gold Standard)
         100.3, 100.0, 82.0, 69.5, 53.9,  # Poland (Gold Standard)
         93.0, 100.0, 108.0, 100.0, 91.0, # Denmark (Scandinavian)
         102.5, 100.0, 90.8, 80.0, 83.3,  # Finland (Scandinavian)
         89.8, 100.0, 101.0, 78.4, 92.7), # Norway (Scandinavian)
  YUS = rep(c(93.3, 100.0, 80.7, 68.1, 53.8), times = 8),
  PF = c(97.0, 100.0, 99.6, 100.7, 99.4,
         102.5, 100.0, 89.9, 76.5, 64.8,
         99.1, 100.0, 87.4, 73.6, 62.5,
         104.8, 100.0, 89.5, 78.1, 73.0,
         103.8, 100.0, 88.8, 77.5, 68.0,
         101.9, 100.0, 86.1, 75.9, 77.8,
         104.1, 100.0, 91.8, 85.7, 91.8,
         105.4, 100.0, 92.0, 81.9, 81.9),
  PUS = rep(c(101.5, 100.0, 90.7, 76.6, 68.0), times = 8),
  FLEX = rep(c(0, 0, 0, 1, 1), times = 8) # Post-1931 Gold Standard exit indicator
)

# Log-log transformations (elasticity specification)
df$y <- log(df$YF)
df$x <- log(df$YUS)

# Regime group dummies (Base category = Spain, flexible exchange rate)
df$DS <- as.integer(df$Country == "Spain")
df$G  <- as.integer(df$Country %in% c("Netherlands", "Belgium", "Italy", "Poland"))
df$C  <- as.integer(df$Country %in% c("Denmark", "Finland", "Norway"))

# Integrity checks
cat("Total observations:", nrow(df), "| Missing values:", sum(is.na(df)), "\n")
stopifnot(all(df$DS + df$G + df$C == 1))
print(summary(df[, c("YF", "YUS", "PF", "PUS")]))

# ------------------------------------------------------------------------------
# 2. Model 1: Pooled Log-Log OLS (Homogeneous Parameters)
# ------------------------------------------------------------------------------
cat("\n=================== MODEL 1: POOLED OLS ===================\n")
model1 <- lm(y ~ x, data = df)
print(summary(model1))

# ------------------------------------------------------------------------------
# 3. Model 2: Regime Interaction Model & Joint Wald/F Hypothesis Tests
# ------------------------------------------------------------------------------
cat("\n=================== MODEL 2: REGIME INTERACTIONS ===================\n")
model2 <- lm(y ~ x + G + x:G + C + x:C, data = df)
print(summary(model2))

# Group-specific elasticities and 95% confidence intervals (using full covariance matrix)
vcov_m2 <- vcov(model2)
b_m2    <- coef(model2)
t_crit  <- qt(0.975, df = df.residual(model2))

slope_spain <- b_m2["x"]
se_spain    <- sqrt(vcov_m2["x", "x"])

slope_gold  <- b_m2["x"] + b_m2["x:G"]
se_gold     <- sqrt(vcov_m2["x", "x"] + vcov_m2["x:G", "x:G"] + 2 * vcov_m2["x", "x:G"])

slope_scand <- b_m2["x"] + b_m2["x:C"]
se_scand    <- sqrt(vcov_m2["x", "x"] + vcov_m2["x:C", "x:C"] + 2 * vcov_m2["x", "x:C"])

slopes_table <- data.frame(
  Regime   = c("Spain (Flexible)", "Gold Standard (G)", "Scandinavian (C)"),
  Slope    = round(c(slope_spain, slope_gold, slope_scand), 4),
  SE       = round(c(se_spain, se_gold, se_scand), 4),
  CI_Lower = round(c(slope_spain - t_crit * se_spain,
                     slope_gold  - t_crit * se_gold,
                     slope_scand - t_crit * se_scand), 4),
  CI_Upper = round(c(slope_spain + t_crit * se_spain,
                     slope_gold  + t_crit * se_gold,
                     slope_scand + t_crit * se_scand), 4)
)
cat("\nGroup-Specific Transmission Elasticities (95% CI):\n")
print(slopes_table, row.names = FALSE)

# Joint Hypothesis Tests
cat("\nTest 1 — Equal slopes across all three regimes (H0: x:G = 0, x:C = 0):\n")
print(linearHypothesis(model2, c("x:G = 0", "x:C = 0")))

cat("\nTest 2 — Pooled Model 1 vs. Regime Model 2 (H0: G = x:G = C = x:C = 0):\n")
print(linearHypothesis(model2, c("G = 0", "x:G = 0", "C = 0", "x:C = 0")))

cat("\nTest 3 — Gold Standard vs. Scandinavian elasticity (H0: x:G = x:C):\n")
print(linearHypothesis(model2, "x:G = x:C"))

# ------------------------------------------------------------------------------
# 4. Classical Assumptions & Diagnostic Battery (Model 2)
# ------------------------------------------------------------------------------
cat("\n=================== DIAGNOSTICS (MODEL 2) ===================\n")
cat("\nA) Functional Form — Ramsey RESET Test:\n")
print(resettest(model2, power = 2, type = "fitted"))

cat("\nB) Multicollinearity — Variance Inflation Factors (VIF):\n")
print(vif(model2))

cat("\nC) Heteroskedasticity — Breusch-Pagan Test:\n")
print(bptest(model2))

cat("\nD) Robust Inference — White HC1 Standard Errors:\n")
print(coeftest(model2, vcov = vcovHC(model2, type = "HC1")))

cat("\nE) Residual Normality — Jarque-Bera Test:\n")
print(jarque.bera.test(na.omit(resid(model2))))

# ------------------------------------------------------------------------------
# 5. Model 3: 1931-1932 Structural Break Test (Scandinavian Gold Exit)
# ------------------------------------------------------------------------------
cat("\n=================== MODEL 3: STRUCTURAL BREAK (1931-1932) ===================\n")
df$H <- as.integer(df$C == 1 & df$FLEX == 1)

model3 <- lm(y ~ x + G + x:G + C + x:C + H + x:H, data = df)
print(summary(model3))

cat("\nJoint Structural Break Test (H0: H = 0, x:H = 0):\n")
print(linearHypothesis(model3, c("H = 0", "x:H = 0")))

cat("\nSlope-Only Break Test (H0: x:H = 0):\n")
print(linearHypothesis(model3, "x:H = 0"))
```[cite: 35]

