# ==============================================================================
# MODULE 2: Causal Inference & Job Training Impact Evaluation (LaLonde / NSW)
# Part 1: Discrete Choice Models (LPM vs. Logit, Odds Ratios, AME)
# Part 2: Randomized Controlled Trial (RCT) Balance & Causal ATE (jtrain2, N=445)
# Part 3: Observational Regressions & Selection Bias Diagnostics (N=800)
# ==============================================================================

rm(list = ls())

# Required package (uncomment once if not installed):
# install.packages("wooldridge")

library(wooldridge)
data("jtrain2")

# Load observational comparison dataset (run from repository root)
obs_path <- "data/observational_training_sample.csv"
if (!file.exists(obs_path)) {
  obs_path <- "../data/observational_training_sample.csv"
}
df_obs <- read.csv(obs_path)

# ==============================================================================
# PART 1: LINEAR PROBABILITY MODEL (LPM) VS. LOGIT (jtrain2, N = 445)
# ==============================================================================
cat("\n=================== PART 1: LPM VS. LOGIT ===================\n")

# 1a. Linear Probability Model (OLS)
mod_lpm <- lm(unem78 ~ train + age + educ + married, data = jtrain2)
print(summary(mod_lpm))

# 1b. Predicted probabilities range check
pred_lpm <- predict(mod_lpm)
cat(sprintf("\nLPM Predicted Probability Range: [%.4f, %.4f] | Mean: %.4f\n",
            min(pred_lpm), max(pred_lpm), mean(pred_lpm)))

# 1c. Logit Model (Maximum Likelihood)
mod_logit <- glm(unem78 ~ train + age + educ + married,
                 family = binomial(link = "logit"),
                 data = jtrain2)
print(summary(mod_logit))

# McFadden Pseudo-R2
pseudo_r2 <- 1 - (as.numeric(logLik(mod_logit)) /
                  as.numeric(logLik(glm(unem78 ~ 1, family = binomial, data = jtrain2))))
cat(sprintf("McFadden Pseudo-R2: %.4f\n", pseudo_r2))

# 1d. Odds Ratios & Average Marginal Effects (AME)
odds_ratios <- exp(coef(mod_logit))
cat("\nLogit Odds Ratios:\n")
print(round(odds_ratios, 4))

p_hat_logit       <- predict(mod_logit, type = "response")
scale_factor_mean <- mean(p_hat_logit * (1 - p_hat_logit))
ame_logit         <- coef(mod_logit)[-1] * scale_factor_mean

comparison_table <- data.frame(
  Variable = names(ame_logit),
  LPM_Coef = round(coef(mod_lpm)[-1], 4),
  Logit_AME = round(ame_logit, 4)
)
cat("\nLPM vs. Logit Average Marginal Effects:\n")
print(comparison_table, row.names = FALSE)

# 1e. Point Evaluation for a Specific Worker Profile
profile <- data.frame(train = 1, age = 34, educ = 15, married = 1)
prob_profile <- predict(mod_logit, newdata = profile, type = "response")
me_educ_profile <- prob_profile * (1 - prob_profile) * coef(mod_logit)["educ"]

cat(sprintf("\nProfile (train=1, age=34, educ=15, married=1):\n"))
cat(sprintf("  Predicted P(unem78 = 1): %.4f (%.2f%%)\n", prob_profile, prob_profile * 100))
cat(sprintf("  Marginal effect of educ: %+.6f (%+.4f pp)\n", me_educ_profile, me_educ_profile * 100))

# ==============================================================================
# PART 2: RANDOMIZED CONTROLLED TRIAL (RCT) — BALANCE & CAUSAL ATE (N = 445)
# ==============================================================================
cat("\n=================== PART 2: RCT BALANCE & ATE ===================\n")

treat_rct <- subset(jtrain2, train == 1)
ctrl_rct  <- subset(jtrain2, train == 0)
covars    <- c("age", "educ", "married", "re74", "re75")

balance_rct <- do.call(rbind, lapply(covars, function(v) {
  tt <- t.test(jtrain2[[v]] ~ jtrain2$train, var.equal = TRUE)
  data.frame(
    Variable    = v,
    Mean_Treat  = round(mean(treat_rct[[v]]), 3),
    Mean_Ctrl   = round(mean(ctrl_rct[[v]]), 3),
    Diff_T_C    = round(mean(treat_rct[[v]]) - mean(ctrl_rct[[v]]), 3),
    t_stat      = round(-as.numeric(tt$statistic), 3),
    p_value     = round(tt$p.value, 4)
  )
}))
cat("\nPre-Treatment Covariate Balance (RCT, N_T = 185, N_C = 260):\n")
print(balance_rct, row.names = FALSE)

# Experimental ATE on 1978 Unemployment
ate_diff <- mean(treat_rct$unem78) - mean(ctrl_rct$unem78)
cat(sprintf("\nTreated Unemployment: %.2f%% | Control Unemployment: %.2f%% | ATE: %.2f pp\n",
            mean(treat_rct$unem78) * 100, mean(ctrl_rct$unem78) * 100, ate_diff * 100))

mod_rct_ols <- lm(unem78 ~ train, data = jtrain2)
print(summary(mod_rct_ols))

# ==============================================================================
# PART 3: OBSERVATIONAL SAMPLE — SELECTION BIAS DIAGNOSTICS (N = 800)
# ==============================================================================
cat("\n=================== PART 3: OBSERVATIONAL SAMPLE ===================\n")

treat_obs <- subset(df_obs, train == 1)
ctrl_obs  <- subset(df_obs, train == 0)

balance_obs <- do.call(rbind, lapply(covars, function(v) {
  tt <- t.test(df_obs[[v]] ~ df_obs$train, var.equal = TRUE)
  data.frame(
    Variable    = v,
    Mean_Treat  = round(mean(treat_obs[[v]]), 2),
    Mean_Ctrl   = round(mean(ctrl_obs[[v]]), 2),
    Diff_T_C    = round(mean(treat_obs[[v]]) - mean(ctrl_obs[[v]]), 2),
    t_stat      = round(-as.numeric(tt$statistic), 3),
    p_value     = round(tt$p.value, 4)
  )
}))
cat("\nPre-Treatment Covariate Imbalance (Observational, N_T = 367, N_C = 433):\n")
print(balance_obs, row.names = FALSE)

# 3a. Unadjusted OLS on 1978 Earnings
mod_obs_simple <- lm(re78 ~ train, data = df_obs)
cat("\nUnadjusted Observational OLS (re78 ~ train):\n")
print(summary(mod_obs_simple))

# 3b. Controlled OLS on 1978 Earnings
mod_obs_mult <- lm(re78 ~ train + age + educ + married + re74 + re75, data = df_obs)
cat("\nControlled Observational OLS (re78 ~ train + covariates):\n")
print(summary(mod_obs_mult))

bias_drop <- coef(mod_obs_mult)["train"] - coef(mod_obs_simple)["train"]
pct_drop  <- (bias_drop / coef(mod_obs_simple)["train"]) * 100
cat(sprintf("\nCoefficient shift after adding observable controls: %+.2f USD (%.1f%%)\n",
            bias_drop, pct_drop))
