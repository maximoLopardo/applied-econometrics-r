# Applied Econometrics & Causal Inference in R (FCE-UBA)

![R](https://img.shields.io/badge/R-4.2%2B-1B365D?style=flat-square&logo=r&logoColor=white)
![Econometrics](https://img.shields.io/badge/Methods-OLS%20%7C%20Logit%20%7C%20Wald%20%7C%20RCT-2C5282?style=flat-square)
![Causal Inference](https://img.shields.io/badge/Focus-Causal%20Inference%20%26%20Macro-0F766E?style=flat-square)
![Reproducible](https://img.shields.io/badge/Scripts-100%25%20Reproducible-3B6EA5?style=flat-square)

A consolidated, reproducible applied econometrics portfolio in **R** spanning two core empirical problems: **(1) International Macroeconomics** (do flexible exchange rates insulate economies from external shocks?) and **(2) Microeconometric Causal Inference** (experimental RCT evaluation vs. observational selection bias in job training programs). Developed for *Econometrics I* at the University of Buenos Aires (FCE-UBA).

---

## Module 1: Exchange Rate Regimes & International Business Cycle Transmission

**Script:** [`scripts/01_exchange_rate_transmission.R`](scripts/01_exchange_rate_transmission.R)  
**Empirical Reference:** Choudhri & Kochin (1980), *Journal of Money, Credit and Banking*

### Research Question & Data
Evaluates whether flexible exchange rates insulated small European economies from the Great Depression shock originating in the United States. Uses a balanced panel of **8 European countries over 1928–1932 ($N = 40$, 0 missing values)** with League of Nations industrial production indices (Base 1929 = 100) grouped by exchange rate regime:
- **Spain (Flexible — Base category):** floating exchange rate throughout 1928–1932.
- **Gold Standard ($G$):** Netherlands, Belgium, Italy, Poland (fixed peg to gold/USD).
- **Scandinavian ($C$):** Denmark, Finland, Norway (peg abandoned in 1931).

### Econometric Specification & Key Results
Estimating log-log elasticity models $\ln(YF_{it}) = \beta_0 + \beta_1 \ln(YUS_t) + \delta_0 G_i + \delta_1 x_t G_i + \gamma_0 C_i + \gamma_1 x_t C_i + u_{it}$:

| Model / Regime Group | Transmission Elasticity ($\hat{\beta}$) | Std. Error | 95% Confidence Interval | Model Fit |
| :--- | :---: | :---: | :---: | :---: |
| **Model 1 — Pooled OLS** *(Homogeneous)* | 0.4753*** | 0.0777 | [0.318, 0.633] | $R^2 = 0.496$ ($F = 37.44$) |
| **Model 2 — Spain (Flexible)** | 0.1254 *(n.s.)* | 0.1407 | [−0.160, 0.411] | $R^2 = 0.815$, Adj. $R^2 = 0.788$ |
| **Model 2 — Scandinavian ($C$)** | 0.2089* | 0.0812 | [0.044, 0.374] | $F(5, 34) = 30.01$ |
| **Model 2 — Gold Standard ($G$)** | **0.7626*** | 0.0703 | **[0.620, 0.906]** | *(White HC1 confirms significance)* |
| **Model 3 — 1931–32 Structural Break** | $\hat{\theta}_1 = -0.1221$ *(n.s.)* | — | Joint $F(2, 32) = 2.12$ ($p = 0.137$) | $R^2 = 0.837$, Adj. $R^2 = 0.801$ |

![Exchange Rate Regime Transmission](images/exchange_rate_transmission.png)

### Hypothesis Tests & Classical Diagnostics (Model 2)
- **Joint Wald/F Tests:** Rejects equal transmission slopes across regimes ($F(2, 34) = 16.82$, $p < 0.0001$), confirms superiority over pooled OLS ($F(4, 34) = 14.68$, $p < 0.0001$), and confirms significantly stronger U.S. contagion in Gold Standard countries vs. Scandinavian economies ($F(1, 34) = 26.57$, $p < 0.0001$).
- **Diagnostic Battery:** No rejection of functional form (Ramsey RESET $F = 0.656$, $p = 0.424$), homoskedasticity (Breusch-Pagan $LM = 8.616$, $p = 0.125$), or normality (Jarque-Bera $JB = 2.668$, $p = 0.263$); White **HC1 robust standard errors** preserve all 5% significance conclusions.
- **Methodological Limitations:** Small panel ($N = 40$, $T = 5$), single flexible-regime country (conflating exchange-rate flexibility with Spain-specific fixed effects), and potential serial/cross-sectional error dependence prevent strict causal attribution.

---

## Module 2: Causal Inference & Job Training Evaluation (LaLonde / NSW)

**Script:** [`scripts/02_lalonde_nsw_causal_inference.R`](scripts/02_lalonde_nsw_causal_inference.R)  
**Data:** `wooldridge::jtrain2` ($N = 445$ RCT) + [`data/observational_training_sample.csv`](data/observational_training_sample.csv) ($N = 800$)  
**Empirical Reference:** LaLonde (1986), *The American Economic Review*

### Research Question & Identification Strategy
Evaluates the causal effect of the U.S. **National Supported Work Demonstration (NSW)** job training program on post-program unemployment and earnings, contrasting **Randomized Controlled Trial (RCT)** identification against **non-experimental OLS regressions** subject to selection bias.

### 1. Discrete Choice & RCT Experimental Benchmark (`jtrain2`, $N = 445$)
- **Pre-Treatment Covariate Balance:** All baseline covariates (`age`, `educ`, `married`, `re74`, `re75`) show zero statistically significant differences between Treated ($n = 185$) and Control ($n = 260$) groups ($p$-values from `0.135` to `0.982`), validating random assignment.
- **Causal Impact on 1978 Unemployment (`unem78`):** Full-year unemployment dropped from **35.38%** (Control) to **24.32%** (Treated), yielding an unbiased causal **ATE = −11.06 pp** ($p = 0.0127$).
- **Model Convergence (LPM vs. Logit):** Controlling for `age`, `educ`, and `married`, both linear and non-linear specifications converge tightly:

| Estimator (`unem78`) | `train` Effect | Std. Error | $p$-value | Notes |
| :--- | :---: | :---: | :---: | :--- |
| **RCT Difference in Means / Simple OLS** | **−11.06 pp** | 0.0442 | 0.0127 | Exact causal ATE under randomization |
| **Linear Probability Model (LPM)** | **−11.09 pp** | 0.0445 | 0.0131 | Predictions bounded in `[0.202, 0.402]` |
| **Logit (MLE) — Average Marginal Effect** | **−11.22 pp** | 0.0443 | 0.0113 | $\hat{\beta}_{\text{train}} = -0.5347$; **Odds Ratio = 0.586** (−41.4% odds) |

- **Non-Linearity Verification:** Evaluated at a specific worker profile (`train=1, age=34, educ=15, married=1`), Logit predicts $P(\text{unem78}=1) = 23.52\%$ with a local education marginal effect of `+0.1206 pp` (vs. `+0.1407 pp` sample AME), illustrating the concave scaling factor $\hat{P}(1-\hat{P})$.

### 2. Observational Regressions & Selection Bias Diagnostics ($N = 800$)

![Causal Inference — RCT vs Observational Selection Bias](images/causal_inference_lalonde.png)

- **Severe Pre-Treatment Imbalance:** Unlike the RCT, treated individuals ($n = 367$) in the observational sample started with significantly higher 1975 earnings (**$13,726 vs. $12,148**, $p = 0.0003$) and more schooling (**11.35 vs. 10.77 years**, $p = 0.0012$).
- **Controlled OLS Shift:** Adding observable controls (`age`, `educ`, `married`, `re74`, `re75`) reduces the estimated 1978 earnings premium from **+$3,295.69** ($R^2 = 0.080$) to **+$2,936.65** ($R^2 = 0.140$, **−10.9% drop**).
- **Identification Takeaway (LaLonde Critique):** Standard regression adjustments clean observable disparities but cannot satisfy the **Conditional Independence Assumption (CIA)** in the presence of unobservable confounders (motivation, cognitive ability, social networks). Credible causal estimation in non-experimental settings requires quasi-experimental designs (IV, DiD, RDD, or matching with panel data).

---

## Repository Structure

```text
applied-econometrics-r/
├── README.md
├── .gitignore
├── data/
│   └── observational_training_sample.csv
├── images/
│   ├── exchange_rate_transmission.png
│   └── causal_inference_lalonde.png
└── scripts/
    ├── 01_exchange_rate_transmission.R
    └── 02_lalonde_nsw_causal_inference.R
```

---

## How to Run

1. Clone the repository:
   ```bash
   git clone [https://github.com/maximoLopardo/applied-econometrics-r.git](https://github.com/maximoLopardo/applied-econometrics-r.git)
   cd applied-econometrics-r
   ```
2. Install required R packages (once):
   ```r
   install.packages(c("lmtest", "car", "sandwich", "tseries", "wooldridge"))
   ```
3. Run either module directly from the repository root:
   ```bash
   Rscript scripts/01_exchange_rate_transmission.R
   Rscript scripts/02_lalonde_nsw_causal_inference.R
   ```
