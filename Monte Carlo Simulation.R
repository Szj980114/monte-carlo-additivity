# ============================================================
# Monte Carlo test of additivity for phonological deficits
#
# For each dependent variable (PA, vSTM, RAN), the script:
#   1. Fits an ANCOVA model controlling for age, sex, and IQ
#   2. Computes adjusted means and Cohen's d (vs. controls)
#   3. Simulates Δ = d_RD + d_SD − d_Co-occurring (10,000 iterations)
#   4. Returns Δ, 95% CI, and a two-sided p value
#
# Usage:
#   1. Place the data file (data.xlsx) in the working directory
#   2. Run: source("monte_carlo_additivity.R")
# ============================================================

# ---------- Dependencies ----------
library(readxl)
library(MASS)

# ---------- Configuration ----------
data_file <- "data.xlsx"          # path to the data file
n_iter    <- 10000                # number of Monte Carlo iterations
seed      <- 123                  # random seed for reproducibility

# Dependent variables (main text: PA, vSTM, RAN)
DVs <- c("ZPA", "ZvSTM", "ZRAN")

# ---------- Data ----------
df <- read_excel(data_file, sheet = 1)

# Group: 0 = control, 1 = RD-only, 2 = SD-only, 3 = co-occurring
df$Group <- factor(
  df$Group_1_ZScore,
  levels = c(0, 1, 2, 3),
  labels = c("Control", "RD-only", "SD-only", "Co-occurring")
)
df <- df[!is.na(df$Group), ]

# Coerce numeric columns (listwise deletion is handled by lm())
vars <- c(DVs, "Age", "Sex", "IQ")
for (v in vars) df[[v]] <- as.numeric(df[[v]])

# ---------- Analysis function ----------
run_additivity_test <- function(dv, data) {

  # ANCOVA: dv ~ Group + Age + Sex + IQ
  model <- lm(as.formula(paste(dv, "~ Group + Age + Sex + IQ")), data = data)
  n_eff <- nobs(model)
  sigma <- summary(model)$sigma

  # Adjusted means at mean covariates
  md <- model.frame(model)
  new_data <- data.frame(
    Group = factor(c("Control", "RD-only", "SD-only", "Co-occurring"),
                   levels = levels(data$Group)),
    Age = mean(md$Age),
    Sex = mean(md$Sex),
    IQ  = mean(md$IQ)
  )
  adj_means <- predict(model, newdata = new_data)
  names(adj_means) <- c("Control", "RD-only", "SD-only", "Co-occurring")

  # Cohen's d (vs. controls)
  d_RD <- (adj_means["RD-only"] - adj_means["Control"]) / sigma
  d_SD <- (adj_means["SD-only"] - adj_means["Control"]) / sigma
  d_Co <- (adj_means["Co-occurring"] - adj_means["Control"]) / sigma

  # Group sizes
  n_CT <- sum(md$Group == "Control")
  n_RD <- sum(md$Group == "RD-only")
  n_SD <- sum(md$Group == "SD-only")
  n_Co <- sum(md$Group == "Co-occurring")

  # Standard errors of Cohen's d (Hedges & Olkin, 1985)
  se_RD <- sqrt(1/n_CT + 1/n_RD + d_RD^2 / (2 * (n_CT + n_RD)))
  se_SD <- sqrt(1/n_CT + 1/n_SD + d_SD^2 / (2 * (n_CT + n_SD)))
  se_Co <- sqrt(1/n_CT + 1/n_Co + d_Co^2 / (2 * (n_CT + n_Co)))

  # Covariance matrix (off-diagonal = 1/n_CT: shared control group)
  Sigma <- matrix(c(
    se_RD^2,   1/n_CT,   1/n_CT,
    1/n_CT,    se_SD^2,  1/n_CT,
    1/n_CT,    1/n_CT,   se_Co^2
  ), nrow = 3, byrow = TRUE)

  # Monte Carlo simulation
  set.seed(seed)
  sims <- mvrnorm(n = n_iter, mu = c(d_RD, d_SD, d_Co), Sigma = Sigma)
  delta_sim <- sims[, 1] + sims[, 2] - sims[, 3]

  # Observed Δ, two-sided p, and 95% CI
  obs_delta <- d_RD + d_SD - d_Co
  p_value <- 2 * min(mean(delta_sim >= 0), mean(delta_sim <= 0))
  ci_95 <- quantile(delta_sim, probs = c(0.025, 0.975))

  # Return one row of results
  data.frame(
    DV = dv,
    N = n_eff,
    sigma = round(sigma, 3),
    M_Control = round(adj_means["Control"], 3),
    M_RD = round(adj_means["RD-only"], 3),
    M_SD = round(adj_means["SD-only"], 3),
    M_Co = round(adj_means["Co-occurring"], 3),
    d_RD = round(d_RD, 3),
    d_SD = round(d_SD, 3),
    d_Co = round(d_Co, 3),
    Delta = round(obs_delta, 3),
    CI_low = round(ci_95[1], 3),
    CI_high = round(ci_95[2], 3),
    p = round(p_value, 4)
  )
}

# ---------- Run analysis ----------
results <- do.call(rbind, lapply(DVs, run_additivity_test, data = df))

# Print and save
print(results, row.names = FALSE)
write.csv(results, "results.csv", row.names = FALSE)

# ---------- Session info (for reproducibility) ----------
sessionInfo()