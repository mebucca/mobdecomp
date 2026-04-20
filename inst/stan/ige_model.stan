// =============================================================================
// ige_model.stan
// Heteroskedastic IGE model with counterfactual mobility probabilities
// Bucca (2026) — Appendix B
//
// Model:
//   y[i] ~ LogNormal( mu[i], sigma_total[i] )
//
//   mu[i]          = alpha[g] + beta[g] * (log(x[i]) - x_ref_log)
//   sigma[i]       = exp( gamma[g] + lambda[g] * logx_ctr + sigma_disp * z[i] )
//   sigma_total[i] = sqrt( sigma[i]^2 + (logy_sd[i] / sqrt(T_obs[i]))^2 )
//
// The last term is the measurement-error correction for finite income histories
// (set T_obs = large and logy_sd = 0 to ignore).
//
// Groups: g = 1 (reference, group == 0) and g = 2 (focal, group == 1).
// =============================================================================

data {
  int<lower=1>  N;                    // observations
  vector<lower=0>[N] y;               // child income (level scale)
  vector<lower=0>[N] x;               // parental income (level scale)
  array[N] int<lower=0, upper=1> group; // 0 = reference, 1 = focal

  real x_ref_log;                     // log reference point (for centering)
  real<lower=0> epsilon;              // immobility half-width (log scale)

  // Optional measurement-error correction (set logy_sd = 0, T_obs = 1 to skip)
  vector<lower=0>[N] logy_sd;         // within-individual SD of log income
  vector<lower=1>[N] T_obs;           // number of income observations

  // Prediction grid
  int<lower=1>  n_pred;
  vector<lower=0>[n_pred] x_new;
  array[n_pred] int<lower=0, upper=1> group_new;
}

parameters {
  // Population-level means
  real               alpha_mean;
  real<lower=0>      beta_mean;
  real               gamma_mean;
  real               lambda_mean;

  // Between-group standard deviations (half-normal via positivity constraint)
  real<lower=0>  alpha_sd;
  real<lower=0>  beta_sd;
  real<lower=0>  gamma_sd;
  real<lower=0>  lambda_sd;

  // Non-centred deviations (length 2: index 1 = group 0, index 2 = group 1)
  vector[2] alpha_raw;
  vector[2] beta_raw;
  vector[2] gamma_raw;
  vector[2] lambda_raw;

  // Residual dispersion heterogeneity
  real<lower=0> sigma_dispersion;
  vector[N]     sigma_raw;           // individual-level z-scores
}

transformed parameters {
  vector[2] alpha  = alpha_mean  + alpha_sd  * alpha_raw;
  vector[2] beta   = beta_mean   + beta_sd   * beta_raw;
  vector[2] gamma  = gamma_mean  + gamma_sd  * gamma_raw;
  vector[2] lambda = lambda_mean + lambda_sd * lambda_raw;

  vector[N] mu;
  vector[N] sigma_struct;     // structural conditional SD
  vector[N] sigma_total;      // total SD (structural + measurement error)

  for (i in 1:N) {
    int  g        = group[i] + 1;
    real logx_ctr = log(x[i]) - x_ref_log;
    mu[i]           = alpha[g] + beta[g] * logx_ctr;
    sigma_struct[i] = exp(gamma[g] + lambda[g] * logx_ctr
                          + sigma_dispersion * sigma_raw[i]);
    sigma_total[i]  = sqrt(square(sigma_struct[i])
                           + square(logy_sd[i] / sqrt(T_obs[i])));
  }
}

model {
  // ── Priors: population-level means ────────────────────────────────────────
  alpha_mean  ~ normal(0,   0.7);
  beta_mean   ~ normal(0.5, 0.2);    // dominant-hypothesis prior
  gamma_mean  ~ normal(0,   0.7);
  lambda_mean ~ normal(0,   0.2);

  // ── Priors: between-group SDs (implicit half-normal via lower=0) ──────────
  alpha_sd  ~ normal(0, 0.5);
  beta_sd   ~ normal(0, 0.2);
  gamma_sd  ~ normal(0, 0.3);
  lambda_sd ~ normal(0, 0.1);

  // ── Non-centred parameterisation ─────────────────────────────────────────
  alpha_raw  ~ std_normal();
  beta_raw   ~ std_normal();
  gamma_raw  ~ std_normal();
  lambda_raw ~ std_normal();

  // ── Dispersion priors ─────────────────────────────────────────────────────
  sigma_dispersion ~ normal(0, 0.15);
  sigma_raw ~ std_normal();

  // ── Likelihood ────────────────────────────────────────────────────────────
  y ~ lognormal(mu, sigma_total);
}

generated quantities {
  // ── Diagnostics ───────────────────────────────────────────────────────────
  vector[N] log_lik;
  vector[N] y_pred;

  for (i in 1:N) {
    log_lik[i] = lognormal_lpdf(y[i] | mu[i], sigma_total[i]);
    y_pred[i]  = lognormal_rng(mu[i], sigma_total[i]);
  }

  // ── Mobility probabilities at prediction grid ─────────────────────────────
  // up_obs / down_obs / imm_obs  : observed (factual) parameters
  // up_alpha / ...               : alpha-swap counterfactual
  // up_beta  / ...               : beta-swap counterfactual
  // up_sigma / ...               : sigma-swap (gamma + lambda) counterfactual

  vector[n_pred] up_obs;
  vector[n_pred] down_obs;
  vector[n_pred] imm_obs;

  vector[n_pred] up_alpha;
  vector[n_pred] down_alpha;
  vector[n_pred] imm_alpha;

  vector[n_pred] up_beta;
  vector[n_pred] down_beta;
  vector[n_pred] imm_beta;

  vector[n_pred] up_sigma;
  vector[n_pred] down_sigma;
  vector[n_pred] imm_sigma;

  for (j in 1:n_pred) {
    int  g            = group_new[j] + 1;
    int  other        = 3 - g;           // the comparison group
    real logx_ctr     = log(x_new[j]) - x_ref_log;
    real log_x_new    = log(x_new[j]);
    real up_bound     = log_x_new + epsilon;
    real low_bound    = log_x_new - epsilon;

    // Observed parameters
    real mu_obs    = alpha[g]     + beta[g]     * logx_ctr;
    real sigma_obs = exp(gamma[g] + lambda[g]   * logx_ctr);

    up_obs[j]   = 1 - normal_cdf(up_bound  | mu_obs, sigma_obs);
    down_obs[j] =     normal_cdf(low_bound | mu_obs, sigma_obs);
    imm_obs[j]  =     normal_cdf(up_bound  | mu_obs, sigma_obs)
                    - normal_cdf(low_bound | mu_obs, sigma_obs);

    // ── alpha swap ─────────────────────────────────────────────────────────
    real mu_alpha = alpha[other] + beta[g] * logx_ctr;
    up_alpha[j]   = 1 - normal_cdf(up_bound  | mu_alpha, sigma_obs);
    down_alpha[j] =     normal_cdf(low_bound | mu_alpha, sigma_obs);
    imm_alpha[j]  =     normal_cdf(up_bound  | mu_alpha, sigma_obs)
                      - normal_cdf(low_bound | mu_alpha, sigma_obs);

    // ── beta swap ──────────────────────────────────────────────────────────
    real mu_beta = alpha[g] + beta[other] * logx_ctr;
    up_beta[j]   = 1 - normal_cdf(up_bound  | mu_beta, sigma_obs);
    down_beta[j] =     normal_cdf(low_bound | mu_beta, sigma_obs);
    imm_beta[j]  =     normal_cdf(up_bound  | mu_beta, sigma_obs)
                     - normal_cdf(low_bound | mu_beta, sigma_obs);

    // ── sigma swap (gamma + lambda) ────────────────────────────────────────
    real sigma_cf = exp(gamma[other] + lambda[other] * logx_ctr);
    up_sigma[j]   = 1 - normal_cdf(up_bound  | mu_obs, sigma_cf);
    down_sigma[j] =     normal_cdf(low_bound | mu_obs, sigma_cf);
    imm_sigma[j]  =     normal_cdf(up_bound  | mu_obs, sigma_cf)
                      - normal_cdf(low_bound | mu_obs, sigma_cf);
  }
}
