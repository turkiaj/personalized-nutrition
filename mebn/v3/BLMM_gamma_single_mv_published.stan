// -----------------------------------------------------------------------------
// Effects of Nutrition — Hierarchical Gamma GLMM (identity link)
// -----------------------------------------------------------------------------
// * Likelihood: y_n ~ Gamma(alpha[m], beta_n) with rate beta_n = alpha[m] / mu_n
// * Link: Identity, with E[y_n] = mu_n on the outcome scale.
// * Positivity enforced via smooth softplus around response-specific floors
// * Random effects at subject (s) with Z structure having full cross-response
//   correlation (Cholesky factors).
// * QR reparameterization for fixed effects (no intercept in QR)
// -----------------------------------------------------------------------------

functions {
  // Softplus with scale s > 0 and per-response floor (>0)
  // keeps the implied Gamma mean strictly positive while preserving
  // identity-link behavior away from the floor.
  real softplus_scaled(real x, real s, real floor) {
    return s * log1p_exp((x - floor) / s) + floor;
  }
}

// -----------------------------------------------------------------------------
// DATA
// -----------------------------------------------------------------------------
data {
  int<lower=0> N;                     // number of observations
  int<lower=1> p;                     // number of fixed-effect predictors (incl intercept in X[,1])
  int<lower=1> v;                     // number of responses
  int<lower=1> n_s;                   // number of subjects in data
  int<lower=1> k;                     // number of subject-level predictors (incl intercept in Z[,1])

  int<lower=1,upper=n_s> subject[N];  // subject index per row

  matrix[N, p] X;                     // fixed-effect design (X[,1] is intercept; we drop it in QR)
  matrix[N, k] Z;                     // random-effect design (Z[,1] is subject intercept)

  // Array-of-vectors: one vector of length N per response
  vector[N] Y[v];                     // responses (must be > 0 for Gamma)

  // Per-response floors for clamping mu to maintain positivity of the Gamma rate
  real<lower=0> mu_floor[v];

  // Softness (s) of the softplus: s > 0. Smaller s = tighter clamp near the floor.
  real<lower=0> mu_soft;
}

// -----------------------------------------------------------------------------
// TRANSFORMED DATA
// -----------------------------------------------------------------------------
transformed data {
  // Stacked representation across responses to reuse QR and vectorize the likelihood
  matrix[v * N, v * (p - 1)] XM;      // fixed effects (QR computed here), intercept removed
  matrix[v * N, v * k]       ZM;      // random effects (block-diagonal by response)
  vector[v * N]              Y_stack; // outcomes stacked in same order as XM/ZM rows

  // QR components (thin) and scaling
  matrix[v * N, v * (p - 1)] Q_ast;
  matrix[v * (p - 1), v * (p - 1)] R_ast;
  matrix[v * (p - 1), v * (p - 1)] R_ast_inverse;

  // Build stacked block-diagonal design across responses
  {
    XM = rep_matrix(0, v * N, v * (p - 1));
    ZM = rep_matrix(0, v * N, v * k);
    Y_stack = rep_vector(0, v * N);

    for (m in 1:v) {
      for (n in 1:N) {
        int r = (m - 1) * N + n; // stacked row index
        // Fixed-effects block for response m (drop X intercept column)
        XM[r, (m - 1) * (p - 1) + 1 : m * (p - 1)] = (X[n, 2:p]);
        // Random-effects block for response m
        ZM[r, (m - 1) * k + 1 : m * k] = (Z[n, 1:k]);
        // Outcome
        Y_stack[r] = Y[m][n];
      }
    }
  }

  // QR: thin and scaled (on XM)
  Q_ast         = qr_thin_Q(XM) * sqrt(v * N - 1);
  R_ast         = qr_thin_R(XM) / sqrt(v * N - 1);
  R_ast_inverse = inverse(R_ast);
}

// -----------------------------------------------------------------------------
// PARAMETERS
// -----------------------------------------------------------------------------
parameters {
  // Fixed effects
  vector[v]             beta_Intercept;        // one intercept per response (outside QR)
  vector[v * (p - 1)]   theta_q;               // QR coefficients for X (without intercept)

  // Subject-level random effects (non-centered)
  cholesky_factor_corr[v * k] L_s;             // Cholesky factor of subject ranef correlation
  vector<lower=0>[v * k]      stacked_sigma_b_s;  // subject ranef SDs (half-normal prior)
  vector[v * k]               z_s[n_s];        // standardized subject ranefs

  // Per-response Gamma shape (on log scale for stability)
  vector[v] log_alpha;
}

// -----------------------------------------------------------------------------
// TRANSFORMED PARAMETERS
// -----------------------------------------------------------------------------
transformed parameters {
  vector[v] g_alpha = exp(log_alpha);          // shape parameter on natural scale

  // Subject-level random effects stacked by response
  vector[v * k] b_stack[n_s];
  {
    matrix[v * k, v * k] LsSigma = diag_pre_multiply(stacked_sigma_b_s, L_s);
    for (j in 1:n_s)
      b_stack[j] = LsSigma * z_s[j];
  }
}

// -----------------------------------------------------------------------------
// MODEL
// -----------------------------------------------------------------------------
model {
  // PRIORS ---------------------------------------------------------------
  // Intercepts: robust, weakly-informative. Heavy tails avoid over-shrinkage.
  beta_Intercept ~ student_t(3, 0, 25);

  // Fixed effects on QR-thin X: approx unit-slope prior on original scale.
  theta_q ~ normal(0, 1.5);

  // Subject-level ranef SDs: split intercept vs. other Z columns.
  // Assumption: baselines vary more; slopes are tighter
  for (m in 1:v) {
    int base = (m - 1) * k;
    // intercept term
    stacked_sigma_b_s[base + 1] ~ normal(0, 4.5);
    // other Z columns (if any)
    if (k > 1)
      stacked_sigma_b_s[base + 2 : base + k] ~ normal(0, 1.8);
  }

  // Correlation over subject ranefs: LKJ(1) is uniform on correlation matrices
  L_s ~ lkj_corr_cholesky(1.0);

  // Non-centered base for subject ranefs
  for (j in 1:n_s) z_s[j] ~ normal(0, 1);

  // Gamma shape prior (shared across rows per response)
  // Prior expresses CV around ~9% at alpha ≈ 120, per project consensus.
  log_alpha ~ normal(log(120), 0.35);

  // LIKELIHOOD -----------------------------------------------------------
  {
    vector[v * N] mu;         // linear predictor on outcome scale
    vector[v * N] mu_pos;     // clamped positive means
    vector[v * N] floor_rep;  // per-row replicated floors
    vector[v * N] alpha_rep;  // per-row replicated shape
    vector[v * N] g_beta;     // Gamma rate parameters

    // Fixed effects (QR part)
    mu = Q_ast * theta_q;

    // Add per-response intercepts and subject random effects; replicate α and floor
    {
      int r = 1;
      for (m in 1:v) {
        for (n in 1:N) {
          mu[r] += beta_Intercept[m] + ZM[r] * b_stack[ subject[n] ];
          alpha_rep[r] = g_alpha[m];
          floor_rep[r] = mu_floor[m];
          r += 1;
        }
      }
    }

    // Softplus clamp to ensure μ > 0 (identity link with positivity)
    for (r in 1:(v * N))
      mu_pos[r] = softplus_scaled(mu[r], mu_soft, floor_rep[r]);

    // Shape–rate parameterization
    g_beta = alpha_rep ./ mu_pos;

    // Vectorized Gamma likelihood over stacked rows
    target += gamma_lpdf(Y_stack | alpha_rep, g_beta);
  }
}

// -----------------------------------------------------------------------------
// GENERATED QUANTITIES
// -----------------------------------------------------------------------------
generated quantities {
  // Fixed effects on original X scale (excluding intercept)
  vector[v * (p - 1)] beta_stack = R_ast_inverse * theta_q;
  vector[p - 1] beta[v];               // per-response fixed effects (no intercept)

  // Subject ranef correlation matrix and SDs (for inspection)
  corr_matrix[v * k] C_s = multiply_lower_tri_self_transpose(L_s);
  vector[k] sigma_b_s[v];

  // Posterior predictive draws (no holdout)
  vector[N] Y_rep[v];

  // Convenience unstacked outputs for ranefs
  vector[k] b[n_s, v];                 // subject ranefs per response
  vector[p - 1] personal_effect[n_s, v]; // subject slopes (excl intercept), assumes p-1 == k-1
  vector[k] subject_effects;           // scratch
  real personal_intercept[n_s, v];

  // Unstack fixed effects and SDs
  for (m in 1:v) {
    beta[m] = beta_stack[(m - 1) * (p - 1) + 1 : m * (p - 1)];
    sigma_b_s[m] = stacked_sigma_b_s[(m - 1) * k + 1 : m * k];
  }

  // Posterior predictive (all rows)
  {
    vector[v * N] mu;
    vector[v * N] mu_pos;
    vector[v * N] floor_rep;
    vector[v * N] alpha_rep;
    vector[v * N] g_rate;
    vector[v * N] Y_rep_stack;

    mu = Q_ast * theta_q;

    {
      int r = 1;
      for (m in 1:v) {
        for (n in 1:N) {
          mu[r] += beta_Intercept[m] + ZM[r] * b_stack[ subject[n] ];
          alpha_rep[r] = exp(log_alpha[m]);
          floor_rep[r] = mu_floor[m];
          r += 1;
        }
      }
    }

    for (r in 1:(v * N))
      mu_pos[r] = softplus_scaled(mu[r], mu_soft, floor_rep[r]);

    g_rate = alpha_rep ./ mu_pos;
    for (r in 1:(v * N))
      Y_rep_stack[r] = gamma_rng(alpha_rep[r], g_rate[r]);

    // Unstack by response
    for (m in 1:v)
      for (n in 1:N)
        Y_rep[m][n] = Y_rep_stack[(m - 1) * N + n];
  }

  // Subject-level ranefs per response and derived intercept/effects
  for (m in 1:v) {
    for (j in 1:n_s) {
      b[j, m] = b_stack[j, (m - 1) * k + 1 : m * k];
      subject_effects = b[j, m];
      personal_intercept[j, m] = beta_Intercept[m] + subject_effects[1];
      if (k > 1)  // assumes p - 1 == k - 1 for the next line
        personal_effect[j, m] = beta[m] + subject_effects[2:k];
    }
  }
}
