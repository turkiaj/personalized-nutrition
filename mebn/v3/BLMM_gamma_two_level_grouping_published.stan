// -----------------------------------------------------------------------------
// Dialysis Nutrition Effects — Two-level Hierarchical Gamma GLMM (Identity link)
// -----------------------------------------------------------------------------
// * Likelihood:   y_n ~ Gamma(alpha[m], beta_n) with rate beta_n = alpha[m] / mu_n
// * Link: Identity, so E[y_n] = mu_n on the outcome scale.
// * Positivity: Gamma requires mu_n > 0. We enforce this with a smooth
//   softplus transform around a small response-specific floor:
//
//       mu_pos = mu_floor[m] + mu_soft * log1p_exp((mu - mu_floor[m]) / mu_soft)
//
//   • mu_floor[m] > 0 keeps rates valid.
//   • mu_soft > 0 sets transition sharpness.
//   • For large mu, mu_pos ≈ mu (identity preserved).
//   • For small mu, mu_pos ≈ mu_floor[m] (bounded away from 0).
//
//   This smooth positivity transform avoids hard truncation, maintains
//   the identity link, and yields well-behaved posterior geometry for HMC.
// * Random effects at: group (g) and subject (s), sharing the same Z structure,
//   with full cross-response correlation (via Cholesky factors).
// * QR reparameterization for fixed effects (without intercept) to improve
//   geometry; intercept kept outside QR in beta_Intercept.
//
// -----------------------------------------------------------------------------

data {
  int<lower=0> N;                     // number of observations (train + holdout)
  int<lower=0> NH;                    // number of holdout observations
  int<lower=1> p;                     // number of fixed-effect predictors (incl intercept in X[,1])
  int<lower=1> v;                     // number of responses
  int<lower=1> n_g;                   // number of groups in data
  int<lower=1> n_s;                   // number of subjects in data
  int<lower=1> k;                     // number of personal predictors (incl intercept in Z[,1])

  int<lower=1,upper=n_g> group[N];    // group index per row
  int<lower=1,upper=n_s> subject[N];  // subject index per row
  int<lower=1,upper=n_g> group_for_subject[n_s]; // subject-group mapping

  matrix[N, p] X;                     // fixed-effect design (X[,1] is intercept; we drop it in QR)
  matrix[N, k] Z;                     // random-effect design (Z[,1] is intercept for g/s levels)

  // Array-of-vectors: one vector of length N per response
  vector[N] Y[v];                     // responses (must be > 0 for Gamma; no transform applied)

  // for Gamma model runs keep offset = 0 (no linear transform)
  real offset;

  // Per-response floors for clamping mu to maintain positivity of the Gamma rate
  // Choose floors in domain units; these can vary by response.
  real<lower=0> mu_floor[v];

  // Softness (s) of the softplus: s > 0. Smaller s = tighter clamp near the floor.
  // Recommended to set relative to the typical scale of Y (e.g., ~5–10% of a
  // clinically small but non-zero mean), tuned in R and passed as data.
  real<lower=0> mu_soft;

  // Marks if a row is held out (1) or used for training (0)
  int<lower=0,upper=1> holdout[N];
}

transformed data {
  // We work on a "stacked" training-only representation across responses
  // to reuse QR and vectorized likelihood efficiently.
  int n_tr = N - NH;

  // Block-diagonalized (by response) design matrices for training rows only,
  // with intercept column removed from X and handled separately:
  matrix[v * n_tr, v * (p - 1)] XM_t;    // fixed effects (QR is computed here)
  matrix[v * n_tr, v * k]       ZM_t;    // random effects (same block-diagonal structure)

  // Training responses stacked in the same order as rows of XM_t/ZM_t
  vector[v * n_tr] Y_t;

  // Helper to replicate `offset` across the stacked rows (no-op when offset=0)
  matrix[v * n_tr, v] I;
  vector[v * n_tr] linear_transformation;

  // QR reparameterization components (thin) and their scaling:
  // We follow the common trick Q_ast = Q * sqrt(N-1), R_ast = R / sqrt(N-1),
  // which makes a N(0,1) prior on theta_q approximately a unit-slope prior
  // on original (non-standardized) columns. See prior comment on theta_q.
  matrix[v * n_tr, v * (p - 1)] Q_ast;
  matrix[v * (p - 1), v * (p - 1)] R_ast;
  matrix[v * (p - 1), v * (p - 1)] R_ast_inverse;

  // Map training row index (1..n_tr) → original row index (1..N)
  int idx_tr[n_tr];
  {
    int jj = 1;
    for (n in 1:N) {
      if (holdout[n] == 0) {
        idx_tr[jj] = n;
        jj += 1;
      }
    }
  }

  // Initialize block structures
  I     = rep_matrix(0, v * n_tr, v);
  XM_t  = rep_matrix(0, v * n_tr, v * (p - 1));
  ZM_t  = rep_matrix(0, v * n_tr, v * k);

  // Fill block-diagonal stacks by response
  {
    int t = 1;
    for (m in 1:v) {
      for (n in 1:N) {
        if (holdout[n] == 0) {
          // Builds an [v*n_tr × v] indicator so I * rep_vector(offset, v)
          // replicates offset per response block (no-op when offset=0).
          I[t, m] = 1;

          // Fixed effects (drop intercept column X[,1]; it is modeled by beta_Intercept)
          XM_t[t, (m - 1) * (p - 1) + 1 : m * (p - 1)] = X[n, 2:p];

          // Random effects use the same block-diagonal pattern; Z includes its own intercept
          ZM_t[t, (m - 1) * k + 1 : m * k] = Z[n, 1:k];

          // Apply any linear offset here (for Gamma runs we pass offset=0)
          Y_t[t] = Y[m][n] + offset;

          t += 1;
        }
      }
    }
  }

  // linear_transformation is simply a replicated offset vector (all zeros here)
  linear_transformation = I * rep_vector(offset, v);

  // QR: thin and scaled
  Q_ast         = qr_thin_Q(XM_t) * sqrt(v * n_tr - 1);
  R_ast         = qr_thin_R(XM_t) / sqrt(v * n_tr - 1);
  R_ast_inverse = inverse(R_ast);
}

parameters {
  // All parameters are vectorized across responses where applicable.
  // Fixed effects:
  vector[v]          beta_Intercept;     // one intercept per response (outside QR)
  vector[v * (p - 1)] theta_q;           // QR coefficients for X (without intercept)

  // Group-level random effects:
  cholesky_factor_corr[v * k] L_g;       // Cholesky factor of group ranef correlation
  vector<lower=0>[v * k]       stacked_sigma_b_g;  // group ranef SDs (half-normal prior)
  vector[v * k]                z_g[n_g];           // standard-normal base variables

  // Subject-level random effects:
  cholesky_factor_corr[v * k] L_s;       // Cholesky factor of subject ranef correlation
  vector<lower=0>[v * k]       stacked_sigma_b_s;  // subject ranef SDs (half-normal prior)
  vector[v * k]                z_s[n_s];           // standard-normal base variables

  // Gamma shape (alpha) per response, on log scale to enforce positivity
  vector[v] log_alpha;
}

transformed parameters {
  // Convenience transforms and stacked random effects
  vector[v]   g_alpha;                 // shape α for each response (positive)
  vector[v*k] b_stack[n_s];            // subject effects stacked across responses
  vector[v*k] g_stack[n_g];            // group effects   stacked across responses

  // Build random effects with scale (sigma) and correlation (L)
  {
    // diag_pre_multiply(sigma, L) yields tau * L (where tau = diag(sigma))
    matrix[v * k, v * k] Lambda_g = diag_pre_multiply(stacked_sigma_b_g, L_g);
    matrix[v * k, v * k] Lambda_s = diag_pre_multiply(stacked_sigma_b_s, L_s);

    for (j in 1:n_s)
      b_stack[j] = Lambda_s * z_s[j];

    for (j in 1:n_g)
      g_stack[j] = Lambda_g * z_g[j];
  }

  // Shape parameter on natural scale
  g_alpha = exp(log_alpha);
}

model {
  // ---------------------------------------------------------------------------
  // PRIORS 
  // ---------------------------------------------------------------------------

  // Intercepts: robust, weakly-informative. Heavy tails avoid over-shrinkage.
  beta_Intercept ~ student_t(3, 0, 25);   // Gelman-style robust baseline
  
  // Fixed effects on QR-thin X: approx unit-slope prior on original scale.
  // Stan UG: with QR and no strong location prior, weak N(0,·) priors are recommended.
  theta_q ~ normal(0, 1.5);
  
  // Random-effect SDs (half-normal via <lower=0>): split intercept vs. slopes.
  // Rationale: baselines vary more; slopes tighter to keep Var(mu) in check,
  // especially with only 2 repeats/subject (non-centered helps, but priors carry load).
  for (m in 1:v) {
    int base = (m - 1) * k;
  
    // group level: more information and so a bit wider on slopes
    stacked_sigma_b_g[base + 1] ~ normal(0, 4.0);          // intercept
    if (k > 1)
      stacked_sigma_b_g[base + 2 : base + k] ~ normal(0, 1.5);  // slopes (was 1.2)
  
    // subject level: very sparse (2 obs) and so more regularization on slopes
    stacked_sigma_b_s[base + 1] ~ normal(0, 4.0);          // intercept
    if (k > 1)
      stacked_sigma_b_s[base + 2 : base + k] ~ normal(0, 1.0);  // slopes (was 1.2)
  }
  
  // Correlation priors (Cholesky): weakly skeptical overall; more skeptical where data are sparse.
  L_g ~ lkj_corr_cholesky(2);   // default weak skepticism for group correlations
  L_s ~ lkj_corr_cholesky(3);   // stronger skepticism for subject correlations
  
  // Non-centered base normals (good geometry with sparse panels).
  for (j in 1:n_g) z_g[j] ~ normal(0, 1);
  for (j in 1:n_s) z_s[j] ~ normal(0, 1);
  
  // Observation model: allow modest overdispersion when data want it.
  // CV(Gamma) = 1/sqrt(alpha); this prior implies ~6–15% CV a priori (95% α ≈ 45–320).
  log_alpha ~ normal(log(120), 0.50);

  // ---------------------------------------------------------------------------
  // LIKELIHOOD
  // ---------------------------------------------------------------------------
  {
    vector[v * (N - NH)] mu;        // linear predictor (unclamped)
    vector[v * (N - NH)] mu_pos;    // clamped to positive via softplus
    vector[v * (N - NH)] g_beta;    // Gamma rate = alpha / mu_pos
    vector[v * (N - NH)] alpha_rep; // α replicated per row (no large I * α)
    vector[v * (N - NH)] floor_rep; // floors replicated per row
    int vn = 1;

    // Start from fixed effects (QR part) and any linear offset (offset=0 for gamma)
    mu = linear_transformation + Q_ast * theta_q;

    // Add per-response intercepts and random effects; replicate α and floor
    vn = 1;
    for (m in 1:v) {
      for (n in 1:(N - NH)) {
        int nn = idx_tr[n];
        mu[vn] += beta_Intercept[m]
                  + ZM_t[vn] * g_stack[group[nn]]
                  + ZM_t[vn] * b_stack[subject[nn]];
        alpha_rep[vn] = g_alpha[m];
        floor_rep[vn] = mu_floor[m];
        vn += 1;
      }
    }

    // ---- Softplus "clamp" to ensure μ > 0 (identity link with positivity) ----
    // mu_pos = floor + softplus(mu - floor; mu_soft)
    // * Guarantees mu_pos >= floor (strictly > floor).
    // * Smooth and monotone (no kinks); mu_soft controls transition sharpness.
    // * Keeps model on the identity link (no log-link), while maintaining
    //   positivity required by the Gamma rate parameterization.
    mu_pos = mu_soft * log1p_exp((mu - floor_rep) / mu_soft) + floor_rep;

    // Rate parameter (shape-rate parameterization in Stan)
    g_beta = alpha_rep ./ mu_pos;

    // Vectorized Gamma likelihood over stacked training rows
    target += gamma_lpdf(Y_t | alpha_rep, g_beta);
  }
}

generated quantities {
  // For posterior inspection, posterior predictive checks, and unstacked views
  vector[v * (p - 1)] beta_stack;    // fixed effects on original X scale (excluding intercept)
  corr_matrix[v * k] C_g;            // group ranef correlation matrix
  corr_matrix[v * k] C_s;            // subject ranef correlation matrix

  // Posterior predictive draws for training rows (per response)
  vector[N - NH] Y_rep[v];

  // Convenience unstacked outputs
  vector[p - 1] beta[v];             // per-response fixed effects (no intercept)
  vector[k]     g[n_g, v];           // group ranefs per response
  vector[k]     b[n_s, v];           // subject ranefs per response

  vector[k]     group_effects;       // scratch
  vector[k - 1] group_effect[n_g, v];
  real          group_intercept[n_g, v];

  vector[k - 1] personal_effect[n_s, v];
  real          personal_intercept[n_s, v];

  vector[k]     sigma_b_g[v];        // ranef SDs unstacked by response
  vector[k]     sigma_b_s[v];

  // Correlation matrices from Cholesky factors
  C_g = multiply_lower_tri_self_transpose(L_g);
  C_s = multiply_lower_tri_self_transpose(L_s);

  // Recover fixed effects on original X scale (inverse of R_ast)
  beta_stack = R_ast_inverse * theta_q;

  // Posterior predictive generation (training rows only)
  {
    real   Y_rep_stack[v * (N - NH)];   // scalar RNG buffer
    vector[v * (N - NH)] mu_hat;        // unclamped predictor
    vector[v * (N - NH)] mu_hat_pos;    // clamped predictor
    vector[v * (N - NH)] g_beta_hat;    // rate
    vector[v * (N - NH)] alpha_rep;     // α replicated
    vector[v * (N - NH)] floor_rep;     // floors replicated
    int vn = 1;

    // Fixed effects + offset (offset=0 for Gamma runs)
    mu_hat = linear_transformation + XM_t * beta_stack;

    // Add intercepts and random effects; build alpha_rep and floor_rep
    vn = 1;
    for (m in 1:v) {
      for (n in 1:(N - NH)) {
        int nn = idx_tr[n];
        mu_hat[vn] += beta_Intercept[m]
                      + ZM_t[vn] * g_stack[group[nn]]
                      + ZM_t[vn] * b_stack[subject[nn]];
        alpha_rep[vn] = g_alpha[m];
        floor_rep[vn] = mu_floor[m];
        vn += 1;
      }
    }

    // Same softplus clamp used in the model block
    mu_hat_pos = mu_soft * log1p_exp((mu_hat - floor_rep) / mu_soft) + floor_rep;

    // Rate and RNG
    g_beta_hat = alpha_rep ./ mu_hat_pos;

    for (i in 1:(v * (N - NH))) {
      Y_rep_stack[i] = gamma_rng(alpha_rep[i], g_beta_hat[i]);
    }

    // Unstack to per-response arrays 
    for (m in 1:v) {
      beta[m] = beta_stack[(m - 1) * (p - 1) + 1 : m * (p - 1)];
      for (n in 1:(N - NH)) {
        Y_rep[m][n] = Y_rep_stack[(m - 1) * (N - NH) + n] - offset;
      }

      // Unstack SDs for readability
      sigma_b_g[m] = stacked_sigma_b_g[(m - 1) * k + 1 : m * k];
      sigma_b_s[m] = stacked_sigma_b_s[(m - 1) * k + 1 : m * k];

      // Extract ranefs per response and build intercept/effect partitions
      for (i in 1:n_g) {
        g[i, m]               = g_stack[i, (m - 1) * k + 1 : m * k];
        group_intercept[i, m] = beta_Intercept[m] + g[i, m][1];
        group_effect[i, m]    = beta[m] + g[i, m][2:k];
      }
      for (j in 1:n_s) {
        b[j, m]                   = b_stack[j, (m - 1) * k + 1 : m * k];
        group_effects             = g[group_for_subject[j], m];
        personal_intercept[j, m]  = beta_Intercept[m] + group_effects[1] + b[j, m][1];
        personal_effect[j, m]     = beta[m] + group_effects[2:k] + b[j, m][2:k];
      }
    }
  }
}
