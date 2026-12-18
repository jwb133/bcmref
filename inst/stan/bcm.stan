// Reference-based Bayesian causal model (BCM)
//
// Nansereko, Wolbers, Carpenter & Bartlett (2026, J Biopharm Stat) and the
// extension to partially observed post-ICE data (arXiv:2603.27010), based on
// the single-parameter causal model of White, Royes & Best (2020).
//
// Each subject has K post-baseline visits. D is the last visit on randomised
// treatment (D = K: no intercurrent event (ICE); D = 0: ICE before the first
// post-baseline visit). Under the causal model with a common covariance matrix
// Sigma for all potential outcomes, the full vector of a subject's outcomes is
// multivariate normal with covariance Sigma and mean
//   control arm:          mu_c + X alpha
//   active arm, visit v:  mu_a[v] + X alpha                          (v <= D)
//                         mu_c[v] + k0 * k1^(t[v] - t[D]) * (mu_a[D] - mu_c[D])
//                           + X alpha                                    (v > D)
// where t are the visit times. k1 = 1 gives a constant maintained effect
// (White et al.'s single-parameter model); k0 = 1 with k1 < 1 gives their
// decaying-effect model.
// Missing outcomes (anywhere, pre- or post-ICE) are assumed missing at random
// and are integrated out by using the marginal distribution of the observed
// outcomes. Subjects are grouped by observation pattern so that one Cholesky
// factorisation is done per pattern.
//
// The outcome is passed on a standardised scale (common centre and scale for
// all visits, which keeps the causal model's k0 relation intact).

functions {
  real triangular_lpdf(real x, real a, real c, real b) {
    if (x < c) return log2() + log(x - a) - log(b - a) - log(c - a);
    return log2() + log(b - x) - log(b - a) - log(b - c);
  }

  // mean vector (length K) of a subject's outcomes under the causal model
  vector bcm_subject_mean(vector mu_c, vector delta, row_vector xa,
                          int trt, int d, real k0, real k1, vector times) {
    int K = rows(mu_c);
    vector[K] m = mu_c + xa';
    if (trt == 1) {
      for (j in 1:d) m[j] += delta[j];
      if (d > 0 && d < K) {
        for (j in (d + 1):K) m[j] += k0 * pow(k1, times[j] - times[d]) * delta[d];
      }
    }
    return m;
  }

  // log prior density for k0 or k1: 1 normal, 2 beta, 3 uniform, 4 triangular
  // (bounds are handled by the parameter's declared constraints)
  real param_prior_lpdf(real x, int type, real lower, real upper, vector hyper) {
    if (type == 1) return normal_lpdf(x | hyper[1], hyper[2]);
    if (type == 2) return beta_lpdf(x | hyper[1], hyper[2]);
    if (type == 4) return triangular_lpdf(x | lower, hyper[1], upper);
    return 0;
  }
}

data {
  int<lower=1> n;                          // number of subjects
  int<lower=1> K;                          // number of post-baseline visits
  int<lower=0> P;                          // number of (centred) covariate columns
  matrix[n, P] X;                          // covariates
  array[n] int<lower=0, upper=1> trt;      // 0 = reference/control, 1 = active
  array[n] int<lower=0, upper=K> D;        // last visit on treatment (K = no ICE)

  // observed outcomes, subjects sorted by observation pattern
  int<lower=0> N;                          // total number of observed outcomes
  vector[N] y;                             // observed outcomes, subject by subject
  array[n] int<lower=1> ystart;            // index in y of each subject's first value
  int<lower=0> n_pat;                      // number of (non-empty) observation patterns
  array[n_pat] int<lower=1, upper=K> pat_nobs;   // number of observed visits
  array[n_pat] int<lower=1> pat_vis_start;       // start of the pattern in pat_vis
  array[n_pat] int<lower=1, upper=n> pat_first;  // first subject with this pattern
  array[n_pat] int<lower=1, upper=n> pat_nsub;   // number of subjects with this pattern
  array[sum(pat_nobs)] int<lower=1, upper=K> pat_vis; // observed visit indices

  // priors
  real<lower=0> mu_prior_sd;
  real<lower=0> alpha_prior_sd;
  real<lower=0> tau_prior_scale;
  real<lower=0> lkj_shape;
  int<lower=0, upper=1> k0_fixed;          // 1: k0 is known (= k0_value)
  real k0_value;
  int<lower=1, upper=4> k0_prior_type;     // 1 normal, 2 beta, 3 uniform, 4 triangular
  real k0_lower;                           // support of the k0 prior (may be -Inf)
  real k0_upper;                           // (may be Inf)
  vector[2] k0_hyper;                      // normal: mean, sd; beta: a, b; triangular: mode
  int<lower=0, upper=1> k1_fixed;          // 1: k1 is known (= k1_value)
  real<lower=0> k1_value;
  int<lower=1, upper=4> k1_prior_type;
  real<lower=0> k1_lower;                  // k1 must be non-negative
  real k1_upper;
  vector[2] k1_hyper;
  vector[K] times;                         // visit times, strictly increasing (for k1)
  vector<lower=0>[K + 1] ice_prior;        // Dirichlet prior for P(D = 0), ..., P(D = K)

  int<lower=0, upper=1> compute_log_lik;
}

transformed data {
  // counts of ICE timing in the active arm (element j + 1 is D = j)
  array[K + 1] int ice_counts = rep_array(0, K + 1);
  for (i in 1:n) {
    if (trt[i] == 1) ice_counts[D[i] + 1] += 1;
  }
}

parameters {
  vector[K] mu_c;                          // hypothetical on-control means (at mean covariates)
  vector[K] mu_a;                          // hypothetical on-active means
  matrix[P, K] alpha;                      // covariate effects, common to both arms
  cholesky_factor_corr[K] L_Omega;
  vector<lower=0>[K] tau;
  array[1 - k0_fixed] real<lower=k0_lower, upper=k0_upper> k0_par;
  array[1 - k1_fixed] real<lower=k1_lower, upper=k1_upper> k1_par;
}

transformed parameters {
  real k0 = k0_fixed ? k0_value : k0_par[1];
  real k1 = k1_fixed ? k1_value : k1_par[1];
  matrix[K, K] Sigma = multiply_lower_tri_self_transpose(diag_pre_multiply(tau, L_Omega));
}

model {
  vector[K] delta = mu_a - mu_c;
  matrix[n, K] XA = X * alpha;

  mu_c ~ normal(0, mu_prior_sd);
  mu_a ~ normal(0, mu_prior_sd);
  to_vector(alpha) ~ normal(0, alpha_prior_sd);
  L_Omega ~ lkj_corr_cholesky(lkj_shape);
  tau ~ cauchy(0, tau_prior_scale);

  if (!k0_fixed) {
    k0_par[1] ~ param_prior(k0_prior_type, k0_lower, k0_upper, k0_hyper);
  }
  if (!k1_fixed) {
    k1_par[1] ~ param_prior(k1_prior_type, k1_lower, k1_upper, k1_hyper);
  }

  for (p in 1:n_pat) {
    int m = pat_nobs[p];
    int ns = pat_nsub[p];
    array[m] int vis = segment(pat_vis, pat_vis_start[p], m);
    matrix[m, m] Lp = cholesky_decompose(Sigma[vis, vis]);
    array[ns] vector[m] yp;
    array[ns] vector[m] mp;
    for (s in 1:ns) {
      int i = pat_first[p] + s - 1;
      yp[s] = segment(y, ystart[i], m);
      mp[s] = bcm_subject_mean(mu_c, delta, XA[i], trt[i], D[i], k0, k1, times)[vis];
    }
    yp ~ multi_normal_cholesky(mp, Lp);
  }
}

generated quantities {
  vector[K] hyp_effect = mu_a - mu_c;      // hypothetical (on-treatment) effect
  vector[K] tp_effect;                     // treatment policy effect at each visit
  vector[K + 1] pi_ice;                    // P(D = j | active), j = 0, ..., K
  vector[compute_log_lik ? n : 0] log_lik;

  // posterior of the ICE timing probabilities is Dirichlet(ice_prior + counts);
  // categories with zero prior and zero count get probability 0
  {
    vector[K + 1] g;
    for (j in 1:(K + 1)) {
      real a = ice_prior[j] + ice_counts[j];
      g[j] = a > 0 ? gamma_rng(a, 1) : 0;
    }
    pi_ice = g / sum(g);
  }

  // E[Y_u(D)] - E[Y_u(0)] = P(D >= u) delta_u
  //                         + sum_{1 <= j < u} P(D = j) k0 k1^(t_u - t_j) delta_j
  for (u in 1:K) {
    real s = 0;
    for (j in 1:(u - 1)) s += pi_ice[j + 1] * k0 * pow(k1, times[u] - times[j]) * hyp_effect[j];
    tp_effect[u] = sum(pi_ice[(u + 1):(K + 1)]) * hyp_effect[u] + s;
  }

  if (compute_log_lik) {
    matrix[n, K] XA = X * alpha;
    log_lik = rep_vector(0, n);
    for (p in 1:n_pat) {
      int m = pat_nobs[p];
      array[m] int vis = segment(pat_vis, pat_vis_start[p], m);
      matrix[m, m] Lp = cholesky_decompose(Sigma[vis, vis]);
      for (s in 1:pat_nsub[p]) {
        int i = pat_first[p] + s - 1;
        log_lik[i] = multi_normal_cholesky_lpdf(
          segment(y, ystart[i], m) |
          bcm_subject_mean(mu_c, hyp_effect, XA[i], trt[i], D[i], k0, k1, times)[vis], Lp);
      }
    }
  }
}
