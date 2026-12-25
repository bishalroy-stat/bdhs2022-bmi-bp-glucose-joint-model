
// Readable copy of the Stan program embedded in 05_joint_model.R, which writes and compiles its own copy.
// Trivariate multilevel joint model: standardised log-BMI (Gaussian),
// BP status and glycaemic status (3-level ordinal probit).
// Latent (BMI, BP*, GLYC*) ~ MVN(mu, Sigma_sex), probit latent variances = 1.
// Sex-specific individual-level correlation matrices; PSU random effects
// with an unstructured 3x3 correlation; crossed biomarker-specialist random
// effects on the BP and glycaemic equations (measurement process).
// Likelihood: f(BMI) * P(BP cell, GLYC cell | BMI), the bivariate normal
// rectangle computed with Owen's T. Fieldwork fortnight enters the location of all
// equations (fixed effects) and the spacing of the two glycaemic cut-points.
functions {
  real Phi2(real h, real k, real r) {
    real hh = abs(h) < 1e-8 ? 1e-8 : h;
    real kk = abs(k) < 1e-8 ? 1e-8 : k;
    real s = sqrt(1 - square(r));
    real bb = (hh * kk < 0) ? 0.5 : 0.0;
    return 0.5 * (Phi(hh) + Phi(kk)) - owens_t(hh, (kk - r * hh) / (hh * s))
           - owens_t(kk, (hh - r * kk) / (kk * s)) - bb;
  }
  // log P(Y2 in category k2, Y3 in category k3); Y ~ BVN((m2, m3), (s2, s3), r)
  real cell_logp(int k2, int k3, real m2, real m3, real s2, real s3, real r,
               vector c2, vector c3, int indep) {
    real lo2 = 0; real hi2 = 0; real lo3 = 0; real hi3 = 0;
    real g2 = 1; real g3 = 1; int mid2 = 0; int mid3 = 0;
    real p;
    if (k2 == 1) hi2 = (c2[1] - m2) / s2;
    else if (k2 == 3) { hi2 = (m2 - c2[2]) / s2; g2 = -1; }
    else { lo2 = (c2[1] - m2) / s2; hi2 = (c2[2] - m2) / s2; mid2 = 1; }
    if (k3 == 1) hi3 = (c3[1] - m3) / s3;
    else if (k3 == 3) { hi3 = (m3 - c3[2]) / s3; g3 = -1; }
    else { lo3 = (c3[1] - m3) / s3; hi3 = (c3[2] - m3) / s3; mid3 = 1; }
    if (indep == 1) {
      real p2 = mid2 ? Phi(hi2) - Phi(lo2) : Phi(hi2);
      real p3 = mid3 ? Phi(hi3) - Phi(lo3) : Phi(hi3);
      return log(fmax(p2, 1e-300)) + log(fmax(p3, 1e-300));
    }
    real rr = g2 * g3 * r;
    if (mid2 == 0 && mid3 == 0) p = Phi2(hi2, hi3, rr);
    else if (mid2 == 1 && mid3 == 0) p = Phi2(hi2, hi3, rr) - Phi2(lo2, hi3, rr);
    else if (mid2 == 0 && mid3 == 1) p = Phi2(hi2, hi3, rr) - Phi2(hi2, lo3, rr);
    else p = Phi2(hi2, hi3, rr) - Phi2(lo2, hi3, rr) - Phi2(hi2, lo3, rr) + Phi2(lo2, lo3, rr);
    return log(fmax(p, 1e-300));
  }
  // [r12, r13, s2, s3, partial r23|1] from a correlation Cholesky factor
  vector corr_terms(matrix L, int indep, int bmicov) {
    vector[5] o;
    if (indep == 1) return [0, 0, 1, 1, 0]';
    matrix[3, 3] R = multiply_lower_tri_self_transpose(L);
    if (bmicov == 1) return [0, 0, 1, 1, R[2, 3]]';   // BMI is a covariate: only BP-glyc correlation used
    o[1] = R[1, 2]; o[2] = R[1, 3];
    o[3] = sqrt(1 - square(R[1, 2])); o[4] = sqrt(1 - square(R[1, 3]));
    o[5] = (R[2, 3] - R[1, 2] * R[1, 3]) / (o[3] * o[4]);
    return o;
  }
  real partial_sum(array[] int slice, int start, int end, vector y1, array[] int y2, array[] int y3,
                   vector mu1, vector mu2, vector mu3, array[] int sex, vector sigma1,
                   matrix ct, vector c2, real c3a, vector gap3, array[] int fn, int indep, vector w) {
    real lp = 0;
    for (n in start:end) {
      int g = sex[n];
      real e = (y1[n] - mu1[n]) / sigma1[g];
      vector[2] c3n = [c3a, c3a + gap3[fn[n]]]';
      lp += w[n] * cell_logp(y2[n], y3[n], mu2[n] + ct[1, g] * e, mu3[n] + ct[2, g] * e,
                    ct[3, g], ct[4, g], ct[5, g], c2, c3n, indep);
    }
    return lp;
  }
  vector stats_from_acc(row_vector a) {
    vector[13] s;
    real n = a[1];
    real m1 = a[2] / n; real m2 = a[4] / n; real m3 = a[6] / n;
    real v1 = a[3] / n - square(m1); real v2 = a[5] / n - square(m2); real v3 = a[7] / n - square(m3);
    s[1] = m1; s[2] = sqrt(v1);
    s[3] = a[11] / n; s[4] = a[12] / n; s[5] = a[13] / n; s[6] = a[14] / n; s[7] = a[15] / n;
    s[8] = a[16] / n; s[9] = a[17] / n; s[10] = a[18] / n;
    s[11] = (a[8] / n - m2 * m3) / sqrt(v2 * v3);
    s[12] = (a[9] / n - m1 * m2) / sqrt(v1 * v2);
    s[13] = (a[10] / n - m1 * m3) / sqrt(v1 * v3);
    return s;
  }
}
data {
  int<lower=1> N; int<lower=1> J; int<lower=1> S;
  int<lower=1> K; int<lower=0> Kb; int<lower=0> Kg;
  matrix[N, K] X; matrix[N, Kb] Xb; matrix[N, Kg] Xg;   // all columns centred
  vector[N] y1;
  array[N] int<lower=1, upper=3> y2;
  array[N] int<lower=1, upper=3> y3;
  array[N] int<lower=1, upper=2> sex;                  // 1 = men, 2 = women
  array[N] int<lower=1, upper=J> psu;
  array[N] int<lower=1, upper=S> spec;
  int<lower=1> G;                                      // fieldwork fortnights (1 = no date term)
  array[N] int<lower=1, upper=G> fn;
  int<lower=0, upper=1> indep;       // 1 = no residual correlation anywhere (separate-models benchmark)
  int<lower=0, upper=1> use_spec;    // 1 = specialist random effects on BP and glycaemic equations
  int<lower=0, upper=1> compute_ll;  // 1 = pointwise log-likelihood for LOO
  real<lower=0> prior_b; real<lower=0> prior_tau; real<lower=0> lkj_eta;
  int<lower=0, upper=1> bmicov;      // 1 = BMI is a covariate (BMI residual not linked to BP / glycaemic)
  vector<lower=0>[N] w_obs;          // pseudo-likelihood weights of adults (all 1 = unweighted)
  vector<lower=0>[J] w_psu;          // weights of the PSU random-effect priors (all 1 = unweighted)
  real z_ow;                         // BMI 23 kg/m2 on the standardised log-BMI scale
  int<lower=1> grainsize;
}
transformed data {
  matrix[N, K] Q = qr_thin_Q(X) * sqrt(N - 1.0);
  matrix[K, K] Rq_inv = inverse(qr_thin_R(X) / sqrt(N - 1.0));
  array[N] int ii = linspaced_int_array(N, 1, N);
  matrix[3, 3] I3 = identity_matrix(3);
}
parameters {
  real a1;
  matrix[K, 3] thx;                  // QR-scale coefficients (BMI, BP, GLYC)
  vector[Kb] gb; vector[Kg] gg;
  ordered[2] c2;
  real c3a; vector<lower=0>[G] gap3;  // glycaemic cut-points: IFG threshold c3a; diabetes threshold
                                      // c3a + gap3[fortnight] (drift changed IFG far more than diabetes)
  vector<lower=0>[2] sigma1;         // residual SD of standardised log-BMI, men / women
  array[2] cholesky_factor_corr[3] Lsex;
  vector<lower=0>[3] tau; cholesky_factor_corr[3] Lpsu; matrix[3, J] zpsu;
  vector<lower=0>[2] tau_s; matrix[2, S] zspec;
}
transformed parameters {
  matrix[K, 3] bx = Rq_inv * thx;    // coefficients on the original (centred) covariates
}
model {
  matrix[J, 3] u = (diag_pre_multiply(tau, indep == 1 ? I3 : Lpsu) * zpsu)';
  matrix[S, 2] v = (diag_pre_multiply(tau_s, identity_matrix(2)) * zspec)' * use_spec;
  matrix[N, 3] lin = Q * thx;
  vector[N] mu1 = a1 + col(lin, 1) + u[psu, 1];
  vector[N] mu2 = col(lin, 2) + u[psu, 2] + v[spec, 1];
  vector[N] mu3 = col(lin, 3) + u[psu, 3] + v[spec, 2];
  matrix[5, 2] ct;
  if (Kb > 0) mu2 += Xb * gb;
  if (Kg > 0) mu3 += Xg * gg;
  for (g in 1:2) ct[, g] = corr_terms(Lsex[g], indep, bmicov);
  // priors
  a1 ~ normal(0, 2);
  for (j in 1:3) bx[, j] ~ normal(0, prior_b);   // linear map of thx: constant Jacobian
  gb ~ normal(0, prior_b); gg ~ normal(0, prior_b);
  c2 ~ normal(0, 3); c3a ~ normal(0, 3); gap3 ~ normal(1, 2);
  sigma1 ~ normal(0, 1);
  for (g in 1:2) Lsex[g] ~ lkj_corr_cholesky(lkj_eta);
  tau ~ normal(0, prior_tau); Lpsu ~ lkj_corr_cholesky(lkj_eta); 
  if (max(w_psu) == min(w_psu)) to_vector(zpsu) ~ std_normal();
  else target += -0.5 * dot_product(columns_dot_self(zpsu), w_psu);   // weighted RE prior
  tau_s ~ normal(0, prior_tau); to_vector(zspec) ~ std_normal();
  // likelihood
  if (max(w_obs) == min(w_obs)) y1 ~ normal(mu1, sigma1[sex]);
  else target += dot_product(w_obs, -0.5 * square((y1 - mu1) ./ sigma1[sex]) - log(sigma1[sex]));
  target += reduce_sum(partial_sum, ii, grainsize, y1, y2, y3, mu1, mu2, mu3, sex, sigma1, ct, c2, c3a, gap3, fn, indep, w_obs);
}
generated quantities {
  matrix[3, 3] R_men = multiply_lower_tri_self_transpose(Lsex[1]);
  matrix[3, 3] R_women = multiply_lower_tri_self_transpose(Lsex[2]);
  matrix[3, 3] Omega_psu = multiply_lower_tri_self_transpose(Lpsu);
  vector[3] d_rho = [R_men[1, 2] - R_women[1, 2], R_men[1, 3] - R_women[1, 3], R_men[2, 3] - R_women[2, 3]]';
  vector[2] pc23;                    // BP-glycaemic correlation conditional on BMI, men / women
  real d_pc23;
  vector[6] vpc;                     // PSU: BMI men, BMI women, BP, GLYC; specialist: BP, GLYC
  array[2] vector[13] ppc;           // posterior predictive summary statistics by sex
  vector[compute_ll == 1 ? N : 0] log_lik;
  {
    matrix[5, 2] ct;
    for (g in 1:2) { ct[, g] = corr_terms(Lsex[g], 0, 0); pc23[g] = ct[5, g]; }
    d_pc23 = pc23[1] - pc23[2];
    real ts1 = use_spec * square(tau_s[1]); real ts2 = use_spec * square(tau_s[2]);
    vpc[1] = square(tau[1]) / (square(tau[1]) + square(sigma1[1]));
    vpc[2] = square(tau[1]) / (square(tau[1]) + square(sigma1[2]));
    vpc[3] = square(tau[2]) / (square(tau[2]) + ts1 + 1);
    vpc[4] = square(tau[3]) / (square(tau[3]) + ts2 + 1);
    vpc[5] = ts1 / (square(tau[2]) + ts1 + 1);
    vpc[6] = ts2 / (square(tau[3]) + ts2 + 1);

    matrix[J, 3] u = (diag_pre_multiply(tau, indep == 1 ? I3 : Lpsu) * zpsu)';
    matrix[S, 2] v = (diag_pre_multiply(tau_s, identity_matrix(2)) * zspec)' * use_spec;
    matrix[N, 3] lin = Q * thx;
    vector[N] mu1 = a1 + col(lin, 1) + u[psu, 1];
    vector[N] mu2 = col(lin, 2) + u[psu, 2] + v[spec, 1];
    vector[N] mu3 = col(lin, 3) + u[psu, 3] + v[spec, 2];
    if (Kb > 0) mu2 += Xb * gb;
    if (Kg > 0) mu3 += Xg * gg;
    matrix[5, 2] cm;
    array[2] matrix[3, 3] Lc;
    for (g in 1:2) {
      cm[, g] = corr_terms(Lsex[g], indep, bmicov);
      Lc[g] = indep == 1 ? I3 : Lsex[g];
      if (bmicov == 1 && indep == 0) {     // simulate with only the BP-glycaemic correlation
        matrix[3, 3] Rb = I3; Rb[2, 3] = cm[5, g]; Rb[3, 2] = cm[5, g];
        Lc[g] = cholesky_decompose(Rb);
      }
    }
    matrix[2, 18] acc = rep_matrix(0, 2, 18);
    for (n in 1:N) {
      int g = sex[n];
      vector[3] z = Lc[g] * to_vector(normal_rng(rep_vector(0, 3), rep_vector(1, 3)));
      real y1r = mu1[n] + sigma1[g] * z[1];
      real l2 = mu2[n] + z[2];
      real l3 = mu3[n] + z[3];
      int k2 = l2 < c2[1] ? 1 : (l2 < c2[2] ? 2 : 3);
      vector[2] c3n = [c3a, c3a + gap3[fn[n]]]';
      int k3 = l3 < c3n[1] ? 1 : (l3 < c3n[2] ? 2 : 3);
      int ow = y1r >= z_ow;
      acc[g] = acc[g] + [1, y1r, square(y1r), k2, k2 * k2, k3, k3 * k3, k2 * k3, y1r * k2, y1r * k3,
                         k2 == 3, k2 >= 2, k3 == 3, k3 >= 2, ow, (k2 == 3) * (k3 == 3), ow * (k2 == 3), ow * (k3 == 3)];
      if (compute_ll == 1) {
        real e = (y1[n] - mu1[n]) / sigma1[g];
        log_lik[n] = normal_lpdf(y1[n] | mu1[n], sigma1[g])
                     + cell_logp(y2[n], y3[n], mu2[n] + cm[1, g] * e, mu3[n] + cm[2, g] * e,
                               cm[3, g], cm[4, g], cm[5, g], c2, c3n, indep);
      }
    }
    for (g in 1:2) ppc[g] = stats_from_acc(acc[g]);
  }
}
