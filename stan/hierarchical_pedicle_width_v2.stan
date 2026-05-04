// ============================================================
// hierarchical_pedicle_width_v2.stan
//
// v1과의 차이점:
//   - mu를 그룹별로 분리: mu_sPT[N_level, N_side],
//                          mu_nonsPT[N_level, N_side]
//   - data 블록에 structural[N] 벡터 추가
//   - generated quantities에서 그룹별 예측 분리
// ============================================================

data {
  int<lower=1> N;                      // 전체 관측치 수
  int<lower=1> N_patient;              // 전체 환자 수
  int<lower=1> N_level;                // 척추 레벨 수 (T1~T6)
  int<lower=1> N_side;                 // 좌우 구분 (2)

  vector[N] width;                     // 종속변수: 척추경 넓이
  int<lower=1, upper=N_patient> patient_id[N];
  int<lower=1, upper=N_level>   level_id[N];
  int<lower=1, upper=N_side>    side_id[N];
  int<lower=0, upper=1>         structural[N]; // 1=sPT, 0=non-sPT
}

parameters {
  // 그룹별 분리된 레벨×측면 평균
  matrix[N_level, N_side] mu_sPT;
  matrix[N_level, N_side] mu_nonsPT;

  real<lower=0> sigma_obs;             // 관측 오차
  vector[N_patient] patient_effect_raw;// non-centered parametrization
  real<lower=0> sigma_patient;         // 환자 간 변동성 (hyperparameter)
}

transformed parameters {
  vector[N_patient] patient_effect;
  vector[N] mu_patient;

  patient_effect = patient_effect_raw * sigma_patient;

  for (n in 1:N) {
    // 그룹에 따라 다른 mu 사용
    real mu_group = (structural[n] == 1)
      ? mu_sPT[level_id[n], side_id[n]]
      : mu_nonsPT[level_id[n], side_id[n]];
    mu_patient[n] = mu_group + patient_effect[patient_id[n]];
  }
}

model {
  // 사전분포 (Priors)
  to_vector(mu_sPT)    ~ normal(5, 3);
  to_vector(mu_nonsPT) ~ normal(5, 3);
  sigma_obs            ~ exponential(1);
  sigma_patient        ~ cauchy(0, 2.5);
  patient_effect_raw   ~ normal(0, 1);

  // 가능도 (Likelihood)
  for (n in 1:N) {
    width[n] ~ normal(mu_patient[n], sigma_obs);
  }
}

generated quantities {
  vector[N] log_lik;
  vector[N] width_rep;

  // 그룹별 새 환자 예측: matrix[N_level, N_side]
  matrix[N_level, N_side] width_new_sPT;
  matrix[N_level, N_side] width_new_nonsPT;

  // 핵심: 그룹별 mu 차이 (sPT - non-sPT)
  // 양수 = sPT가 더 넓음, 음수 = sPT가 더 좁음
  matrix[N_level, N_side] mu_diff;

  // 1. log_lik 및 width_rep
  for (n in 1:N) {
    log_lik[n]   = normal_lpdf(width[n] | mu_patient[n], sigma_obs);
    width_rep[n] = normal_rng(mu_patient[n], sigma_obs);
  }

  // 2. 그룹별 새 환자 예측
  for (l in 1:N_level) {
    for (s in 1:N_side) {
      real eta_new = normal_rng(0, sigma_patient);
      width_new_sPT[l, s]    = normal_rng(mu_sPT[l, s]    + eta_new, sigma_obs);
      width_new_nonsPT[l, s] = normal_rng(mu_nonsPT[l, s] + eta_new, sigma_obs);
    }
  }

  // 3. mu 차이 (sPT - non-sPT): 사후분포에서 직접 계산
  for (l in 1:N_level) {
    for (s in 1:N_side) {
      mu_diff[l, s] = mu_sPT[l, s] - mu_nonsPT[l, s];
    }
  }
}
