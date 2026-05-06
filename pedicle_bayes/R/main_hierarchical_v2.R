# ============================================================
# R/main_hierarchical_v2.R
# ============================================================
# 실행 전 확인사항:
#   - data_hierarchical_v2.R이 먼저 실행되어
#     stan_data와 df_long이 환경에 있어야 합니다.
# ============================================================

library(here)
library(rstan)

options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)

# stan_data 존재 확인
if (!exists("stan_data")) {
  stop("stan_data가 없습니다. data_hierarchical_v2.R을 먼저 실행하세요.")
}

# Stan 파일 경로
stan_file <- here("stan", "hierarchical_pedicle_width_v2.stan")

if (!file.exists(stan_file)) {
  stop(paste(
    "Stan 파일을 찾을 수 없습니다.\n",
    "확인 경로:", stan_file, "\n",
    "stan/ 폴더에 .stan 파일이 있는지 확인하세요."
  ))
}

cat("Stan 파일 경로:", stan_file, "\n")
cat("MCMC 시작 (체인 4개, iter 2000) — 10~30분 소요됩니다.\n\n")

# Stan 모델 실행
fit_pedicle <- stan(
  file   = stan_file,
  data   = stan_data,
  chains = 4,
  iter   = 2000,
  warmup = 1000,
  seed   = 42
)

# 핵심 모수 출력
print(fit_pedicle,
      pars = c("mu_sPT", "mu_nonsPT", "mu_diff",
               "sigma_obs", "sigma_patient"),
      digits = 3)

# 결과 저장 (재실행 없이 불러올 수 있도록)
output_path <- here("output", "fit_pedicle.rds")
saveRDS(fit_pedicle, file = output_path)
cat("\n[완료] fit_pedicle 저장:", output_path, "\n")
cat("다음 단계: step1_model_diagnostics_v2.R 실행\n")
