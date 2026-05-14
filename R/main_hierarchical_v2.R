# ============================================================
# R/main_hierarchical_v2.R
# ============================================================
# 실행 전 확인사항:
#   - data_hierarchical_v2.R이 먼저 실행되어
#     stan_data와 df_long이 환경에 있어야 합니다.
#
# pooling main_analysis.R 대비 변경사항:
#   - stan_data 존재 여부 체크 추가
#   - adapt_delta = 0.95 추가 (환자 random effect로 인한
#     divergent transition 예방)
#   - print() 출력 모수 정리
# ============================================================

library(here)
library(rstan)

options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)

# stan_data 존재 확인
if (!exists("stan_data")) {
  stop("stan_data가 없습니다. data_hierarchical_v2.R을 먼저 실행하세요.")
}

# df_long 존재 확인 (step3 shrinkage 분석에 필요)
if (!exists("df_long")) {
  stop("df_long이 없습니다. data_hierarchical_v2.R을 먼저 실행하세요.")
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

# output 폴더 자동 생성
dir.create(here("output"), showWarnings = FALSE, recursive = TRUE)

cat("Stan 파일 경로:", stan_file, "\n")
cat("MCMC 시작 (체인 4개, iter 2000) — 10~30분 소요됩니다.\n\n")

# Stan 모델 실행
fit_pedicle <- stan(
  file    = stan_file,
  data    = stan_data,
  chains  = 4,
  iter    = 2000,
  warmup  = 1000,
  seed    = 42,
  control = list(adapt_delta = 0.95)   # divergent transition 예방
)

# 핵심 모수 출력
summary_fit <- summary(fit_pedicle)$summary

# mu_sPT 결과 (오름차순)
mu_sPT_summary <- summary_fit[grep("mu_sPT\\[", rownames(summary_fit)), ]
sorted_sPT <- mu_sPT_summary[order(mu_sPT_summary[, "mean"]),
                              c("mean", "sd", "2.5%", "97.5%", "Rhat")]
cat("=== sPT 그룹 mu 결과 (오름차순) ===\n")
print(round(sorted_sPT, 3))

# mu_nonsPT 결과 (오름차순)
mu_nsPT_summary <- summary_fit[grep("mu_nonsPT\\[", rownames(summary_fit)), ]
sorted_nsPT <- mu_nsPT_summary[order(mu_nsPT_summary[, "mean"]),
                                c("mean", "sd", "2.5%", "97.5%", "Rhat")]
cat("\n=== non-sPT 그룹 mu 결과 (오름차순) ===\n")
print(round(sorted_nsPT, 3))

# mu_diff 결과
mu_diff_summary <- summary_fit[grep("mu_diff\\[", rownames(summary_fit)), ]
cat("\n=== mu_diff (sPT - non-sPT) — 음수 = sPT가 더 좁음 ===\n")
print(round(mu_diff_summary[, c("mean", "sd", "2.5%", "97.5%", "Rhat")], 3))

# sigma 모수 출력
cat("\n=== sigma 모수 ===\n")
print(round(summary_fit[c("sigma_obs", "sigma_patient"),
                         c("mean", "sd", "2.5%", "97.5%", "Rhat")], 3))

# 결과 저장 (재실행 없이 불러올 수 있도록)
output_path <- here("output", "fit_pedicle.rds")
saveRDS(fit_pedicle, file = output_path)
cat("\n[완료] fit_pedicle 저장:", output_path, "\n")
cat("다음 단계: step1_model_diagnostics_v2.R 실행\n")
