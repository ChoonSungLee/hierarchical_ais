# ============================================================
# R/step1_model_diagnostics_v2.R
# ============================================================
# 실행 전 확인사항:
#   - fit_pedicle 객체가 환경에 있어야 합니다.
#   - 없다면 아래 주석 해제 후 불러오세요:
#     fit_pedicle <- readRDS(here("output", "fit_pedicle.rds"))
# ============================================================

library(here)
library(rstan)
library(bayesplot)
library(ggplot2)
library(loo)
library(patchwork)

# fit_pedicle 존재 확인 (없으면 저장된 파일에서 불러오기)
if (!exists("fit_pedicle")) {
  rds_path <- here("output", "fit_pedicle.rds")
  if (!file.exists(rds_path)) {
    stop("fit_pedicle.rds가 없습니다. main_hierarchical_v2.R을 먼저 실행하세요.")
  }
  fit_pedicle <- readRDS(rds_path)
  cat("fit_pedicle 불러오기 완료\n\n")
}

# output 폴더 확인
dir.create(here("output"), showWarnings = FALSE)

# ----------------------------------------------------------
# 1-1. MCMC 수렴 진단
# ----------------------------------------------------------
rhat_vals <- summary(fit_pedicle)$summary[, "Rhat"]
cat("=== Rhat 요약 ===\n")
cat("최댓값               :", round(max(rhat_vals, na.rm = TRUE), 4), "\n")
cat("1.01 초과 모수 수    :", sum(rhat_vals > 1.01, na.rm = TRUE), "\n\n")

p_rhat <- ggplot(
  data.frame(rhat = rhat_vals[!is.na(rhat_vals)]),
  aes(x = rhat)
) +
  geom_histogram(binwidth = 0.001, fill = "#2C7BB6", color = "white") +
  geom_vline(xintercept = 1.01, color = "red",
             linetype = "dashed", linewidth = 1) +
  labs(title   = "1-1(A). Rhat Distribution",
       subtitle = "모든 값이 점선(1.01) 왼쪽 → 수렴 성공",
       x = "Rhat", y = "Count") +
  theme_minimal(base_size = 12)

posterior_array <- as.array(fit_pedicle)

# T2, T3 concave (side=2) 핵심 모수 trace
p_trace_key <- mcmc_trace(
  posterior_array,
  pars = c("mu_sPT[2,2]", "mu_nonsPT[2,2]",
           "mu_sPT[3,2]", "mu_nonsPT[3,2]",
           "mu_diff[3,2]"),
  facet_args = list(ncol = 2)
) +
  labs(title   = "1-1(B). Trace Plot: 핵심 모수",
       subtitle = "T2/T3 concave sPT·non-sPT·차이의 수렴 확인") +
  theme_minimal(base_size = 11)

p_trace_sigma <- mcmc_trace(
  posterior_array,
  pars = c("sigma_obs", "sigma_patient")
) +
  labs(title = "1-1(C). Trace Plot: sigma 모수") +
  theme_minimal(base_size = 11)

# ----------------------------------------------------------
# 1-2. 사후예측검증 (PPC)
# ----------------------------------------------------------
width_rep_matrix <- as.matrix(fit_pedicle, pars = "width_rep")
y_obs    <- stan_data$width
sPT_idx  <- which(stan_data$structural == 1)
nsPT_idx <- which(stan_data$structural == 0)

p_ppc_all <- ppc_dens_overlay(y_obs, width_rep_matrix[1:100, ]) +
  labs(title    = "1-2(A). PPC: 전체",
       x = "Pedicle Width (mm)") +
  theme_minimal(base_size = 12)

p_ppc_sPT <- ppc_dens_overlay(
  y_obs[sPT_idx], width_rep_matrix[1:100, sPT_idx]
) +
  labs(title = "1-2(B). PPC: sPT 그룹",
       x = "Pedicle Width (mm)") +
  theme_minimal(base_size = 12)

p_ppc_nsPT <- ppc_dens_overlay(
  y_obs[nsPT_idx], width_rep_matrix[1:100, nsPT_idx]
) +
  labs(title = "1-2(C). PPC: non-sPT 그룹",
       x = "Pedicle Width (mm)") +
  theme_minimal(base_size = 12)

# ----------------------------------------------------------
# 1-3. LOO-CV
# ----------------------------------------------------------
log_lik_mat <- extract_log_lik(fit_pedicle,
                                parameter_name = "log_lik",
                                merge_chains   = FALSE)
loo_result <- loo(log_lik_mat,
                  relative_eff = relative_eff(log_lik_mat))
cat("=== LOO-CV 결과 ===\n")
print(loo_result)

p_pareto <- plot(loo_result, diagnostic = "k",
                 label_points = FALSE) +
  labs(title    = "1-3. Pareto-k Diagnostics",
       subtitle = "k > 0.7 관측치가 없어야 LOO 신뢰 가능") +
  theme_minimal(base_size = 12)

# ----------------------------------------------------------
# 저장
# ----------------------------------------------------------
ggsave(here("output", "diag_rhat.png"),
       p_rhat,        width = 7,  height = 4, dpi = 300)
ggsave(here("output", "diag_trace_key.png"),
       p_trace_key,   width = 10, height = 8, dpi = 300)
ggsave(here("output", "diag_trace_sigma.png"),
       p_trace_sigma, width = 8,  height = 4, dpi = 300)
ggsave(here("output", "diag_ppc_all.png"),
       p_ppc_all,     width = 8,  height = 5, dpi = 300)
ggsave(here("output", "diag_ppc_sPT.png"),
       p_ppc_sPT,     width = 8,  height = 5, dpi = 300)
ggsave(here("output", "diag_ppc_nonsPT.png"),
       p_ppc_nsPT,    width = 8,  height = 5, dpi = 300)
ggsave(here("output", "diag_pareto_k.png"),
       p_pareto,      width = 8,  height = 5, dpi = 300)

cat("\n[STEP 1 완료] 그래프 → output/ 폴더\n")
cat("다음 단계: step2_bayesian_reanalysis_v2.R\n")
