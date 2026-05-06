# ============================================================
# R/step3_hierarchical_insights_v2.R
# ============================================================

library(here)
library(rstan)
library(bayesplot)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

if (!exists("fit_pedicle")) {
  fit_pedicle <- readRDS(here("output", "fit_pedicle.rds"))
  cat("fit_pedicle 불러오기 완료\n\n")
}

posterior  <- as.data.frame(fit_pedicle)
CONCAVE    <- 2
n_patient  <- stan_data$N_patient

# ----------------------------------------------------------
# 3-1. 환자별 Random Effect (η_p) — 그룹 색상
# ----------------------------------------------------------
patient_group <- data.frame(
  patient_idx   = stan_data$patient_id,
  is_structural = stan_data$structural
) %>%
  distinct(patient_idx, .keep_all = TRUE) %>%
  mutate(Group = ifelse(is_structural == 1, "sPT", "non-sPT"))

patient_effects <- data.frame(
  patient_idx = 1:n_patient,
  Median  = sapply(1:n_patient, function(p)
    median(posterior[[paste0("patient_effect[", p, "]")]])),
  CI_low  = sapply(1:n_patient, function(p)
    quantile(posterior[[paste0("patient_effect[", p, "]")]], 0.025)),
  CI_high = sapply(1:n_patient, function(p)
    quantile(posterior[[paste0("patient_effect[", p, "]")]], 0.975))
) %>%
  left_join(patient_group, by = "patient_idx") %>%
  arrange(Median) %>%
  mutate(Rank = row_number())

p_eta_ranked <- ggplot(patient_effects,
                        aes(x = Rank, y = Median, color = Group)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "gray50", linewidth = 0.8) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                width = 0, alpha = 0.25, linewidth = 0.4) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_color_manual(values = c("sPT" = "#D7191C",
                                 "non-sPT" = "#2C7BB6")) +
  labs(
    title    = "3-1(A). 환자별 Random Effect (η_p)",
    subtitle = "빨간(sPT) vs 파란(non-sPT)\nη_p가 낮은 환자: 어느 그룹이든 수술 시 주의",
    x = "환자 순위 (η_p 오름차순)",
    y = "η_p: 집단 평균 대비 편차 (mm)",
    color = "Group"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

p_eta_group <- ggplot(patient_effects,
                       aes(x = Median, fill = Group, color = Group)) +
  geom_density(alpha = 0.4, linewidth = 1) +
  scale_fill_manual(values  = c("sPT" = "#D7191C",
                                 "non-sPT" = "#2C7BB6")) +
  scale_color_manual(values = c("sPT" = "#D7191C",
                                 "non-sPT" = "#2C7BB6")) +
  labs(
    title    = "3-1(B). 그룹별 η_p 분포 비교",
    subtitle = "두 분포 위치가 비슷하면 개인차(η_p)는 그룹과 독립적",
    x = "η_p 사후 중앙값 (mm)", y = "Density"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

cat("=== 3-1. 그룹별 η_p 요약 ===\n")
patient_effects %>%
  group_by(Group) %>%
  summarise(Mean_eta = round(mean(Median), 3),
            SD_eta   = round(sd(Median), 3),
            N_narrow = sum(Median < -0.5),
            .groups  = "drop") %>%
  print()

# ----------------------------------------------------------
# 3-2. Shrinkage 효과
# ----------------------------------------------------------
raw_patient_mean <- df_long %>%
  mutate(patient_idx = as.integer(factor(ID))) %>%
  group_by(patient_idx) %>%
  summarise(raw_mean = mean(width, na.rm = TRUE),
            n_obs    = n(), .groups = "drop")

mu_patient_median <- sapply(1:stan_data$N, function(n)
  median(posterior[[paste0("mu_patient[", n, "]")]]))

shrinkage_df <- data.frame(
  patient_idx    = stan_data$patient_id,
  mu_patient_est = mu_patient_median
) %>%
  group_by(patient_idx) %>%
  summarise(hierarchical_mean = mean(mu_patient_est),
            .groups = "drop") %>%
  left_join(raw_patient_mean, by = "patient_idx") %>%
  left_join(patient_group,    by = "patient_idx")

p_shrinkage <- ggplot(shrinkage_df,
                       aes(x = raw_mean, y = hierarchical_mean,
                           color = Group)) +
  geom_abline(slope = 1, intercept = 0,
              color = "gray70", linetype = "dashed", linewidth = 1) +
  geom_hline(yintercept = mean(shrinkage_df$hierarchical_mean),
             color = "gray40", linetype = "dotted", linewidth = 0.8) +
  geom_point(aes(size = n_obs), alpha = 0.6) +
  scale_color_manual(values = c("sPT" = "#D7191C",
                                 "non-sPT" = "#2C7BB6")) +
  scale_size_continuous(range = c(1, 5), name = "관측치 수") +
  labs(
    title    = "3-2. Shrinkage 효과",
    subtitle = "점선(y=x): no-pooling / 수평선: 전체 평균\n점이 수평선 쪽으로 이동한 거리 = shrinkage",
    x = "No-pooling 추정 (환자별 평균, mm)",
    y = "Partial-pooling 추정 (계층 모델, mm)",
    color = "Group"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

# ----------------------------------------------------------
# 3-3. 새 환자 예측 — sPT / non-sPT 분리
# ----------------------------------------------------------
new_pt_samples <- data.frame()
for (l in 1:6) {
  for (s in 1:2) {
    for (grp in c("sPT", "nonsPT")) {
      col  <- paste0("width_new_", grp, "[", l, ",", s, "]")
      samp <- posterior[[col]]
      new_pt_samples <- rbind(new_pt_samples, data.frame(
        Level = paste0("T", l),
        Side  = ifelse(s == CONCAVE, "Concave", "Convex"),
        Group = grp,
        Width = samp
      ))
    }
  }
}

p_pred_sPT <- new_pt_samples %>%
  filter(Side == "Concave", Group == "sPT", Width > 0) %>%
  ggplot(aes(x = Level, y = Width)) +
  geom_violin(fill = "#D7191C", alpha = 0.5, trim = TRUE) +
  geom_boxplot(width = 0.12, outlier.shape = NA) +
  geom_hline(yintercept = 2, linetype = "dashed",
             color = "darkred", linewidth = 1) +
  labs(title    = "3-3(A). sPT 새 환자 — Concave 예측 분포",
       subtitle = "점선 아래: 나사 삽입 위험 구간",
       x = "Vertebral Level", y = "Predicted Width (mm)") +
  theme_minimal(base_size = 13)

p_pred_nonsPT <- new_pt_samples %>%
  filter(Side == "Concave", Group == "nonsPT", Width > 0) %>%
  ggplot(aes(x = Level, y = Width)) +
  geom_violin(fill = "#2C7BB6", alpha = 0.5, trim = TRUE) +
  geom_boxplot(width = 0.12, outlier.shape = NA) +
  geom_hline(yintercept = 2, linetype = "dashed",
             color = "darkred", linewidth = 1) +
  labs(title = "3-3(B). non-sPT 새 환자 — Concave 예측 분포",
       x = "Vertebral Level", y = "Predicted Width (mm)") +
  theme_minimal(base_size = 13)

# 핵심 임상 메시지: 위험 확률 히트맵
pred_risk <- new_pt_samples %>%
  filter(Side == "Concave") %>%
  group_by(Level, Group) %>%
  summarise(P_below2 = mean(Width < 2) * 100, .groups = "drop") %>%
  mutate(Group = factor(Group,
           levels = c("sPT", "nonsPT"),
           labels = c("sPT (구조적)", "non-sPT (비구조적)")))

cat("\n=== 3-3. 새 환자 Concave P(width < 2mm) ===\n")
print(pred_risk %>%
  pivot_wider(names_from = Group, values_from = P_below2))

p_risk_heatmap <- ggplot(pred_risk,
                          aes(x = Level, y = Group,
                              fill = P_below2)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(round(P_below2, 0), "%")),
            color = "white", fontface = "bold", size = 6) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#FEE090", high = "#D7191C",
    midpoint = 30, limits = c(0, 100),
    name = "P(width < 2mm)"
  ) +
  labs(
    title    = "3-3(C). 새 환자 Concave width < 2mm 예측 확률",
    subtitle = "이 분석의 최종 임상 메시지: sPT T3/T4 위험도를 확률로 표현",
    x = "Vertebral Level", y = ""
  ) +
  theme_minimal(base_size = 13)

# ----------------------------------------------------------
# 종합 요약
# ----------------------------------------------------------
cat("\n=== STEP 3 종합 요약 ===\n")
cat("σ_patient 중앙값:",
    round(median(posterior$sigma_patient), 2), "mm\n\n")
cat("새 sPT 환자 Concave P(width < 2mm):\n")
for (lv in c("T2", "T3", "T4")) {
  d <- new_pt_samples %>%
    filter(Level == lv, Side == "Concave", Group == "sPT")
  cat(sprintf("  %s: %.1f%%\n", lv, mean(d$Width < 2) * 100))
}

# ----------------------------------------------------------
# 저장
# ----------------------------------------------------------
ggsave(here("output", "insight_eta_ranked.png"),
       p_eta_ranked,   width = 10, height = 6, dpi = 300)
ggsave(here("output", "insight_eta_group.png"),
       p_eta_group,    width = 7,  height = 5, dpi = 300)
ggsave(here("output", "insight_shrinkage.png"),
       p_shrinkage,    width = 8,  height = 6, dpi = 300)
ggsave(here("output", "insight_pred_sPT.png"),
       p_pred_sPT,     width = 8,  height = 5, dpi = 300)
ggsave(here("output", "insight_pred_nonsPT.png"),
       p_pred_nonsPT,  width = 8,  height = 5, dpi = 300)
ggsave(here("output", "insight_risk_heatmap.png"),
       p_risk_heatmap, width = 8,  height = 4, dpi = 300)

cat("\n[STEP 3 완료] 전체 분석 파이프라인 완료.\n")
cat("모든 그래프 → output/ 폴더\n")
