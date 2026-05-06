# ============================================================
# R/step2_bayesian_reanalysis_v2.R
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

posterior <- as.data.frame(fit_pedicle)
CONCAVE   <- 2   # Right = concave (left-sided PT curve)
CONVEX    <- 1

# ----------------------------------------------------------
# 2-1. sPT vs non-sPT 그룹별 μ 사후분포 요약
# ----------------------------------------------------------
mu_summary <- data.frame()
for (l in 1:6) {
  for (s in 1:2) {
    for (grp in c("sPT", "nonsPT")) {
      col  <- paste0("mu_", grp, "[", l, ",", s, "]")
      samp <- posterior[[col]]
      mu_summary <- rbind(mu_summary, data.frame(
        Level     = paste0("T", l),
        Side      = ifelse(s == CONCAVE, "Concave", "Convex"),
        Group     = grp,
        Mean      = mean(samp),
        CI_low    = quantile(samp, 0.025),
        CI_high   = quantile(samp, 0.975),
        CI80_low  = quantile(samp, 0.10),
        CI80_high = quantile(samp, 0.90)
      ))
    }
  }
}

# Concave 비교 그래프
p_mu_concave <- mu_summary %>%
  filter(Side == "Concave") %>%
  ggplot(aes(x = Level, y = Mean,
             color = Group, group = Group)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = CI_low,   ymax = CI_high),
                width = 0.15, linewidth = 0.7) +
  geom_errorbar(aes(ymin = CI80_low, ymax = CI80_high),
                width = 0, linewidth = 2, alpha = 0.4) +
  geom_hline(yintercept = 2, linetype = "dashed",
             color = "darkred", linewidth = 0.8) +
  annotate("text", x = 0.7, y = 2.12,
           label = "2 mm 안전 기준", color = "darkred",
           size = 3.5, hjust = 0) +
  scale_color_manual(
    values = c("sPT" = "#D7191C", "nonsPT" = "#2C7BB6"),
    labels = c("sPT" = "sPT (구조적)", "nonsPT" = "non-sPT")
  ) +
  labs(
    title    = "2-1. Concave μ 사후분포: sPT vs non-sPT",
    subtitle = "굵은 선: 80% CI / 가는 선: 95% CI (논문 Figure 2의 베이즈 버전)",
    x = "Vertebral Level", y = "Posterior Mean (mm)",
    color = "Group"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

# Convex 비교 그래프
p_mu_convex <- mu_summary %>%
  filter(Side == "Convex") %>%
  ggplot(aes(x = Level, y = Mean,
             color = Group, group = Group)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                width = 0.15, linewidth = 0.7) +
  scale_color_manual(
    values = c("sPT" = "#D7191C", "nonsPT" = "#2C7BB6"),
    labels = c("sPT" = "sPT", "nonsPT" = "non-sPT")
  ) +
  labs(title = "2-1. Convex μ 사후분포: sPT vs non-sPT",
       x = "Vertebral Level", y = "Posterior Mean (mm)",
       color = "Group") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

# ----------------------------------------------------------
# 2-2. mu_diff 사후분포: sPT − non-sPT
# ----------------------------------------------------------
diff_summary <- data.frame()
for (l in 1:6) {
  for (s in 1:2) {
    col  <- paste0("mu_diff[", l, ",", s, "]")
    samp <- posterior[[col]]
    diff_summary <- rbind(diff_summary, data.frame(
      Level            = paste0("T", l),
      Side             = ifelse(s == CONCAVE, "Concave", "Convex"),
      Diff_Mean        = mean(samp),
      CI_low           = quantile(samp, 0.025),
      CI_high          = quantile(samp, 0.975),
      P_sPT_narrower   = mean(samp < 0)
    ))
  }
}

cat("=== 2-2. mu_diff (sPT − non-sPT) — Concave ===\n")
cat("음수 = sPT가 더 좁음\n\n")
diff_summary %>%
  filter(Side == "Concave") %>%
  mutate(P_pct = paste0(round(P_sPT_narrower * 100, 1), "%")) %>%
  select(Level, Diff_Mean, CI_low, CI_high, P_pct) %>%
  print()

p_diff_concave <- diff_summary %>%
  filter(Side == "Concave") %>%
  ggplot(aes(x = Level, y = Diff_Mean,
             fill = P_sPT_narrower)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                width = 0.2, linewidth = 0.8) +
  geom_hline(yintercept = 0, color = "gray40", linewidth = 0.8) +
  geom_text(aes(
    label = paste0("P=", round(P_sPT_narrower * 100, 0), "%"),
    y     = ifelse(Diff_Mean < 0, CI_low - 0.08, CI_high + 0.08)
  ), size = 4, fontface = "bold") +
  scale_fill_gradient(low  = "#FFFFCC", high = "#D7191C",
                      name = "P(sPT < non-sPT)") +
  labs(
    title    = "2-2. μ 차이(sPT − non-sPT) 사후분포 — Concave",
    subtitle = "논문 p=0.002(T3), p=0.003(T4)에 대응하는 베이즈 결과",
    x = "Vertebral Level", y = "μ_sPT − μ_non-sPT (mm)"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "right")

# ----------------------------------------------------------
# 2-3. P(μ < 2mm) 히트맵 — 그룹별
# ----------------------------------------------------------
prob_df <- data.frame()
for (l in 1:6) {
  for (s in 1:2) {
    for (grp in c("sPT", "nonsPT")) {
      col  <- paste0("mu_", grp, "[", l, ",", s, "]")
      samp <- posterior[[col]]
      prob_df <- rbind(prob_df, data.frame(
        Level      = paste0("T", l),
        Side       = ifelse(s == CONCAVE, "Concave", "Convex"),
        Group      = grp,
        P_below2mm = mean(samp < 2) * 100
      ))
    }
  }
}

p_heatmap <- prob_df %>%
  filter(Side == "Concave") %>%
  mutate(Group = factor(Group,
           levels = c("sPT", "nonsPT"),
           labels = c("sPT (구조적)", "non-sPT (비구조적)"))) %>%
  ggplot(aes(x = Level, y = Group, fill = P_below2mm)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(round(P_below2mm, 0), "%")),
            color = "white", fontface = "bold", size = 5.5) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#FEE090", high = "#D7191C",
    midpoint = 50, limits = c(0, 100),
    name = "P(μ < 2mm) %"
  ) +
  labs(
    title    = "2-3. Concave μ < 2mm 사후확률 — 그룹별",
    subtitle = "sPT의 T3/T4가 특히 위험한지 수치로 확인",
    x = "Vertebral Level", y = ""
  ) +
  theme_minimal(base_size = 13)

# ----------------------------------------------------------
# 2-4. T2 안전성 (논문 핵심 메시지 확인)
# ----------------------------------------------------------
t2_sPT    <- posterior[["mu_sPT[2,2]"]]
t2_nonsPT <- posterior[["mu_nonsPT[2,2]"]]
t3_sPT    <- posterior[["mu_sPT[3,2]"]]

cat("\n=== 2-4. T2 안전성 핵심 수치 ===\n")
cat("T2 Concave sPT     중앙값:", round(median(t2_sPT), 2),
    "| P(≥2mm):", round(mean(t2_sPT >= 2) * 100, 1), "%\n")
cat("T2 Concave non-sPT 중앙값:", round(median(t2_nonsPT), 2),
    "| P(≥2mm):", round(mean(t2_nonsPT >= 2) * 100, 1), "%\n")
cat("T3 Concave sPT     중앙값:", round(median(t3_sPT), 2),
    "| P(≥2mm):", round(mean(t3_sPT >= 2) * 100, 1), "%\n")
cat("T2 sPT > T3 sPT 사후확률:",
    round(mean(t2_sPT > t3_sPT) * 100, 1), "%\n")

p_t2_focus <- data.frame(
  Level = rep(c("T2 (sPT)", "T3 (sPT)", "T4 (sPT)"),
              each = nrow(posterior)),
  Width = c(posterior[["mu_sPT[2,2]"]],
            posterior[["mu_sPT[3,2]"]],
            posterior[["mu_sPT[4,2]"]])
) %>%
  ggplot(aes(x = Width, fill = Level, color = Level)) +
  geom_density(alpha = 0.4, linewidth = 1) +
  geom_vline(xintercept = 2, linetype = "dashed",
             color = "darkred", linewidth = 1) +
  scale_fill_manual(values  = c("T2 (sPT)" = "#2C7BB6",
                                 "T3 (sPT)" = "#FD8D3C",
                                 "T4 (sPT)" = "#D7191C")) +
  scale_color_manual(values = c("T2 (sPT)" = "#2C7BB6",
                                 "T3 (sPT)" = "#FD8D3C",
                                 "T4 (sPT)" = "#D7191C")) +
  labs(
    title    = "2-4. sPT 그룹 T2/T3/T4 Concave μ 사후분포",
    subtitle = "T2: 분포 전체가 2mm 오른쪽 → 안전\nT3/T4: 2mm 왼쪽에 많이 걸침 → 위험",
    x = "Posterior μ (mm)", y = "Density"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

# ----------------------------------------------------------
# 저장
# ----------------------------------------------------------
ggsave(here("output", "analysis_mu_concave.png"),
       p_mu_concave,   width = 9, height = 6, dpi = 300)
ggsave(here("output", "analysis_mu_convex.png"),
       p_mu_convex,    width = 9, height = 6, dpi = 300)
ggsave(here("output", "analysis_diff_concave.png"),
       p_diff_concave, width = 8, height = 5, dpi = 300)
ggsave(here("output", "analysis_heatmap.png"),
       p_heatmap,      width = 9, height = 4, dpi = 300)
ggsave(here("output", "analysis_t2_focus.png"),
       p_t2_focus,     width = 8, height = 5, dpi = 300)

cat("\n[STEP 2 완료] 그래프 → output/ 폴더\n")
cat("다음 단계: step3_hierarchical_insights_v2.R\n")
