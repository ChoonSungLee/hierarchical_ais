# ============================================================
# R/data_hierarchical_v2.R
# ============================================================
# 실행 전 확인사항:
#   1. pedicle_bayes.Rproj를 열어 R Project가 활성화된 상태
#   2. kbpark_modify.xlsm이 data/ 폴더에 있는 상태
#   3. here() 출력이 pedicle_bayes/ 폴더인지 확인
#
# pooling data.R 대비 변경사항:
#   - stan_data에 N_patient, N_level, N_side, patient_id 추가
#   - 그룹 코딩: pooling과 동일하게 Gr 컬럼 직접 사용
#     (Gr == 2 → sPT, Gr == 1 → non-sPT)
# ============================================================

library(here)
library(readxl)
library(tidyverse)

# here() 경로 확인 (반드시 pedicle_bayes/ 가 나와야 함)
cat("=== 프로젝트 루트 경로 ===\n")
cat(here(), "\n\n")

# ----------------------------------------------------------
# 1. 데이터 불러오기
# ----------------------------------------------------------
data_path <- here("data", "kbpark_modify.xlsm")

if (!file.exists(data_path)) {
  stop(paste(
    "데이터 파일을 찾을 수 없습니다.\n",
    "확인 경로:", data_path, "\n",
    "kbpark_modify.xlsm을 data/ 폴더에 넣어주세요."
  ))
}

raw_df <- read_excel(data_path, skip = 1)
cat("데이터 로드 완료:", nrow(raw_df), "행\n\n")

# ----------------------------------------------------------
# 2. Wide → Long 변환
# ----------------------------------------------------------
df_long <- raw_df %>%
  select(ID, 33:66) %>%
  rename_with(~str_remove(., "\\.\\.\\..*"), -ID) %>%
  pivot_longer(cols = -ID, names_to = "key", values_to = "width") %>%
  mutate(
    Level      = str_extract(key, "[TL]\\d+"),
    Side_Label = ifelse(str_detect(key, "Lt"), "Left", "Right")
  ) %>%
  filter(!is.na(width), width > 0) %>%
  filter(Level %in% c("T1", "T2", "T3", "T4", "T5", "T6")) %>%
  mutate(
    level_idx = as.integer(factor(Level,
                  levels = c("T1","T2","T3","T4","T5","T6")))
  )

# ----------------------------------------------------------
# 3. sPT/non-sPT 그룹 정보 합치기
# ----------------------------------------------------------
# pooling data.R과 동일한 방식:
#   A열의 'Gr' 컬럼: 2 = sPT (structural PT curve), 1 = non-sPT

# is_structural 관련 컬럼 모두 제거 (중복 실행 방지)
df_long <- df_long %>%
  select(-starts_with("is_structural"))

group_df <- raw_df %>%
  select(ID, Gr) %>%
  rename(is_structural = Gr) %>%
  mutate(is_structural = case_when(
    is_structural == 2 ~ 1L,   # 2 → sPT (structural)
    is_structural == 1 ~ 0L,   # 1 → non-sPT
    TRUE               ~ NA_integer_
  ))

df_long <- df_long %>%
  left_join(group_df, by = "ID")

cat("그룹 정보 합치기 완료\n")

# 그룹 분포 확인
cat("\n=== 환자별 그룹 분포 ===\n")
df_long %>%
  distinct(ID, is_structural) %>%
  count(is_structural) %>%
  mutate(Group = ifelse(is_structural == 1, "sPT", "non-sPT")) %>%
  print()

# ----------------------------------------------------------
# 4. Stan 데이터 리스트 생성
# ----------------------------------------------------------
stan_data <- list(
  N          = nrow(df_long),
  N_patient  = length(unique(df_long$ID)),
  N_level    = 6,
  N_side     = 2,
  width      = as.numeric(df_long$width),
  patient_id = as.integer(factor(df_long$ID)),
  level_id   = df_long$level_idx,
  side_id    = ifelse(df_long$Side_Label == "Left", 1, 2),
  structural = as.integer(df_long$is_structural)
)

cat("\n=== stan_data 구조 확인 ===\n")
cat("총 관측치(N)     :", stan_data$N, "\n")
cat("총 환자 수       :", stan_data$N_patient, "\n")
cat("sPT 관측치       :", sum(stan_data$structural == 1), "\n")
cat("non-sPT 관측치   :", sum(stan_data$structural == 0), "\n")

cat("\n[완료] stan_data 준비 완료.\n")
cat("다음 단계: main_hierarchical_v2.R 실행\n")
