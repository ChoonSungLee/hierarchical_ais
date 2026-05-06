# ============================================================
# R/data_hierarchical_v2.R
# ============================================================
# 실행 전 확인사항:
#   1. pedicle_bayes.Rproj를 열어 R Project가 활성화된 상태
#   2. kbpark_modify.xlsm이 data/ 폴더에 있는 상태
#   3. here() 출력이 pedicle_bayes/ 폴더인지 확인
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
# ★ 아래 'structural_col'을 엑셀의 실제 컬럼명으로 수정하세요
structural_col <- "structural"

if (structural_col %in% colnames(raw_df)) {

  group_df <- raw_df %>%
    select(ID, all_of(structural_col)) %>%
    rename(is_structural = all_of(structural_col)) %>%
    mutate(is_structural = as.integer(is_structural))

  df_long <- df_long %>%
    left_join(group_df, by = "ID")

  cat("그룹 정보 합치기 완료\n")

} else {

  cat("사용 가능한 컬럼 목록:\n")
  print(colnames(raw_df))
  stop(paste(
    "\n'", structural_col, "' 컬럼을 찾을 수 없습니다.\n",
    "위 컬럼 목록에서 sPT 여부를 나타내는 컬럼명을 확인하고\n",
    "structural_col <- '실제컬럼명' 으로 수정하세요."
  ))

}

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
