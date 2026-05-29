### dataVisualizaiton_SIMA_FINAL.R을 먼저 실행하고 모든 함수가 정의되어 있다고 가정.

## ---------------------------------------------------------
## [OPINION] 시각화하고 싶은 trajectory 그룹 선택
##   - 가능한 값: "always_pos", "always_neg", "mixed"
##   - 아래 op_group 값만 바꿔서,
##     밑에 코드 블럭들을 위에서부터 순서대로 실행하면 됨.
## ---------------------------------------------------------

out_dir <- "./Desktop/github/mutliAgentExperiment_dataAnalysis/visualization"   # 원하는 경로로 수정


#### Always Postiive - opinion

op_group <- "always_pos"   # 여기만 "always_neg" 또는 "mixed" 로 바꾸면 됨


## ---------------------------------------------------------
## [OPINION] 선택한 trajectory 그룹에 속하는 (participant_id, task_type) 추출
## ---------------------------------------------------------

ids_op <- traj_opinion %>%
  dplyr::filter(opinion_traj_group == op_group) %>%
  dplyr::select(participant_id, task_type)

cat("\n[OPINION] 선택한 그룹:", op_group, "\n")
cat(" - trajectory 개수 (participant × task_type):", nrow(ids_op), "\n")
cat(" - 포함된 고유 참가자 수:",
    length(unique(ids_op$participant_id)), "\n")


## ---------------------------------------------------------
## [OPINION] 이 그룹에 해당하는 raw / delta 데이터 만들기
##   - dat_op_raw   : T0~T4 원자료 (opinion)
##   - dat_op_delta : Tk−T0 delta 자료 (opinion_delta, opinion_delta_abs)
## ---------------------------------------------------------

dat_op_raw <- resp_behavior %>%
  dplyr::semi_join(ids_op, by = c("participant_id", "task_type")) %>%
  droplevels()

dat_op_delta <- resp_delta %>%
  dplyr::semi_join(ids_op, by = c("participant_id", "task_type")) %>%
  droplevels()

cat("\n[OPINION] dat_op_raw 행수   :", nrow(dat_op_raw), "\n")
cat("          dat_op_delta 행수 :", nrow(dat_op_delta), "\n")
cat("          (참가자 수:", length(unique(dat_op_raw$participant_id)), ")\n")


## ---------------------------------------------------------
## [OPINION] RAW (T0~T4) 플롯: pattern × time × task_type
##   - dv = "opinion"
##   - pattern-within-time (검은 꺾쇠)
##   - time-within-pattern (색깔 꺾쇠)
##   - 아래 plot_behavior_pretty() 는
##     이미 정의해 둔 최종 시각화 함수를 재사용하는 것.
## ---------------------------------------------------------

# fig_opinion_raw_optraj <- plot_behavior_pretty(
#   data = dat_op_raw,
#   dv   = "opinion",
#   model = NULL,                     # 여기서 새로 LMM 적합해서 꺾쇠 계산
#   p_adjust = p_adj_method,          # 위에서 설정한 Bonferroni
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"   # T0 vs T1~T4
# ) +
# #  ggtitle(paste0("Opinion (Raw Value) – Trajectory group: ", op_group)) +
#   labs(
#     y = "Opinion (Raw Value, -50 to 50)"   # <- 여기에 원하는 라벨 이름 넣기
#   )  +
#   theme(
#     plot.title = element_text(
#       hjust = 0.5,       # 가운데 정렬
#     )
#   )
# 
# print(fig_opinion_raw_optraj)


## ---------------------------------------------------------
## [선택] RAW (T0~T4) + 참가자별 꺾은선 (조금 복잡하지만 직관적인 그림)
## ---------------------------------------------------------

fig_opinion_raw_optraj_indiv <- plot_behavior_pretty(
  data = dat_op_raw,
  dv   = "opinion",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"
)

fig_opinion_raw_optraj_indiv <- add_indiv_lines_to_behavior(
  p           = fig_opinion_raw_optraj_indiv,
  data        = dat_op_raw,
  dv          = "opinion",
  dodge_width = 0.43   # 박스플롯 dodge와 비슷하게
  # sample_n  = 50     # 원하면 일부 참가자만 샘플링
)

fig_opinion_raw_optraj_indiv <- fig_opinion_raw_optraj_indiv +
  labs(
    x = "Time",
    y = "Opinion"
  ) +
  labs(
    y = "Opinion (Raw Value, -50 to 50)"   # <- 여기에 원하는 라벨 이름 넣기
  )  
  #ggtitle(paste0("Opinion (raw + individual lines) – Trajectory group: ", op_group))

print(fig_opinion_raw_optraj_indiv)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_opinion_raw_optraj_indiv-POS")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_opinion_raw_optraj_indiv
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_opinion_raw_optraj_indiv,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)


## ---------------------------------------------------------
## [OPINION] ΔOpinion (signed, Tk−T0) 플롯
##   - dv = "opinion_delta"
##   - resp_delta에서 T1~T4 데이터만 들어있기 때문에
##     time_contrast = "baseline" 은 T1 vs T2~T4 라는 의미가 됨
## ---------------------------------------------------------

fig_opinion_signed_optraj <- plot_behavior_pretty(
  data = dat_op_delta,
  dv   = "opinion_delta",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"   # baseline = T1
)  +
  labs(
    y = "Opinion Delta (Tk-T0)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
  #ggtitle(paste0("ΔOpinion (Tk − T0) – Trajectory group: ", op_group))

print(fig_opinion_signed_optraj)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_opinion_signed_optraj-POS")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_opinion_signed_optraj
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_opinion_signed_optraj,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)

# ## ---------------------------------------------------------
# ## [OPINION] |ΔOpinion| (absolute delta) 플롯
# ##   - dv = "opinion_delta_abs"
# ## ---------------------------------------------------------
# 
# fig_opinion_abs_optraj <- plot_behavior_pretty(
#   data = dat_op_delta,
#   dv   = "opinion_delta_abs",
#   model = NULL,
#   p_adjust = p_adj_method,
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"
# ) 
#   #ggtitle(paste0("|ΔOpinion| – Trajectory group: ", op_group))
# 
# print(fig_opinion_abs_optraj)







#### Always Negative - opinion

op_group <- "always_neg"   # 여기만 "always_neg" 또는 "mixed" 로 바꾸면 됨


## ---------------------------------------------------------
## [OPINION] 선택한 trajectory 그룹에 속하는 (participant_id, task_type) 추출
## ---------------------------------------------------------

ids_op <- traj_opinion %>%
  dplyr::filter(opinion_traj_group == op_group) %>%
  dplyr::select(participant_id, task_type)

cat("\n[OPINION] 선택한 그룹:", op_group, "\n")
cat(" - trajectory 개수 (participant × task_type):", nrow(ids_op), "\n")
cat(" - 포함된 고유 참가자 수:",
    length(unique(ids_op$participant_id)), "\n")


## ---------------------------------------------------------
## [OPINION] 이 그룹에 해당하는 raw / delta 데이터 만들기
##   - dat_op_raw   : T0~T4 원자료 (opinion)
##   - dat_op_delta : Tk−T0 delta 자료 (opinion_delta, opinion_delta_abs)
## ---------------------------------------------------------

dat_op_raw <- resp_behavior %>%
  dplyr::semi_join(ids_op, by = c("participant_id", "task_type")) %>%
  droplevels()

dat_op_delta <- resp_delta %>%
  dplyr::semi_join(ids_op, by = c("participant_id", "task_type")) %>%
  droplevels()

cat("\n[OPINION] dat_op_raw 행수   :", nrow(dat_op_raw), "\n")
cat("          dat_op_delta 행수 :", nrow(dat_op_delta), "\n")
cat("          (참가자 수:", length(unique(dat_op_raw$participant_id)), ")\n")


## ---------------------------------------------------------
## [OPINION] RAW (T0~T4) 플롯: pattern × time × task_type
##   - dv = "opinion"
##   - pattern-within-time (검은 꺾쇠)
##   - time-within-pattern (색깔 꺾쇠)
##   - 아래 plot_behavior_pretty() 는
##     이미 정의해 둔 최종 시각화 함수를 재사용하는 것.
## ---------------------------------------------------------

# fig_opinion_raw_optraj <- plot_behavior_pretty(
#   data = dat_op_raw,
#   dv   = "opinion",
#   model = NULL,                     # 여기서 새로 LMM 적합해서 꺾쇠 계산
#   p_adjust = p_adj_method,          # 위에서 설정한 Bonferroni
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"   # T0 vs T1~T4
# ) +
#   #  ggtitle(paste0("Opinion (Raw Value) – Trajectory group: ", op_group)) +
#   labs(
#     y = "Opinion (Raw Value, -50 to 50)"   # <- 여기에 원하는 라벨 이름 넣기
#   )  +
#   theme(
#     plot.title = element_text(
#       hjust = 0.5,       # 가운데 정렬
#     )
#   )
# 
# print(fig_opinion_raw_optraj)


## ---------------------------------------------------------
## [선택] RAW (T0~T4) + 참가자별 꺾은선 (조금 복잡하지만 직관적인 그림)
## ---------------------------------------------------------

fig_opinion_raw_optraj_indiv <- plot_behavior_pretty(
  data = dat_op_raw,
  dv   = "opinion",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"
)

fig_opinion_raw_optraj_indiv <- add_indiv_lines_to_behavior(
  p           = fig_opinion_raw_optraj_indiv,
  data        = dat_op_raw,
  dv          = "opinion",
  dodge_width = 0.43   # 박스플롯 dodge와 비슷하게
  # sample_n  = 50     # 원하면 일부 참가자만 샘플링
)

fig_opinion_raw_optraj_indiv <- fig_opinion_raw_optraj_indiv +
  labs(
    x = "Time",
    y = "Opinion"
  ) +
  labs(
    y = "Opinion (Raw Value, -50 to 50)"   # <- 여기에 원하는 라벨 이름 넣기
  )  
#ggtitle(paste0("Opinion (raw + individual lines) – Trajectory group: ", op_group))

print(fig_opinion_raw_optraj_indiv)


# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_opinion_raw_optraj_indiv-NEG")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_opinion_raw_optraj_indiv
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_opinion_raw_optraj_indiv,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)

## ---------------------------------------------------------
## [OPINION] ΔOpinion (signed, Tk−T0) 플롯
##   - dv = "opinion_delta"
##   - resp_delta에서 T1~T4 데이터만 들어있기 때문에
##     time_contrast = "baseline" 은 T1 vs T2~T4 라는 의미가 됨
## ---------------------------------------------------------

fig_opinion_signed_optraj <- plot_behavior_pretty(
  data = dat_op_delta,
  dv   = "opinion_delta",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"   # baseline = T1
) +
  labs(
    y = "Opinion Delta (Tk-T0)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
#ggtitle(paste0("ΔOpinion (Tk − T0) – Trajectory group: ", op_group))

print(fig_opinion_signed_optraj)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_opinion_signed_optraj-NEG")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_opinion_signed_optraj
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_opinion_signed_optraj,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)


# ## ---------------------------------------------------------
# ## [OPINION] |ΔOpinion| (absolute delta) 플롯
# ##   - dv = "opinion_delta_abs"
# ## ---------------------------------------------------------
# 
# fig_opinion_abs_optraj <- plot_behavior_pretty(
#   data = dat_op_delta,
#   dv   = "opinion_delta_abs",
#   model = NULL,
#   p_adjust = p_adj_method,
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"
# ) 
# #ggtitle(paste0("|ΔOpinion| – Trajectory group: ", op_group))
# 
# print(fig_opinion_abs_optraj)





#### Mixed - opinion

op_group <- "mixed"   # 여기만 "always_neg" 또는 "mixed" 로 바꾸면 됨


## ---------------------------------------------------------
## [OPINION] 선택한 trajectory 그룹에 속하는 (participant_id, task_type) 추출
## ---------------------------------------------------------

ids_op <- traj_opinion %>%
  dplyr::filter(opinion_traj_group == op_group) %>%
  dplyr::select(participant_id, task_type)

cat("\n[OPINION] 선택한 그룹:", op_group, "\n")
cat(" - trajectory 개수 (participant × task_type):", nrow(ids_op), "\n")
cat(" - 포함된 고유 참가자 수:",
    length(unique(ids_op$participant_id)), "\n")


## ---------------------------------------------------------
## [OPINION] 이 그룹에 해당하는 raw / delta 데이터 만들기
##   - dat_op_raw   : T0~T4 원자료 (opinion)
##   - dat_op_delta : Tk−T0 delta 자료 (opinion_delta, opinion_delta_abs)
## ---------------------------------------------------------

dat_op_raw <- resp_behavior %>%
  dplyr::semi_join(ids_op, by = c("participant_id", "task_type")) %>%
  droplevels()

dat_op_delta <- resp_delta %>%
  dplyr::semi_join(ids_op, by = c("participant_id", "task_type")) %>%
  droplevels()

cat("\n[OPINION] dat_op_raw 행수   :", nrow(dat_op_raw), "\n")
cat("          dat_op_delta 행수 :", nrow(dat_op_delta), "\n")
cat("          (참가자 수:", length(unique(dat_op_raw$participant_id)), ")\n")


## ---------------------------------------------------------
## [OPINION] RAW (T0~T4) 플롯: pattern × time × task_type
##   - dv = "opinion"
##   - pattern-within-time (검은 꺾쇠)
##   - time-within-pattern (색깔 꺾쇠)
##   - 아래 plot_behavior_pretty() 는
##     이미 정의해 둔 최종 시각화 함수를 재사용하는 것.
## ---------------------------------------------------------

# fig_opinion_raw_optraj <- plot_behavior_pretty(
#   data = dat_op_raw,
#   dv   = "opinion",
#   model = NULL,                     # 여기서 새로 LMM 적합해서 꺾쇠 계산
#   p_adjust = p_adj_method,          # 위에서 설정한 Bonferroni
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"   # T0 vs T1~T4
# ) +
#   #  ggtitle(paste0("Opinion (Raw Value) – Trajectory group: ", op_group)) +
#   labs(
#     y = "Opinion (Raw Value, -50 to 50)"   # <- 여기에 원하는 라벨 이름 넣기
#   )  +
#   theme(
#     plot.title = element_text(
#       hjust = 0.5,       # 가운데 정렬
#     )
#   )
# 
# print(fig_opinion_raw_optraj)


## ---------------------------------------------------------
## [선택] RAW (T0~T4) + 참가자별 꺾은선 (조금 복잡하지만 직관적인 그림)
## ---------------------------------------------------------

fig_opinion_raw_optraj_indiv <- plot_behavior_pretty(
  data = dat_op_raw,
  dv   = "opinion",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"
)

fig_opinion_raw_optraj_indiv <- add_indiv_lines_to_behavior(
  p           = fig_opinion_raw_optraj_indiv,
  data        = dat_op_raw,
  dv          = "opinion",
  dodge_width = 0.43   # 박스플롯 dodge와 비슷하게
  # sample_n  = 50     # 원하면 일부 참가자만 샘플링
)

fig_opinion_raw_optraj_indiv <- fig_opinion_raw_optraj_indiv +
  labs(
    x = "Time",
    y = "Opinion"
  ) +
  labs(
    y = "Opinion (Raw Value, -50 to 50)"   # <- 여기에 원하는 라벨 이름 넣기
  )  
#ggtitle(paste0("Opinion (raw + individual lines) – Trajectory group: ", op_group))

print(fig_opinion_raw_optraj_indiv)


# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_opinion_raw_optraj_indiv-MIXED")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_opinion_raw_optraj_indiv
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_opinion_raw_optraj_indiv,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)

## ---------------------------------------------------------
## [OPINION] ΔOpinion (signed, Tk−T0) 플롯
##   - dv = "opinion_delta"
##   - resp_delta에서 T1~T4 데이터만 들어있기 때문에
##     time_contrast = "baseline" 은 T1 vs T2~T4 라는 의미가 됨
## ---------------------------------------------------------

fig_opinion_signed_optraj <- plot_behavior_pretty(
  data = dat_op_delta,
  dv   = "opinion_delta",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"   # baseline = T1
) +
  labs(
    y = "Opinion Delta (Tk-T0)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
#ggtitle(paste0("ΔOpinion (Tk − T0) – Trajectory group: ", op_group))

print(fig_opinion_signed_optraj)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_opinion_signed_optraj-MIXED")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_opinion_signed_optraj
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_opinion_signed_optraj,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)

## ---------------------------------------------------------
## [OPINION] |ΔOpinion| (absolute delta) 플롯
##   - dv = "opinion_delta_abs"
## ---------------------------------------------------------

fig_opinion_abs_optraj <- plot_behavior_pretty(
  data = dat_op_delta,
  dv   = "opinion_delta_abs",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"
) +
  labs(
    y = "|Opinion Delta| (Tk-T0)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
#ggtitle(paste0("|ΔOpinion| – Trajectory group: ", op_group))

print(fig_opinion_abs_optraj)


# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_opinion_abs_optraj-MIXED")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_opinion_abs_optraj
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_opinion_abs_optraj,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)






###### 여기서부터는 CONFIDENCE  ######

## ---------------------------------------------------------
## [CONFIDENCE] 시각화하고 싶은 trajectory 그룹 선택
##   - 가능한 값: "always_pos", "always_neg", "mixed"
## ---------------------------------------------------------



# Always positive - confidence

cf_group <- "always_pos"   # "always_neg", "mixed" 로 바꿔 가면서 사용

## ---------------------------------------------------------
## [CONFIDENCE] 선택한 trajectory 그룹에 속하는 (participant_id, task_type) 추출
## ---------------------------------------------------------

ids_cf <- traj_conf %>%
  dplyr::filter(conf_traj_group == cf_group) %>%
  dplyr::select(participant_id, task_type)

cat("\n[CONFIDENCE] 선택한 그룹:", cf_group, "\n")
cat(" - trajectory 개수 (participant × task_type):", nrow(ids_cf), "\n")
cat(" - 포함된 고유 참가자 수:",
    length(unique(ids_cf$participant_id)), "\n")


## ---------------------------------------------------------
## [CONFIDENCE] 이 그룹에 해당하는 raw / delta 데이터 만들기
##   - dat_cf_raw   : T0~T4 원자료 (confidence)
##   - dat_cf_delta : Tk−T0 delta 자료 (conf_delta, conf_delta_abs)
## ---------------------------------------------------------

dat_cf_raw <- resp_behavior %>%
  dplyr::semi_join(ids_cf, by = c("participant_id", "task_type")) %>%
  droplevels()

dat_cf_delta <- resp_delta %>%
  dplyr::semi_join(ids_cf, by = c("participant_id", "task_type")) %>%
  droplevels()

cat("\n[CONFIDENCE] dat_cf_raw 행수   :", nrow(dat_cf_raw), "\n")
cat("             dat_cf_delta 행수 :", nrow(dat_cf_delta), "\n")
cat("             (참가자 수:", length(unique(dat_cf_raw$participant_id)), ")\n")

# ## ---------------------------------------------------------
# ## [CONFIDENCE] RAW (T0~T4) 플롯
# ##   - dv = "confidence"
# ## ---------------------------------------------------------
# 
# fig_conf_raw_cftraj <- plot_behavior_pretty(
#   data = dat_cf_raw,
#   dv   = "confidence",
#   model = NULL,
#   p_adjust = p_adj_method,
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"
# ) +
#   labs(
#     y = "Confidence (Raw Value, 0 to 100)"   # <- 여기에 원하는 라벨 이름 넣기
#   ) 
# 
# #  ggtitle(paste0("Confidence (raw) – Trajectory group: ", cf_group))
# 
# print(fig_conf_raw_cftraj)



## ---------------------------------------------------------
## [선택] RAW + 참가자별 꺾은선
## ---------------------------------------------------------

fig_conf_raw_cftraj_indiv <- plot_behavior_pretty(
  data = dat_cf_raw,
  dv   = "confidence",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"
)

fig_conf_raw_cftraj_indiv <- add_indiv_lines_to_behavior(
  p           = fig_conf_raw_cftraj_indiv,
  data        = dat_cf_raw,
  dv          = "confidence",
  dodge_width = 0.43
)

fig_conf_raw_cftraj_indiv <- fig_conf_raw_cftraj_indiv +
  labs(
    x = "Time",
    y = "Confidence"
  ) +
  labs(
    y = "Confidence (Raw Value, 0 to 100)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
  # ggtitle(paste0("Confidence (raw + individual lines) – Trajectory group: ", cf_group))

print(fig_conf_raw_cftraj_indiv)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_conf_raw_cftraj_indiv-POS")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_conf_raw_cftraj_indiv
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_conf_raw_cftraj_indiv,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)


## ---------------------------------------------------------
## [CONFIDENCE] ΔConfidence (signed, Tk−T0) 플롯
##   - dv = "conf_delta"
## ---------------------------------------------------------

fig_conf_signed_cftraj <- plot_behavior_pretty(
  data = dat_cf_delta,
  dv   = "conf_delta",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"   # baseline = T1
) +
  labs(
    y = "Confidence Delta (Tk-T0)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
 # ggtitle(paste0("ΔConfidence (Tk − T0) – Trajectory group: ", cf_group))

print(fig_conf_signed_cftraj)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_conf_signed_cftraj-POS")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_conf_signed_cftraj
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_conf_signed_cftraj,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)

# ## ---------------------------------------------------------
# ## [CONFIDENCE] |ΔConfidence| (absolute delta) 플롯
# ##   - dv = "conf_delta_abs"
# ## ---------------------------------------------------------
# 
# fig_conf_abs_cftraj <- plot_behavior_pretty(
#   data = dat_cf_delta,
#   dv   = "conf_delta_abs",
#   model = NULL,
#   p_adjust = p_adj_method,
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"
# ) 
#   #ggtitle(paste0("|ΔConfidence| – Trajectory group: ", cf_group))
# 
# print(fig_conf_abs_cftraj)






### Always Negative - confidence

cf_group <- "always_neg"   # "always_neg", "mixed" 로 바꿔 가면서 사용

## ---------------------------------------------------------
## [CONFIDENCE] 선택한 trajectory 그룹에 속하는 (participant_id, task_type) 추출
## ---------------------------------------------------------

ids_cf <- traj_conf %>%
  dplyr::filter(conf_traj_group == cf_group) %>%
  dplyr::select(participant_id, task_type)

cat("\n[CONFIDENCE] 선택한 그룹:", cf_group, "\n")
cat(" - trajectory 개수 (participant × task_type):", nrow(ids_cf), "\n")
cat(" - 포함된 고유 참가자 수:",
    length(unique(ids_cf$participant_id)), "\n")


## ---------------------------------------------------------
## [CONFIDENCE] 이 그룹에 해당하는 raw / delta 데이터 만들기
##   - dat_cf_raw   : T0~T4 원자료 (confidence)
##   - dat_cf_delta : Tk−T0 delta 자료 (conf_delta, conf_delta_abs)
## ---------------------------------------------------------

dat_cf_raw <- resp_behavior %>%
  dplyr::semi_join(ids_cf, by = c("participant_id", "task_type")) %>%
  droplevels()

dat_cf_delta <- resp_delta %>%
  dplyr::semi_join(ids_cf, by = c("participant_id", "task_type")) %>%
  droplevels()

cat("\n[CONFIDENCE] dat_cf_raw 행수   :", nrow(dat_cf_raw), "\n")
cat("             dat_cf_delta 행수 :", nrow(dat_cf_delta), "\n")
cat("             (참가자 수:", length(unique(dat_cf_raw$participant_id)), ")\n")

# ## ---------------------------------------------------------
# ## [CONFIDENCE] RAW (T0~T4) 플롯
# ##   - dv = "confidence"
# ## ---------------------------------------------------------
# 
# fig_conf_raw_cftraj <- plot_behavior_pretty(
#   data = dat_cf_raw,
#   dv   = "confidence",
#   model = NULL,
#   p_adjust = p_adj_method,
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"
# ) +
#   labs(
#     y = "Confidence (Raw Value, 0 to 100)"   # <- 여기에 원하는 라벨 이름 넣기
#   ) 
# 
# #  ggtitle(paste0("Confidence (raw) – Trajectory group: ", cf_group))
# 
# print(fig_conf_raw_cftraj)



## ---------------------------------------------------------
## [선택] RAW + 참가자별 꺾은선
## ---------------------------------------------------------

fig_conf_raw_cftraj_indiv <- plot_behavior_pretty(
  data = dat_cf_raw,
  dv   = "confidence",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"
)

fig_conf_raw_cftraj_indiv <- add_indiv_lines_to_behavior(
  p           = fig_conf_raw_cftraj_indiv,
  data        = dat_cf_raw,
  dv          = "confidence",
  dodge_width = 0.43
)

fig_conf_raw_cftraj_indiv <- fig_conf_raw_cftraj_indiv +
  labs(
    x = "Time",
    y = "Confidence"
  ) +
  labs(
    y = "Confidence (Raw Value, 0 to 100)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
# ggtitle(paste0("Confidence (raw + individual lines) – Trajectory group: ", cf_group))

print(fig_conf_raw_cftraj_indiv)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_conf_raw_cftraj_indiv-NEG")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_conf_raw_cftraj_indiv
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_conf_raw_cftraj_indiv,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)


## ---------------------------------------------------------
## [CONFIDENCE] ΔConfidence (signed, Tk−T0) 플롯
##   - dv = "conf_delta"
## ---------------------------------------------------------

fig_conf_signed_cftraj <- plot_behavior_pretty(
  data = dat_cf_delta,
  dv   = "conf_delta",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"   # baseline = T1
) +
  labs(
    y = "Confidence Delta (Tk-T0)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
# ggtitle(paste0("ΔConfidence (Tk − T0) – Trajectory group: ", cf_group))

print(fig_conf_signed_cftraj)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_conf_signed_cftraj-NEG")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_conf_signed_cftraj
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_conf_signed_cftraj,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)




# ## ---------------------------------------------------------
# ## [CONFIDENCE] |ΔConfidence| (absolute delta) 플롯
# ##   - dv = "conf_delta_abs"
# ## ---------------------------------------------------------
# 
# fig_conf_abs_cftraj <- plot_behavior_pretty(
#   data = dat_cf_delta,
#   dv   = "conf_delta_abs",
#   model = NULL,
#   p_adjust = p_adj_method,
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"
# ) 
#   #ggtitle(paste0("|ΔConfidence| – Trajectory group: ", cf_group))
# 
# print(fig_conf_abs_cftraj)





# Mixed - confidence

cf_group <- "mixed"   # "always_neg", "mixed" 로 바꿔 가면서 사용

## ---------------------------------------------------------
## [CONFIDENCE] 선택한 trajectory 그룹에 속하는 (participant_id, task_type) 추출
## ---------------------------------------------------------

ids_cf <- traj_conf %>%
  dplyr::filter(conf_traj_group == cf_group) %>%
  dplyr::select(participant_id, task_type)

cat("\n[CONFIDENCE] 선택한 그룹:", cf_group, "\n")
cat(" - trajectory 개수 (participant × task_type):", nrow(ids_cf), "\n")
cat(" - 포함된 고유 참가자 수:",
    length(unique(ids_cf$participant_id)), "\n")


## ---------------------------------------------------------
## [CONFIDENCE] 이 그룹에 해당하는 raw / delta 데이터 만들기
##   - dat_cf_raw   : T0~T4 원자료 (confidence)
##   - dat_cf_delta : Tk−T0 delta 자료 (conf_delta, conf_delta_abs)
## ---------------------------------------------------------

dat_cf_raw <- resp_behavior %>%
  dplyr::semi_join(ids_cf, by = c("participant_id", "task_type")) %>%
  droplevels()

dat_cf_delta <- resp_delta %>%
  dplyr::semi_join(ids_cf, by = c("participant_id", "task_type")) %>%
  droplevels()

cat("\n[CONFIDENCE] dat_cf_raw 행수   :", nrow(dat_cf_raw), "\n")
cat("             dat_cf_delta 행수 :", nrow(dat_cf_delta), "\n")
cat("             (참가자 수:", length(unique(dat_cf_raw$participant_id)), ")\n")

# ## ---------------------------------------------------------
# ## [CONFIDENCE] RAW (T0~T4) 플롯
# ##   - dv = "confidence"
# ## ---------------------------------------------------------
# 
# fig_conf_raw_cftraj <- plot_behavior_pretty(
#   data = dat_cf_raw,
#   dv   = "confidence",
#   model = NULL,
#   p_adjust = p_adj_method,
#   add_time_contrasts = TRUE,
#   time_contrast      = "baseline"
# ) +
#   labs(
#     y = "Confidence (Raw Value, 0 to 100)"   # <- 여기에 원하는 라벨 이름 넣기
#   ) 
# 
# #  ggtitle(paste0("Confidence (raw) – Trajectory group: ", cf_group))
# 
# print(fig_conf_raw_cftraj)



## ---------------------------------------------------------
## [선택] RAW + 참가자별 꺾은선
## ---------------------------------------------------------

fig_conf_raw_cftraj_indiv <- plot_behavior_pretty(
  data = dat_cf_raw,
  dv   = "confidence",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"
)

fig_conf_raw_cftraj_indiv <- add_indiv_lines_to_behavior(
  p           = fig_conf_raw_cftraj_indiv,
  data        = dat_cf_raw,
  dv          = "confidence",
  dodge_width = 0.43
)

fig_conf_raw_cftraj_indiv <- fig_conf_raw_cftraj_indiv +
  labs(
    x = "Time",
    y = "Confidence"
  ) +
  labs(
    y = "Confidence (Raw Value, 0 to 100)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
# ggtitle(paste0("Confidence (raw + individual lines) – Trajectory group: ", cf_group))

print(fig_conf_raw_cftraj_indiv)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_conf_raw_cftraj_indiv-MIXED")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_conf_raw_cftraj_indiv
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_conf_raw_cftraj_indiv,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)

## ---------------------------------------------------------
## [CONFIDENCE] ΔConfidence (signed, Tk−T0) 플롯
##   - dv = "conf_delta"
## ---------------------------------------------------------

fig_conf_signed_cftraj <- plot_behavior_pretty(
  data = dat_cf_delta,
  dv   = "conf_delta",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"   # baseline = T1
)+
  labs(
    y = "Confidence Delta (-100 to 100)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
# ggtitle(paste0("ΔConfidence (Tk − T0) – Trajectory group: ", cf_group))

print(fig_conf_signed_cftraj)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_conf_signed_cftraj-MIXED")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_conf_signed_cftraj
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_conf_signed_cftraj,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)


## ---------------------------------------------------------
## [CONFIDENCE] |ΔConfidence| (absolute delta) 플롯
##   - dv = "conf_delta_abs"
## ---------------------------------------------------------

fig_conf_abs_cftraj <- plot_behavior_pretty(
  data = dat_cf_delta,
  dv   = "conf_delta_abs",
  model = NULL,
  p_adjust = p_adj_method,
  add_time_contrasts = TRUE,
  time_contrast      = "baseline"
)+
  labs(
    y = "|Confidence Delta| (0 to 100)"   # <- 여기에 원하는 라벨 이름 넣기
  ) 
  #ggtitle(paste0("|ΔConfidence| – Trajectory group: ", cf_group))

print(fig_conf_abs_cftraj)

# 4) 파일명 베이스(필요하면 cf_group 등으로 구분 가능)
file_base <- file.path(out_dir, "fig_conf_abs_cftraj-MIXED")

# 5) 현재 플롯 창 크기/비율 그대로 저장
ggsave(
  filename = paste0(file_base, ".pdf"),
  plot     = fig_conf_abs_cftraj
  # width/height 미지정 → 현재 디바이스 크기 사용
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot     = fig_conf_abs_cftraj,
  dpi      = 300   # 논문용이면 300~600 추천
  # width/height 미지정 → 현재 디바이스 크기 사용
)








######## RAW Data Visualization
# ---------- (한 번만) 기본 설정 ----------
time_levels_raw <- c("T0","T1","T2","T3","T4")

# pattern aesthetics가 이미 있으면 그걸 쓰고, 없으면 기본값
pattern_levels0 <- if (exists("pattern_levels")) pattern_levels else c("Majority","Minority","Diffusion")
pattern_fill0   <- if (exists("pattern_fill"))   pattern_fill   else c("Majority"="#e3f2fd", "Minority"="#ffe0b2", "Diffusion"="#e0f2f1")
pattern_color0  <- if (exists("pattern_color"))  pattern_color  else c("Majority"="#1f77b4","Minority"="#ff7f0e","Diffusion"="#2ca02c")

# box/line 정렬용 dodge 폭 (지금 네 코드에서 add_indiv_lines_to_behavior에 0.43을 쓰고 있어서 그걸 기본으로)
dodge_w_raw <- 0.43

traj_suffix <- function(g) {
  c(always_pos="POS", always_neg="NEG", mixed="MIXED")[[g]]
}

# ggplot의 dodge와 동일한 offset 계산
get_dodge_offsets_local <- function(levels, dodge_width) {
  n <- length(levels)
  offs <- ((seq_len(n) - 1) - (n - 1) / 2) * (dodge_width / n)
  stats::setNames(offs, levels)
}

# ---------- 핵심: RAW boxplot + individual trajectories + task_type 세로 facet ----------
plot_raw_box_with_traj <- function(
    data, dv, ylab,
    ylims = NULL,
    dodge_width = dodge_w_raw,
    indiv_alpha = 0.18,
    indiv_linewidth = 0.25,
    
    # --- NEW: raw points ---
    show_points = TRUE,
    point_jitter = TRUE,
    point_jitter_width = NULL,  # NULL이면 box 폭 기준으로 자동
    point_size = 0.55,
    point_alpha = 0.35,
    point_seed  = 1
) {
  dat <- data %>%
    dplyr::mutate(
      pattern   = factor(pattern, levels = pattern_levels0),
      task_type = factor(task_type, levels = c("Normative","Informative")),
      timeF     = factor(timeF, levels = time_levels_raw),
      time_idx  = as.numeric(timeF)
    )
  
  offs <- get_dodge_offsets_local(pattern_levels0, dodge_width)
  
  dat <- dat %>%
    dplyr::mutate(
      x = time_idx + offs[as.character(pattern)]
    )
  
  box_w <- (dodge_width / length(pattern_levels0)) * 0.9
  
  # ---- NEW: point x (deterministic jitter so print==save) ----
  dat_pt <- dat
  if (show_points) {
    jw <- if (is.null(point_jitter_width)) box_w * 0.35 else point_jitter_width
    
    if (point_jitter) {
      if (requireNamespace("withr", quietly = TRUE)) {
        dat_pt <- withr::with_seed(point_seed, {
          dat_pt %>% dplyr::mutate(x_pt = x + stats::runif(dplyr::n(), -jw, jw))
        })
      } else {
        set.seed(point_seed)
        dat_pt <- dat_pt %>% dplyr::mutate(x_pt = x + stats::runif(dplyr::n(), -jw, jw))
      }
    } else {
      dat_pt <- dat_pt %>% dplyr::mutate(x_pt = x)
    }
  }
  
  ggplot2::ggplot(dat, ggplot2::aes(x = x, y = .data[[dv]])) +
    # (1) boxplot
    ggplot2::geom_boxplot(
      ggplot2::aes(
        fill  = pattern,
        color = pattern,
        group = interaction(time_idx, pattern)
      ),
      width = box_w,
      outlier.shape = 1, outlier.size = 1.6,
      alpha = 0.90,
      linewidth = 0.3
    ) +
    # (2) individual trajectories (on top of boxes)
    ggplot2::geom_line(
      ggplot2::aes(group = interaction(participant_id, task_type), color = pattern),
      alpha = indiv_alpha, linewidth = indiv_linewidth
    ) +
    # (3) NEW: raw points (small dots)
    {if (show_points)
      ggplot2::geom_point(
        data = dat_pt,
        ggplot2::aes(x = x_pt, y = .data[[dv]], color = pattern),
        inherit.aes = FALSE,
        size = point_size,
        alpha = point_alpha
      )
    } +
    # Normative/Informative를 위아래로
    ggplot2::facet_wrap(~ task_type, ncol = 1) +
    ggplot2::scale_x_continuous(
      breaks = 1:5,
      labels = time_levels_raw,
      minor_breaks = NULL,
      expand = ggplot2::expansion(mult = c(0.02, 0.02))
    ) +
    ggplot2::scale_fill_manual(values = pattern_fill0,  breaks = pattern_levels0, name = NULL) +
    ggplot2::scale_color_manual(values = pattern_color0, breaks = pattern_levels0, name = NULL) +
    ggplot2::labs(x = "Time", y = ylab) +
    ggplot2::coord_cartesian(ylim = ylims, clip = "off") +
    ggplot2::theme_gray(base_size = 12) +
    ggplot2::theme(
      legend.position  = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      axis.title.x     = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
      axis.title.y     = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
      plot.margin      = ggplot2::margin(t = 8, r = 8, b = 6, l = 8)
    )
}




#### Opinion
op_group <- "always_pos"
op_group <- "always_neg" 
op_group <- "mixed" # "always_neg", "mixed" 로 바꿔가며 한 번씩 실행

ids_op <- traj_opinion %>%
  dplyr::filter(opinion_traj_group == op_group) %>%
  dplyr::select(participant_id, task_type)

dat_op_raw <- resp_behavior %>%
  dplyr::semi_join(ids_op, by = c("participant_id","task_type")) %>%
  droplevels()

cat("\n[OPINION RAW] group =", op_group,
    "| rows =", nrow(dat_op_raw),
    "| n(participant) =", dplyr::n_distinct(dat_op_raw$participant_id), "\n")

fig_opinion_raw_boxtraj <- plot_raw_box_with_traj(
  data = dat_op_raw,
  dv   = "opinion",
  ylab = "Opinion (Flipped Raw Value, -50 to 50)",
  ylims = c(-50, 52),
  show_points = TRUE,
  point_jitter = FALSE   # 점을 정확히 선 위에만 두고 싶으면 FALSE
)


print(fig_opinion_raw_boxtraj)


# 저장
file_base <- file.path(out_dir, paste0("fig_opinion_raw_boxTraj-", traj_suffix(op_group)))

ggsave(paste0(file_base, ".pdf"), fig_opinion_raw_boxtraj)
ggsave(paste0(file_base, ".png"), fig_opinion_raw_boxtraj, dpi = 300)






##### Confidence

cf_group <- "always_pos"  # "always_neg", "mixed"

ids_cf <- traj_conf %>%
  dplyr::filter(conf_traj_group == cf_group) %>%
  dplyr::select(participant_id, task_type)

dat_cf_raw <- resp_behavior %>%
  dplyr::semi_join(ids_cf, by = c("participant_id","task_type")) %>%
  droplevels()

cat("\n[CONF RAW] group =", cf_group,
    "| rows =", nrow(dat_cf_raw),
    "| n(participant) =", dplyr::n_distinct(dat_cf_raw$participant_id), "\n")

fig_conf_raw_boxtraj <- plot_raw_box_with_traj(
  data = dat_cf_raw,
  dv   = "confidence",
  ylab = "Confidence (Raw Value, 0 to 100)",
  ylims = c(0, 102),
  show_points = FALSE
)

print(fig_conf_raw_boxtraj)


# 저장
file_base <- file.path(out_dir, paste0("fig_conf_raw_boxTraj-", traj_suffix(cf_group)))

ggsave(paste0(file_base, ".pdf"), fig_conf_raw_boxtraj)
ggsave(paste0(file_base, ".png"), fig_conf_raw_boxtraj, dpi = 300)




# singed flip 됐는지 확인 코드:
if ("opinion_raw" %in% names(resp_behavior)) {
  chk <- resp_behavior %>%
    dplyr::group_by(participant_id, task_type) %>%
    dplyr::summarise(
      t0_raw = opinion_raw[timeF == "T0"][1],
      t0     = opinion[timeF == "T0"][1],
      .groups = "drop"
    ) %>%
    dplyr::summarise(
      n_t0_neg_raw    = sum(t0_raw < 0, na.rm = TRUE),
      n_flipped_to_pos = sum(t0_raw < 0 & t0 > 0, na.rm = TRUE)
    )
  print(chk)
} else {
  message("resp_behavior에 opinion_raw가 없어서 flip 검증을 못 했어. (현재 resp_behavior 생성 로직 확인 필요)")
}


