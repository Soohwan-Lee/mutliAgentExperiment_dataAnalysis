# 사람 검증 절차 (codebook v1.2)

이 폴더의 파일로 LLM 코딩이 맞는지 사람이 확인합니다. 논문에서 human–LLM κ를 보고하려면 아래 순서를 지켜야 합니다. 특히 LLM 결과를 먼저 보면 "blind" 코딩이 아니게 되어 그 값은 보고할 수 없습니다.

## 0. 시작 전 (중요)
- `outputs/` 폴더(`labels_*.csv`, `runs_*.csv`, `llm_raw/`)와 논문 Findings는 **열지 마세요**. 코딩 앱과 엑셀 파일에는 LLM 결과가 들어 있지 않습니다.
- `val` 분할은 `dev` 분할과 **참가자 단위로 완전히 분리**되어 있습니다(32명 × 2과제 = 64세션, 겹치는 참가자 0명). 이 분할의 발화나 소감문은 논문에 인용되지 않습니다.
- 코드북은 **v1.2로 고정**되어 있습니다. 앱의 `?` 키나 각 코드 옆 ⓘ로 정의를 볼 수 있습니다. 코딩하다 정의를 바꾸고 싶어져도 지금은 메모만 남기세요(앱의 notes 칸).

## 1. 1차 코딩 (blind) — 코딩 앱 사용 (권장)
`coding_app/` 폴더의 HTML 파일을 브라우저(Chrome/Safari)로 더블클릭해 엽니다. 인터넷 연결은 필요 없습니다.

| 파일 | 단위 | 분량 | 예상 시간 |
|---|---|---|---|
| `coding_app/val_reflections.html` | 세션별 소감문(Q1–Q5) | 64개 | 약 2시간 |
| `coding_app/val_turns.html` | 참가자 채팅 메시지 1개(+직전 에이전트 메시지 맥락) | 256개 | 약 3시간 |

사용법:
- 처음에 코더 이니셜을 입력합니다(예: `SL`). 진행 상황은 브라우저에 자동 저장되므로 창을 닫았다가 다시 열어도 이어서 할 수 있습니다.
- 코드는 클릭하거나 단축키(화면에 표시된 `1 2 3 … q w e …`)로 켜고 끕니다. `←/→` 또는 `Enter`로 단위를 이동합니다.
- 애매한 단위는 `unsure`를 체크하고 notes에 이유를 적습니다. 그래도 가장 맞다고 생각하는 코드는 반드시 고르세요.
- 끝나면 **Export CSV**를 눌러 `val_reflections_<이니셜>.csv`, `val_turns_<이니셜>.csv`로 이 `validation/` 폴더에 저장합니다. 다른 컴퓨터에서 이어서 하려면 이 CSV를 **Import**하면 됩니다.
- 엑셀(`val_*_coding.xlsx`)로 코딩해도 됩니다. 해당 칸에 1을 입력하고, 빈칸은 0으로 처리됩니다.

## 2. 두 번째 코더 (강력 권장)
코더가 한 명뿐이면 심사에서 가장 먼저 지적받습니다. 연구실 동료 1명에게 다음을 부탁하세요.
- **필수:** `val_reflections.html` 64개 (약 2시간). **가능하면:** `val_turns.html`의 앞쪽 128개 (약 1.5시간).
- 같은 파일을 보내고, 코드북을 30분쯤 같이 읽은 뒤 서로 상의하지 않고 각자 코딩합니다. 동료에게도 `outputs/`와 논문을 보여주지 마세요.
- 결과 CSV(`val_reflections_<동료이니셜>.csv`)를 받아 4단계의 `--coder2`로 넣습니다. 그러면 human–human κ가 human–LLM κ 옆에 함께 보고됩니다.

## 3. 재코딩 (1차 코딩 후 14일 이상 지나서)
- `coding_app/recode_reflections.html`(13개)과 `coding_app/recode_turns.html`(51개)은 val에서 무작위로 뽑은 20%입니다.
- 1차 결과를 보지 말고 처음부터 다시 코딩합니다. 이 값은 **코더 내 일치도(intra-coder κ)** 로 보고합니다.

## 4. 통계 계산
```bash
cd qualitative
uv run python src/07_validation_stats.py --codebook reflections \
    --human validation/val_reflections_SL.csv \
    --recode validation/recode_reflections_SL.csv \
    --coder2 validation/val_reflections_XX.csv
uv run python src/07_validation_stats.py --codebook turns \
    --human validation/val_turns_SL.csv --recode validation/recode_turns_SL.csv
uv run python src/10_export_tex.py --paper ../../IJHCI---3-Trajectories
```
- 결과는 `outputs/validation_<codebook>.csv`에 저장됩니다. 코드별 κ와 95% CI, PABAK, Gwet AC1, intra-coder κ, 두 번째 코더 κ, 채택 여부가 들어 있습니다.
- 마지막 명령을 실행하면 논문 부록 표의 "pending"이 실제 값으로 바뀝니다. 본문의 `\tbd{...}`는 직접 고쳐야 합니다.

## 5. 판정 규칙 (미리 정한 기준이므로 결과를 본 뒤 바꾸지 않습니다)
- human–LLM κ ≥ .60이면 그 코드를 채택합니다.
- κ < .60인 코드는 (a) 본문에서 빼거나 탐색적이라고 명시하고, (b) 결과에 중요한 코드라면 전체 단위를 사람이 직접 코딩합니다.
- val에서 양성 단위가 10개 미만인 저빈도 코드는 κ가 불안정합니다. 이런 코드는 AC1과 PABAK을 함께 보고하고 `sparse`로 표시합니다.
- κ는 불일치를 논의하기 **전**의 값을 보고합니다.

## 6. 저빈도 코드 전수 검수 (blind 코딩과 통계 계산이 모두 끝난 뒤에)
```bash
uv run python src/06b_coding_app.py --audit
```
- `coding_app/audit_reflections.html`과 `coding_app/audit_turns.html`이 생깁니다. 전체 코퍼스에서 LLM이 저빈도 코드(전체 양성 30개 미만)를 붙인 단위만 모아 놓은 파일입니다.
- 이 파일은 blind가 아닙니다. LLM이 붙인 코드가 점선 테두리로 미리 체크되어 있고, 각 단위마다 맞으면 그대로 두고 틀리면 해제합니다.
- 결과는 "LLM 양성 중 사람이 확인한 비율(precision)"로 보고합니다. 반드시 1–4단계가 끝난 뒤에 하세요.
