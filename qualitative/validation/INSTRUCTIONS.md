# 사람 검증 절차 (단독 코더용)

이 폴더의 엑셀 파일은 LLM 코딩이 맞는지 사람이 확인하기 위한 것입니다. 논문에서 human–LLM κ를 보고하려면 아래 순서를 지켜야 합니다. 순서가 바뀌면(특히 LLM 결과를 먼저 보면) "blind" 코딩이 아니게 되어 보고할 수 없습니다.

## 0. 시작 전 (중요)
- `outputs/` 폴더(특히 `labels_*.csv`, `runs_*.csv`, `llm_raw/`)와 논문의 Findings는 **열지 마세요**. 엑셀 파일에는 LLM 결과가 들어 있지 않습니다.
- `val` 분할은 `dev` 분할과 **참가자 단위(participant-disjoint)로 완전히 분리**되어 있으며(32명 × 2과제 = 64세션, 참가자 중복 0명), 이 분할의 어떤 발화나 소감문도 논문 본문에 인용되지 않습니다.
- 엑셀의 `codebook` 시트(또는 논문 Appendix B)에서 코드 정의를 먼저 읽으세요. 코드북은 v1.1로 고정되어 있습니다. 코딩하면서 정의를 바꾸고 싶어져도 지금은 메모만 하세요(`note` 열).

## 1. 1차 코딩 (blind)
| 파일 | 단위 | 분량 |
|---|---|---|
| `val_reflections_coding.xlsx` | 세션별 소감문(Q1–Q5) | 64개 |
| `val_turns_coding.xlsx` | 참가자 채팅 메시지 1개(+직전 에이전트 메시지 맥락) | 256개 |

- `coding` 시트에서 해당되는 코드 칸에 1을 입력합니다. 빈칸은 0으로 처리됩니다. 한 단위에 여러 코드를 줄 수 있습니다.
- 다 끝나면 코딩 날짜를 `how_to` 시트의 날짜 칸이나 파일명 메모로 남겨 두세요.
- 예상 시간: 소감문 약 2–3시간, 채팅 턴 약 3–4시간.

## 2. 재코딩 (1차 코딩 후 14일 이상 지나서)
- `recode_reflections.xlsx`(13개), `recode_turns.xlsx`(51개)는 검증 세트에서 무작위로 뽑은 20%입니다.
- 1차 코딩 결과를 보지 말고 처음부터 다시 코딩합니다. 단독 코더라서 코더 간 일치도 대신 **코더 내 일치도(intra-coder κ)** 를 보고합니다.

## 3. 통계 계산
```bash
cd qualitative
uv run python src/07_validation_stats.py --codebook reflections
uv run python src/07_validation_stats.py --codebook turns
uv run python src/10_export_tex.py --paper ../../IJHCI---3-Trajectories
```
- 결과: `outputs/validation_<codebook>.csv` (코드별 κ와 95% CI, PABAK, Gwet AC1, intra-coder κ, 채택 여부).
- 마지막 명령을 실행하면 논문 부록 표의 "pending"이 실제 값으로 바뀝니다. 본문 Table 2와 4.5절의 `\tbd{...}`는 직접 고쳐야 합니다.

## 4. 판정 규칙 (미리 정한 기준, 결과를 본 뒤 바꾸지 않음)
- human–LLM κ ≥ .60이면 그 코드는 채택합니다.
- κ < .60인 코드는 (a) 본문에서 빼거나 탐색적이라고 명시하고, (b) 결과에 중요한 코드라면 전체 단위를 사람이 직접 코딩합니다.
- 검증 세트에서 양성 단위가 10개 미만인 코드(예: `CONSENSUS`, `VERIFY`, `SWITCH_DOUBT`, `PRESSURE`, `GAP`, `PROBE`, `MINIMAL` 등 저빈도 코드)는 κ가 불안정하므로 **Gwet's AC1 및 PABAK**을 함께 보고하고 `'sparse'`로 표시합니다. 특히 핵심 주장을 받치는 저빈도 코드는 검증 세트 κ에만 의존하지 말고, 전체 코퍼스에서 LLM이 양성으로 판정한 사례를 사람이 전수 검수(human audit)하는 것을 권장합니다.
- κ는 불일치를 논의하기 **전** 값을 보고합니다. 불일치를 검토한 뒤 코드북을 고치면 v1.2가 되며, 이 경우 전체를 다시 코딩해야 합니다.

## 5. (선택) 외부 코더
가능하면 연구실 동료 1명에게 소감문 약 50개를 같은 방식으로 코딩받아 inter-coder κ를 추가로 보고하면 심사에서 훨씬 유리합니다.
