# Cable actuation pilot: preparation report

- 작성일: 2026-12-01
- 기준 commit: `374851af2698c30b00f2d4b35feaf1d6e3c80cb1`
- 작업 브랜치: `diag/cable-actuation-pilot-v1`
- native 제출: **0회**. 이 보고서는 portable 준비와 vendor read-only gate 준비만 다룹니다.
- 기존 fixed-anchor family, main, private worktree는 수정하지 않았습니다.

## 1. 구현 범위

| 파일 | 역할 |
|---|---|
| `src/cable_actuation_contract.py` | `actuated_fivepoint_sail_v1` 계약. start→end 축, local transform, 절대 `total_m`, ACT-P/N/H/D/C branch graph, 미승인 screening·budget freeze |
| `src/prepare_cable_actuation_case.py` | ACT-P/N/H/D/C deck 생성. actuated cable initial stress만 제거, transform 삽입, step append, SRP CLOAD 생성, stage deck 재검증 |
| `src/run_cable_actuation_pilot.py` | stage별 mock/native 실행, per-stage budget, active-job guard, receipt lineage, resume, label/digest 검증 |
| `src/evaluate_cable_recovery.py` | quadratic shell shape function 기반 면적가중 RMS, fixed-direction tilt, cable 축력·tension margin, patch stress. 누락 필드는 unavailable |
| `src/check_vendor_odb_readonly.py` | ODB read-only extraction gate. 기본 dry-run, `--execute`는 source digest token 필요, ODB 전후 digest 확인 |
| `tests/` | 새 portable 테스트 47개 |

핵심 guard:

- 새 family는 `fixed_anchor_cable_supported_v1`을 재정의하지 않습니다.
- actuated end는 source deck에서 U1–U6이 모두 0으로 고정돼 있어야 합니다.
- stage는 절대 총변위만 받습니다. `delta`, `increment` key는 거부합니다.
- ACT-N/H는 처방값을 바꾸지 않고, ACT-D는 defect end 하나, ACT-C는 recovery end만 바꿉니다.
- ACT-P는 모든 actuated end의 absolute total을 요구합니다.
- amplitude ramp는 이 preparation에서 명시적으로 거부합니다(step-linear only).
- `*Boundary, OP=NEW`, source `*Cload`, source `*Amplitude`, source `*Transform`, restart, spring/dashpot은 base deck에서 거부합니다.
- stage deck은 step chain, transform 축, effective BC ledger, CLOAD `op=NEW`, initial-stress 제거, coupling/tie/surface 불변을 재검증합니다.
- exported U/COORD NPZ를 완전한 restart state로 취급하지 않습니다. 각 branch는 검증된 parent receipt/state에서 full replay로 준비합니다.
- actuator end의 U는 0이 아니라 해당 시점의 처방 총값과 비교합니다.
- mechanical screening과 solver 수렴/eligibility를 분리합니다. 숫자 gate가 승인되지 않으면 `eligible_for_followup=false`입니다.

## 2. 검증

```text
python -m pytest tests/ -q
99 passed
```

- 기존 fixed-anchor portable 52개가 그대로 통과합니다.
- 새 테스트 47개:
  - contract 15
  - staged deck generation 9
  - pilot runner/budget/lineage 12
  - area-weighted evaluation 8
  - vendor read-only dry-run gate 3
- 새 테스트는 private workspace 경로를 사용하지 않습니다.
- `src/vendor/srp_load_kernel.py`는 수정하지 않았습니다.

## 3. Vendor read-only gate

- 현재 private work area에서 기존 ODB를 찾지 못했습니다.
- 따라서 `check_vendor_odb_readonly.py`는 dry-run 계획과 source digest gate까지만
  준비했습니다. ODB를 열거나 Abaqus Python을 실행하지 않았습니다.
- 적합한 ODB가 없으므로, 계획의 fallback인 **별도 승인된 synthetic native smoke 1건**이
  vendor API 확인의 다음 후보입니다. 이 보고서는 그 승인을 요청하지 않습니다.
- `--execute`는 `--approval-token`에 source ODB SHA-256을 요구하고, 실행 전후 digest가
  같아야 합니다. 누락 field는 `unavailable`로 기록하며 synthetic array를 만들지 않습니다.

## 4. Private case contract 상태

- exact parent, geometry digest, defect 크기, compensation 한도, screening 숫자,
  submission cap은 아직 동결되지 않았습니다.
- private 영역에 draft case contract와 readiness manifest를 별도로 두었고 Git에
  포함하지 않았습니다.
- ACT-C budget은 0으로 유지했습니다. recovery 탐색은 ACT-D 결과를 본 뒤 별도 승인
  대상입니다.
- native approval flag는 모두 `false`입니다.

## 5. 다음 단계

1. private case contract의 geometry/prescribed motion/screening/budget을 승인된 값으로
   확정합니다.
2. vendor API 확인이 필요하면 기존 ODB read-only 실행 또는 별도 승인된 synthetic native
   smoke 중 하나를 선택합니다.
3. ACT-P → ACT-N → ACT-H/ACT-D는 승인된 budget 안에서만 실행합니다.
4. ACT-H와 ACT-D의 차이가 수치 민감도와 구별되는지 확인한 뒤에만 ACT-C를 제안합니다.

이 보고서는 native 실행, ODB open, main merge, optimizer 실행의 승인이 아닙니다.
