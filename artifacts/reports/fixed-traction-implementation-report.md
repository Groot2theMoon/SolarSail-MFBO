# Fixed-direction current-area traction: implementation report

- 작성일: 2026-12-01
- 기준 branch: `diag/cable-actuation-pilot-v1`
- 기준 commit: `198d5ed6a9a7d1451742453c919d10b4ce1dda27`
- 2차 검토 대상 commit: `7e4bfc73fab6ed90f08f0a8b810fc77061c1b554`
- 3차 검토 대상 commit: `6d864e894fb23f1084bd26bb316e53ead02caa1d`
- native 제출: **0회**. ODB open, Abaqus 실행, native smoke 모두 하지 않았습니다.
- 기존 SRP v1 경로와 vendor SRP kernel은 보존했습니다.

## 1. 구현 범위

| 파일 | 역할 |
|---|---|
| `src/cable_actuation_contract.py` | v1/v2 분기, `fixed_direction_current_area_v1`, q/방향/현재면적/고정좌표계/surface 계약, v2 stage kind·load policy, surface·DSLOAD deck 검증 |
| `src/prepare_cable_actuation_case.py` | 검증된 단일 load surface/elset 삽입, ACT-N에만 `*DSLOAD` TRVEC 생성, ACT-H/D/C 하중 상속, v2 무geometry 생성 |
| `src/fixed_surface_traction.py` | 완료 state의 현재 면적·면적 중심·합력·모멘트를 quadratic shape function으로 적분 |
| `src/run_cable_actuation_pilot.py` | v2를 단일 실행 경로로 dispatch, SRP CLOAD/fixed-point/r_load 호출 제거, traction 결과를 screening applied force/moment로 전달 |
| `artifacts/configs/cable-actuation-fixed-traction.template.json` | v2 public template, approved=false, native budget 0 |
| `tests/` | v2 contract/deck/integrator/runner/screening 테스트 |

## 2. 하중 계약과 deck

- schema: `cable-actuation-contract/v2`
- load model: `fixed_direction_current_area_v1`
- `*DSLOAD, op=MOD, follower=NO, constant resultant=NO`
- data: `<surface>, TRVEC, q, dx, dy, dz`
- ACT-N `*Step`에 `amplitude=RAMP` 명시
- 누적 stage deck은 각 선행 stage의 `*End Step` 시점 ledger를 재생해 prescribed total과 허용된 changed end를 개별 검증합니다. 후속 stage 값이 선행 오류를 덮을 수 없습니다.
- initial stress는 target을 element 집합으로 정규화하고 값까지 비교합니다. removed actuated element 재추가, 중복 assignment, retained assignment 누락/추가를 모두 거부합니다.
- ACT-N에만 DSLOAD를 한 번 정의하고 ACT-H/D/C는 재정의·제거 없이 상속
- terminal step까지 `*DSLOAD` history를 재생해 effective load가 계약의 surface/TRVEC/q/direction과 정확히 일치하는지 검증합니다. ACT-P는 effective load가 없어야 합니다.
- 생성 ELSET/surface/`*Transform`은 `*End Assembly` 안쪽, 모든 nset/instance 정의 뒤에 삽입합니다. parser는 assembly 밖의 `INSTANCE=` set과 model/part 밖 `*Transform`을 거부합니다.
- 생성 transform은 공식 Cartesian 표기 `TYPE=R`만 사용하고, validation은 type/scope/NSET 단일 노드 일치를 확인합니다.
- surface는 membrane instance의 모든 S8R5/STRI65 요소를 정확히 한 번 포함하는 단일 assembly elset/surface
- source deck의 기존 surface/elset/DSLOAD/CLOAD/amplitude/transform/restart/spring과 충돌하면 거부
- v2 contract에는 SRP ray, optical coefficient, external convergence field를 넣을 수 없음
- v1 계약은 기존 SRP 경로에서 계속 동작

## 3. 현재 면적 외력 적분

`fixed_surface_traction.evaluate_state()`는 종료 상태의 COORD 또는 base+U에서 현재 좌표를 만들고,

```text
F = q * A_current * direction
M = integral[(x - O) cross (q * direction)] dA_current
```

를 계산합니다.

- signed projected area, 초기 평판 면적, EVOL/두께, corner-only 삼각분할로 대체하지 않습니다.
- S8R5/STRI65 midside node를 포함한 shape function과 Jacobian을 사용합니다.
- main/check quadrature를 모두 계산해 상대 차이를 기록합니다.
- area 또는 moment의 상대 차이가 계약의 `traction.quadrature.relative_tolerance`(기본 1e-4)를 넘으면 결과 status는 `quadrature-mismatch`, `screening_usable=false`가 되고 screening은 `unavailable`로 차단됩니다.
- moment는 항상 absolute delta를 기록하고, `max(|M_check|, q*A*sqrt(A))` force×length scale로 나눕니다. check moment가 작다는 이유로 검사를 생략하지 않습니다.
- 누락 label, 중복 membership, 다른 instance 혼입, 퇴화 요소, 비단위 방향, 비양수 q는 오류입니다.
- 결과는 후처리 검증용이며 CLOAD로 되돌려 외부 반복을 만들지 않습니다.

## 4. 실행 경로

- v2는 `_execute_srp()`를 호출하지 않고 단일 native job 경로로 dispatch합니다.
- `_srp_loads()`, `compute_r_load()`, 두 번 연속 SRP 수렴 판정은 v2에서 호출하지 않습니다.
- 실패 후 자동 재제출 없이 한 번만 시도합니다.
- receipt는 다음을 분리합니다:
  - `analysis_completed`
  - `screening_status`
  - `eligible_for_followup`
  - `srp_convergence: not_applicable`
- v2 receipt는 `load_model`, traction 결과, 현재 면적, surface/state digest를 기록합니다.
- 다른 load model receipt로 resume하면 거부합니다.
- resume 시 prepare ledger의 output digest뿐 아니라 actual stage deck을 현재 계약으로 다시 검증하고, v2 load model 일치도 확인합니다.
- traction 결과의 `state_sha256`과 `step`이 terminal state와 다르면 오류로 처리해 screening/follow-up을 차단합니다.
- v2 native 제출 전에 geometry의 labels/connectivity를 membrane part와 대조하고, 계약 `base_geometry.sha256`이 있으면 정확히 일치해야 합니다.
- v2 reference geometry는 instance transform을 적용한 전역 좌표를 source deck과 `1e-6 m` 절대오차로 비교합니다. 좌표가 다른 geometry는 hash 동결 전과 제출 전 모두 거부합니다.
- U-only 적분은 source와 일치하는 frozen base geometry가 없으면 거부합니다.
- applied traction moment와 반력 moment는 같은 global reference point를 사용하며, 사용한 기준점을 결과에 기록합니다. moving anchor에 COORD가 없으면 reference 좌표와 전역 U로 현재 좌표를 복원합니다.
- v2 단일 stage CLI는 parent만 필수로 두고, geometry는 v1 SRP deck 준비에서만 필수입니다.
- 형상/면적 자료가 없으면 zero fallback 대신 screening `unavailable`이며 follow-up 불가입니다.
- 움직이는 anchor의 local-axis 처방 총값 검증은 유지합니다.
- 형상 RMS는 ACT-N 기준 면적을 유지하고, 하중 적분은 각 상태의 현재 면적을 사용합니다. 두 값은 보고서에서 별도 필드로 표시합니다.

## 5. Portable 검증

```text
python -m pytest tests/ -q
164 passed
```

- 기존 v1/SRP 회귀와 legacy fixed-anchor 테스트를 포함한 전체 suite입니다.
- v2 negative tests:
  - follower=YES, constant resultant=YES 거부
  - pressure/shear로의 TRVEC 교체 거부
  - ACT-H/D/C DSLOAD 제거·재정의 거부
  - surface/elset 누락·중복·멤버십 불일치 거부
  - SRP field가 v2 계약에 들어오면 거부
  - 다른 load model receipt resume 거부
  - resume 시 변조된 stage deck 재검증 실패
  - traction state/면적 누락 시 unavailable
  - quadrature 불일치 결과의 screening 차단
  - terminal state와 다른 traction state/step 거부
  - ACT-H/D/C의 effective inherited load 검증
  - geometry 없는 단계의 ineligible receipt가 follow-up을 차단
  - assembly 밖 ELSET/Transform 거부, 생성 block의 assembly nesting
  - transform TYPE=C 거부, NSET이 단일 end가 아니면 거부
  - 선행 ACT-P total 변조와 ACT-H 숨은 boundary 거부
  - removed actuated initial stress 재추가 및 중복 assignment 거부
  - frozen geometry hash/connectivity 불일치와 U-only unfrozen geometry 거부
  - source와 다른 reference 좌표의 hash 동결 거부
  - instance rotation을 포함한 reference geometry 통과 및 불일치 거부
  - 일치하는 frozen geometry에서 U-only 적분 통과
  - 비영 reference point에서 applied/reaction moment 공통 기준점
  - v2 단일 stage CLI geometry 생략
  - v2에서 SRP load/r_load 호출 시 테스트 실패
- integrator 기하 단위시험:
  - 단위 정사각형 q=1, -Z → `[0,0,-1] N`
  - 강체 회전 후에도 전역 힘 방향 유지
  - 면적 2배 → 합력 2배
  - curved midside node → 현재 면적과 quadrature 차이 반영

## 6. 아직 별도 승인인 항목

- 실제 Abaqus runtime에서 `*DSLOAD`, `TRVEC`, `FOLLOWER=NO`, `CONSTANT RESULTANT=NO`의 vendor 동작
- 실제 ODB의 NODAL COORD/U/RF, midside mapping, 현재 면적 적분
- separate approved synthetic native smoke 1 job
- ACT-P → ACT-N → ACT-H/ACT-D 실제 pilot (최대 4 jobs, 미승인)
- ACT-C/optimizer

이 보고서는 native 실행, ODB open, main merge, optimizer 실행의 승인이 아닙니다.
