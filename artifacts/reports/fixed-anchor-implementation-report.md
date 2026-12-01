# 고정 부착점 케이블 지지 돛: 구현·portable 검증 보고서

- 작성일: 2026-11-25
- 지원 모델 ID: `fixed_anchor_cable_supported_v1`
- 공개 브랜치: `diag/fixed-anchor-code-only-v1`
- native 제출: **없음**. 이 보고서는 portable 구현과 입력 검증만 다룹니다.

이 문서는 code-only 공개본입니다. 원본 private worktree의 절대 경로, 실제 parent INP,
실행 결과, private manifest는 포함하지 않습니다.

## 1. 구현 범위

계획의 작업 1–6에 해당하는 portable 부분을 구현했습니다.

| 파일 | 역할 |
|---|---|
| `src/support_contract.py` | INP 파싱, step 상속을 포함한 instance-qualified BC ledger, 제거 대상 E·기하 둘레 B·patch cloud P·외측 anchor A 동결 |
| `src/derive_fixed_anchor_preload.py` | 이름이 확인된 `BC_Edges_Only_Z`만 제거한 preload parent 파생, diff allowlist와 digest ledger |
| `src/prepare_fixed_anchor_srp.py` | 파생 parent prefix 보존 + `Step-SRP` CLOAD 추가, frame provenance와 deformation 진단 분리, legacy 입력 거부 |
| `src/export_fixed_anchor_state.py` | Abaqus Python용 label-joined ODB 추출기. U/RF/COORD, cable S/E/EVOL, VF·RP·energy 가용성 기록 |
| `src/run_fixed_anchor_problem.py` | preload/SRP 모드, 제출 cap·active job guard, native receipt, resume receipt, load+shape 수렴, 별도 mechanical screening |
| `src/compare_fixed_anchor_response.py` | family 내부/간 비교, report-only optical, 절대 모멘트 차이, 고정 평판 기준 추력 정규화 |
| `src/vendor/srp_load_kernel.py` | 기존 SRP 커널을 byte-identical로 고정 |
| `tests/` | 52개 portable 테스트 |

`RELEASE_EDGE_U3`의 to-ground spring 경로는 사용하지 않았습니다. 기존 edge-fixed 모델과
원본 소스 트리는 수정하지 않았습니다.

## 2. 입력 계약 동작

- 제거 대상은 이름이 `BC_Edges_Only_Z`이고 target set이 `All_Edges_NoClamp`이며
  DOF가 정확히 `3, 3`인 boundary record 하나뿐입니다. 같은 `3, 3` 행을 전부 지우지 않습니다.
- 제거 노드 집합 E는 기하 둘레 B의 부분집합이어야 하고, 외측 anchor 집합 A와 교집합이
  없어야 합니다. E∩P(patch cloud)는 비어 있지 않으며, 그 patch 노드의 직접 U3도 함께
  제거합니다.
- anchor U1/U2/U3, tie, distributing coupling, 초기응력, material/section, mesh는
  파생본에서 동일해야 합니다. `All_Edges_NoClamp` set 정의 자체는 진단용으로 보존합니다.
- 파생본은 source에서 정확히 3줄(이름 comment, `*Boundary`, data row)만 제거하고
  provenance comment를 추가합니다.
- 중복 target, unknown set, 중첩 `*Include`, `*Boundary, OP=NEW`, amplitude, step 재선언,
  `*Equation`/`*MPC`/`*Rigid Body` 등 예상 밖 constraint는 fail-closed로 거부합니다.
- to-ground SPRING/DASHPOT, 새 pin, `*Boundary, OP=NEW`는 추가하지 않습니다.

## 3. Portable 검증

실행 명령:

```text
python -m pytest tests/ -q
```

결과:

```text
52 passed
```

검증한 항목:

- 정확한 이름·set·DOF의 edge U3 record만 제거; 같은 `3, 3` 행을 전부 지우지 않음.
- E⊆B, E∩A=∅, E∩P는 비어 있지 않으며 그 노드의 direct U3도 제거.
- anchor U1/U2/U3, tie, coupling, 초기응력, section, mesh 불변.
- 중복 target, unknown set, 중첩 `*Include`, `OP=NEW`, amplitude, step 재선언,
  `*Equation`/`*MPC`/`*Rigid Body` 등 예상 밖 constraint는 fail-closed.
- 파생본 diff는 제거 3줄 + provenance뿐임을 재파싱으로 확인.
- geometry/parent/derivation digest, model ID, ray, label set이 맞지 않는 state는 resume 거부.
- fieldValues 순서를 섞어도 label-joined 결과가 같음. 누락·중복·다른 instance label·비-NODAL·
  `nodeLabel=None`·mixed precision은 거부.
- load pass만으로 shape fail을 덮지 않음. optical은 coupling boolean을 바꾸지 않음.
- 영 분모, resolution warning, 미승인 mechanical gate, undefined energy ratio, 예산 소진,
  active job 중복 제출을 명시적으로 처리.
- `extract_step()` 전체 경로에서 membrane + cable anchor를 포함한 terminal/series 추출을
  검증. helper 단위 테스트만으로 extractor 전체 통과를 주장하지 않습니다.
- 2회 연속 `r_load ≤ 1e-6` 및 `shape_relative ≤ 1e-3` + 유효 receipt에서만
  `coupling_converged=true`.
- mechanical screening은 preload에서 순적용 외력 0, SRP에서 준비 단계의 SRP resultant를
  사용해 anchor RF 합과 비교합니다.
- 필수 anchor/field coverage를 구조화해 검사하며, 하나라도 누락되거나 NaN/Inf면
  `unavailable`/`mechanical_screen_passed=false`입니다. 자유 형식 오류 문자열 substring을
  acceptance로 쓰지 않습니다.
- cable slack/compression은 현재 축력과 `tension_margin_N` 기준으로 판정하고, E11 strain은
  진단으로만 남깁니다. cable section은 instance가 속한 part의 section에서만 해석하며,
  서로 다른 단면적을 가진 section을 하나의 전역 면적으로 덮지 않습니다.
- energy gate는 요청한 step과 `Assembly ASSEMBLY` region만 사용합니다. 다른 step/region으로
  fallback하지 않고, `interval=step`은 step-added ALLSD/ALLIE history를 별도로 기록합니다.
- mechanical gate가 fail/undefined이면 해당 trial 결과를 보존하고 즉시 중단하며 다음 trial을
  자동 제출하지 않습니다.

## 3.1 검토 지적 반영

| 항목 | 수정 | 회귀 증거 |
|---|---|---|
| P0 extract_step instance 문자열 오류 | `_instance_labels(region)`로 대상 ODB 객체 사용 | membrane + cable anchor 전체 `extract_step()` 테스트 |
| P0 partial anchor 누락이 pass | 구조화된 anchor/cable/edge coverage + finite 검사; 하나라도 누락 시 unavailable | 전체 누락, 1개 누락, U NaN, RF Inf, cable S 누락 테스트 |
| P1 energy가 preload step 선택 | `_energy_terminal(metadata, step, region)` exact lookup, no fallback; step/cumulative interval 분리 | step 순서 역전, 요청 step 부재, region 부재, 복수 region 테스트 |
| P1 getSubset 문자열 NODAL | `abaqusConstants.NODAL` 상수; portable test는 sentinel 주입, 문자열 fallback 거부 | NODAL 상수 부재 시 거부 테스트 |
| P1 preload 실패가 성공 receipt | `native_completed`/`state_export_valid`/`mechanical_screen_passed`/`eligible_for_followup` 분리; loader가 eligibility 확인 | 실패 preload가 `mechanical-screen-fail`, receipt eligible=false, loader 거부 |
| P1 strain 부호 slack 판정 | 축력 + `tension_margin_N` gate; E11은 진단 | 음수 strain + 양수 축력 pass, 낮은 축력 fail, 압축 fail |
| P1 series foreign label로 전 frame 누락 | 전체 instance label-join 후 요청 label subset 선택; 전 frame 실패 시 이유 기록 | extra label 포함 frame에서 anchor series 추출 테스트 |

## 4. Native 관문 상태

- `artifacts/native-preflight.template.json`은 `approved=false`, 모든 수치 gate가 `null`입니다.
- `run_preload`/`run_srp`는 이 상태에서 `preflight-rejected`를 반환하고 제출 ledger를
  소비하지 않습니다.
- SRP config template의 `factor`는 `null`입니다. 새 preload native 증거에서 명시적으로
  정해야 하며, 기존 damping factor를 자동 전용하지 않습니다.
- 이 공개본은 Abaqus를 실행하지 않았고 native 산출물을 포함하지 않습니다.

## 5. 비교·해석 규칙

- 같은 family 내부의 C1 대 C0가 clamp 효과 비교입니다.
- support family 간 차이는 같은 설계·재료·초기응력·seed에서 BC만 바꾼 통제 비교이며,
  clamp-only 효과나 pure SRP 효과라고 부르지 않습니다.
- loaded-minus-hold 변위는 압력에 의한 총 추가 변형이며 pure billowing이 아닙니다.
- optical useful thrust 변화는 고정 평판 기준으로 정규화하고, 모멘트는 절대 차이로 기록합니다.
  영 근처 모멘트로 나누지 않습니다.
- `coupling_converged`와 `mechanical_screen_passed`는 별개입니다. mechanical screening이
  미평가/실패면 물리적으로 검증된 결과로 발표하지 않습니다.

## 6. 의존성과 provenance

- `src/vendor/srp_load_kernel.py`는 원본 커널을 byte-for-byte로 고정한 vendored 사본입니다.
  source와 deployed의 SHA-256은 모두
  `64032283cbcf00f31d87c9d4825b575b976a032adee947aacd7cae199c3adeec`이며,
  `src/vendor/PROVENANCE.json`에 기록했습니다. `.gitattributes`의 `-text` 규칙으로
  CRLF를 포함한 파일 바이트를 보존합니다.
- optical 비교는 report-only이며, 세 개의 pinned audit module이 필요합니다.
  `audit_optical_wrench.py`, `sail_optics.py`, `compare_optical_integration.py`의 SHA-256은
  `src/compare_fixed_anchor_response.py`에 고정되어 있습니다. 이 공개본은 해당 private
  module을 bundle하지 않으며, `--audit-dir` 또는 `FIXED_ANCHOR_AUDIT_DIR`로 경로를
  제공해야 합니다. digest가 맞지 않으면 import 전에 거부합니다.
- `run_fixed_anchor_problem.py`의 실제 SSH 실행은 `--ssh-host`/`FIXED_ANCHOR_SSH_HOST`와
  `--remote-temp`/`FIXED_ANCHOR_REMOTE_TEMP`를 요구합니다. host, remote temp path,
  credential은 저장소에 포함하지 않습니다.
- `artifacts/configs/*.template.json`의 `PATH_TO_*` 값은 operator가 로컬 경로로
  교체해야 합니다. template에는 private 입력이나 결과가 없습니다.

## 7. 한계

- 연속 edge U3 제거 후 실제 면외 강성·케이블 인장·평형은 native 결과 없이 판정할 수 없습니다.
- tie `adjust=yes`의 pre-adjust 거리는 기록값이며 native 조정 후 좌표의 주장이 아닙니다.
- `COORD`는 NODAL subset만 직접 사용합니다. 혼합 nodal/element-node COORD를 평탄화하지
  않습니다.
- `getSubset(position=...)`에는 문자열이 아니라 `abaqusConstants.NODAL` SymbolicConstant를
  전달합니다. portable test는 sentinel을 주입하며, vendor runtime 호환성은 아직 실행
  검증하지 않았습니다.
- `E11`은 진단값입니다. 초기응력 때문에 음의 상대 strain이 있어도 축력이 양수일 수 있으므로
  strain 부호만으로 slack을 판정하지 않습니다.
- preload receipt는 `native_completed`, `state_export_valid`,
  `mechanical_screen_passed`, `eligible_for_followup`를 분리합니다. mechanical fail/undefined면
  산출물은 보존하지만 downstream eligibility는 false입니다.
- VF, RP 전달력, energy history는 ODB 가용성에 따라 `unavailable`로 기록됩니다.
- boom 변형, spacecraft 가속, 자유비행, Galhofo nonlinear 입력의 완전 재현은 포함하지 않습니다.

## 8. 다음 승인 단위

계획대로 **새 preload-only native 1회**가 첫 관문입니다. 그 전에 다음이 필요합니다.

1. `native-preflight.template.json`의 force/moment residual, anchor displacement,
   cable compression/slack, energy denominator/ratio, edge displacement 정책을 증거와 함께
   채우고 `approved=true`로 승인.
2. preload config를 확정하고 damping factor 관측값을 기록.
3. preload 성공 후에만 후속 SRP trial을 별도 승인.

이 보고서는 native 실행 승인이 아닙니다.

## 9. 공개 산출물과 제외 항목

포함:

- `src/`의 fixed-anchor 구현과 `src/vendor/`의 pinned SRP kernel + provenance
- `tests/`의 portable 테스트 52개와 작은 synthetic fixture
- `artifacts/configs/`의 C0/C1 preload·SRP template
- `artifacts/native-preflight.template.json` (미승인 상태 유지)
- 이 보고서

의도적으로 제외:

- 원본 private workspace의 실제 parent INP, geometry, state, ODB
- C0/C1 support contract·derivation·smoke·pytest output 등 private 실행 결과
- private source-code map과 absolute path가 포함된 manifest
- credential, SSH host, remote temp path
