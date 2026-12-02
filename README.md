# Gap MPCC

검증한 **Gap 기반 회피 + acados SQP/HPIPM MPCC** 코드 한 벌을 관리합니다.
MPPI, 별도 실험 솔버, 과거 소스 사본과 중간 결과는 현재 트리에서 제외했습니다.
이전 커밋 이력은 보존되어 있습니다.

## 기준 설정

`gap_mpcc/release_config.py`가 실행·재현에 사용하는 단일 설정입니다.

- 차량: 길이 0.510 m, 폭 0.268 m, 축간거리 0.321 m (실측 기반 임시 모델)
- 회피: 관측된 좌우 gap 후보 → 전체 차량 검사 → 관측된 경로 구간만 MPCC에 전달
- 예측: 0.1초 × 20단계; 속도 상한 3 m/s
- 솔버: acados SQP, 최대 20회, condensing 10 blocks, backtracking 0.5
- 최대 반복 도달 해는 비선형 제약·전체 궤적·제동·시간 검사 통과 시에만 사용
- 전역 참조는 이 재현 설정에서 중앙선; 업로드한 3D 글로벌 플래너는 미통합

합성 환경 검증판입니다. 실차 배포판이나 40ms 최악 시간 보장판이 아닙니다.
66cm 장애물–벽 공간의 회피·복귀는 확인했고, 60cm·55cm와 근거리 장애물
정지 문제는 남아 있습니다. 차량 폭/윤거 모순과 미식별 타이어 파라미터도 남아 있습니다.
[검증 결과](gap_mpcc/diagnostics/gap_targets.md)를 확인하세요.

## 준비

Python 가상환경에서 아래 패키지를 설치합니다.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r gap_mpcc/requirements.txt
```

별도로 빌드된 [acados](https://github.com/acados/acados)와 같은 소스의
`interfaces/acados_template` Python 패키지, C 컴파일러 및 템플릿 렌더러가 필요합니다.
검증한 acados 커밋은 `dab96fc9b8ad486af8166331259834b33e93de37`, CasADi는 3.7.2입니다.

```bash
export ACADOS_SOURCE_DIR=/absolute/path/to/acados
pip install -e "$ACADOS_SOURCE_DIR/interfaces/acados_template"
export LD_LIBRARY_PATH="$ACADOS_SOURCE_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python gap_mpcc/build_native_geometry.py
```

네이티브 geometry 빌드는 선택적 가속입니다. 없으면 Python 검사 경로를 사용합니다.
생성된 솔버/라이브러리, 가상환경, 실행별 원시 결과는 Git에 올리지 않습니다.

## 실행과 검증

```bash
# 장애물–벽 간격별 10개 회귀 시나리오
python gap_mpcc/verify_gap_targets.py

# 단위·회귀 테스트
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q gap_mpcc/test_*.py

# 같은 기준 설정으로 곡선 트랙 시험
bash gap_mpcc/run_acados.sh --tracks tight --max-seconds 30
```

결과는 `gap_mpcc/runs/`에 생성됩니다. 미통과 사례도 결과에 기록되며,
스크립트 종료 자체가 모든 시나리오의 성공을 뜻하지는 않습니다.

## 코드 구조

| 파일 | 역할 |
|---|---|
| `release_config.py`, `vehicle_profile.py` | 실행 기준 설정과 차량 실측/가정 |
| `complete_reference.py`, `local_reference.py` | gap 후보, 회피/복귀 경로, 관측 구간 검증 |
| `mpcc_controller.py` | 운동 모델, 목적함수, corridor, 궤적·제동 검사 및 공통 제어 로직 |
| `acados_controller.py` | 실행용 SQP/HPIPM 솔버 |
| `cached_scan_field.py`, `footprint.py`, `native/` | LiDAR 공간과 차량 형상 검사 |
| `simulation.py`, `scenario_sweep.py`, `benchmark.py` | 합성 환경과 평가 도구 |
| `verify_gap_targets.py`, `test_*.py` | 결과 재현과 회귀 테스트 |

`mpcc_controller.py`의 IPOPT 생성 함수는 동일 수식의 수치 회귀 테스트를 위한
참조 구현입니다. 실행 CLI는 acados 한 경로만 제공합니다. `unicorn_adapter.py`와
`unicorn_shadow_node.py`는 선택적 ROS2 연결 도구이며 ROS2 실차 실행은 검증하지
않았습니다. shadow 노드는 `/gap_mpcc/drive_candidate`만 발행하며 `/drive`를
발행하지 않습니다. shadow의 보수적 설정은 실제 액추에이터 연결을 승인하는 설정이 아닙니다.

## ROS2 launch 배치 준비

`gap_mpcc_node` 패키지와 격리된 shadow launch를 준비했습니다. 아직 NUC 배포 및
ROS2 실행 검증 전입니다. [unicorn_ws 배치 상태와 명령](docs/unicorn_ws.md)을 참고하세요.

로컬/NUC에서 이어서 작업할 때는 [작업 인계 문서](docs/LOCAL_HANDOFF.md)부터 읽으세요.
