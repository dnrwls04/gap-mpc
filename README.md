# Gap-guided MPCC

LiDAR로 관측한 자유 공간에서 **연결된 Gap 통로를 선택하고, 그 통로 안에서 비선형 MPCC(Model Predictive Contouring Control)를 푸는** F1TENTH 크기 차량용 연구 프로토타입입니다.

기본 솔버는 **acados SQP + HPIPM**이며, **CasADi/IPOPT** 구현도 포함합니다. Liniger MPCC의 개념을 참고한 독립 구현으로, 원본 코드의 포팅이나 논문 전체 재현은 아닙니다.

> 정적 장애물 합성 시뮬레이션용입니다. 트랙 중심선·폭과 정확한 차량 위치를 사용합니다. ROS/Ackermann 명령 출력, 실차 검증, 동적 장애물 예측은 구현하지 않았습니다.

## 동작 방식

```text
차량 상태 + 중심선/트랙 폭 + 현재 LiDAR 스캔
                 │
                 ▼
     ScanField: 관측 자유 공간/여유거리 격자
                 │
                 ▼
   make_corridor: 횡단면별 Gap 추출 → DP로 연결
                 │
                 ▼
  MPCC: 통로 제약 + 차량 모델 + 진행 보상 최적화
                 │
                 ▼
    비선형 제약 잔차 + 10ms 재적분/제동 검사
                 │
                 ▼
  첫 제어 입력 실행 → 다음 100ms 주기에 다시 계획
```

1. **자유 공간 추정**: 단일 360도 스캔을 거리 격자로 바꿉니다. 가려진 영역과 관측하지 못한 영역은 자유 공간으로 취급하지 않습니다.
2. **Gap 통로 선택**: 중심선의 횡단면마다 차량 반경과 여유거리를 고려한 통과 가능 구간을 찾습니다. 서로 겹치는 구간을 동적 계획법(DP)으로 연결하며, 통로 폭·중심선 이탈·구간 간 위치 변화에 비용을 부여합니다. 단순히 가장 넓은 LiDAR 각도 방향을 고르는 FTG와는 다릅니다.
3. **MPCC 최적화**: 중심선에 대한 횡방향(contouring)·진행방향(lag) 오차, 가속도·회전·입력 비용과 진행 보상을 함께 최적화합니다. 앞쪽 Gap 중심으로 유도하는 비용도 포함합니다.
4. **차량 모델과 제약**: 비선형 타이어 횡력의 동적 자전거 모델을 저속 모델과 혼합합니다. 속도·조향·조향속도·가속도·jerk·횡가속도 및 통로 경계를 제한합니다. 예측 끝에는 거의 정지하는 종단 조건을 둡니다.
5. **실행 전 검증**: 솔버가 성공해도 전체 비선형 잔차와 10ms 간격 궤적/제동 검사를 통과해야 채택합니다. 실패하면 이전 계획의 남은 입력을 현재 상태와 스캔으로 재검증하고, 그것도 실패하면 제동합니다.

통로가 기하학적으로 연결되어 있어도 차량 동역학으로 실행 가능하다는 뜻은 아닙니다. 안전 검증과 실행 가능한 통로 선택 사이의 차이가 현재 정체 문제의 핵심입니다.

## 저장소 구성

```text
gap-mpc/
├── README.md
├── gap_mpcc/
│   ├── mpcc_controller.py        # 모델, 트랙, Gap DP, IPOPT, 검증/실패 대응
│   ├── acados_controller.py      # 동일 문제의 acados 어댑터와 C 빌드 캐시
│   ├── benchmark.py              # 합성 LiDAR/트랙 실험, CSV/JSON/그림 출력
│   ├── run_acados.sh             # acados 경로와 스레드 설정
│   ├── requirements.txt
│   ├── test_*.py                 # 30개 테스트(매개변수별 사례 포함)
│   ├── baseline_source/          # 이전 IPOPT 문제와 동등성 검사에 사용
│   ├── compute_baseline/         # 검증 계산 최적화 전의 저장된 실험
│   ├── compute_batched/          # 검증 계산 최적화 후의 저장된 실험
│   ├── compute_comparison/       # 전후 비교 보고서
│   ├── results_acados/           # 솔버 이식 당시 acados 결과
│   ├── results_ipopt/            # 솔버 이식 당시 IPOPT 결과
│   ├── acados_comparison/        # 솔버 비교 보고서
│   └── corridor_investigation.txt # 좁은 장애물 구간 정체 조사
└── gate_mppi/
    ├── gate_controller.py        # 재사용하는 ScanField와 게이트 판정
    └── simulate.py               # 재사용하는 합성 World
```

`gate_mppi` 파일은 벤치마크 실행에 필요한 공용 의존성입니다. 이 저장소의 주 제어기는 `gap_mpcc`이며, gate 기반 MPPI와 성능 비교를 완료했다는 의미는 아닙니다. 두 폴더의 상대 위치를 유지하세요.

원본 `PP-MPPI/gap_mpcc`에서 실행 코드와 선택된 실험 자료를 복사했습니다. 빌드 캐시, 임시 로그, 대부분의 개발 실험 및 별도 `gap_mpcc_corridor_experiment`는 포함하지 않습니다. 과거 결과의 소스 스냅샷과 경로/해시는 당시 기록을 보존하므로 현재 파일 경로와 다를 수 있습니다.

## 글로벌 기준 경로와 Gap 결합

현재 개발 버전은 컨트롤러 초기화 시 `global_reference.py`에서 폐곡선 전체의
횡방향 오프셋을 최적화합니다. 목적은 이산 곡률 에너지와 작은 횡변위 비용의
합이며, 최소 랩타임이나 전역 최적해를 보장하는 알고리즘은 아닙니다.
차량 반경·여유거리와 추가 5cm를 제외한 트랙 폭 안에서 100개 표본을 최적화하고,
주기적 선형 보간으로 기준 오프셋을 제공합니다. 별도 속도 프로파일은 아직 없습니다.

Gap DP는 이 기준선과의 거리를 평가하며 현재 위치 단면을 포함하는 통로만
선택합니다. MPCC는 중심선 좌표계와 기존 충돌 제약을 유지한 채 글로벌
오프셋을 횡방향 목표로 사용합니다. 앞쪽 유도 목표와 초기 위치 추정은 선택
통로 안으로 제한합니다. 기준선은 소프트 비용이며 장애물 제약을 대체하지 않습니다.
이 변경은 IPOPT와 acados SQP가 공유하는 문제 정의에 적용됩니다.
`Config(global_reference=False)`로 중심선 목표를 사용할 수 있지만, 현재 위치
연결 검사와 비정상 수치 거부 수정은 계속 적용됩니다.

추가 검증: `cd gap_mpcc`에서
`OPENBLAS_NUM_THREADS=1 python -m unittest test_global_reference test_nonfinite -v`.
경로 비용 감소·경계·주기성·목표 연결·Gap 초기 위치 포함 및 비정상 수치 거부를
검사합니다. 이 변경의 acados 폐루프 성능과 좁은 트랙 완주는 아직 검증하지
않았습니다. 단면 사이 통로의 안전성 및 동역학적 진입 가능성 문제는 남아 있습니다.
아래 저장된 성능 수치는 이 변경 전 결과입니다.

## 설치와 빠른 실행

Linux 환경을 기준으로 합니다. acados 어댑터는 `fcntl` 및 `libacados.so`를 사용합니다. 먼저 저장소 루트에서:

```bash
git clone https://github.com/dnrwls04/gap-mpc.git
cd gap-mpc
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r gap_mpcc/requirements.txt
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
cd gap_mpcc
```

### IPOPT — 별도 acados 설치 없이 실행

```bash
# 기본 기능과 배치 검증 테스트
python -m pytest -q test_mpcc.py test_validation_batch.py

# 짧은 실행 확인: oval의 무장애물/장애물 조건, 각각 1초
python benchmark.py --solver ipopt --tracks oval --max-seconds 1 --output runs/ipopt_smoke

# 3개 트랙 × 장애물 유무 = 6조건 전체 실험
python benchmark.py --solver ipopt --output runs/ipopt
```

### acados — 기본 백엔드

별도로 컴파일한 acados와 그 Python 인터페이스 `acados_template`, C 빌드 도구가 필요합니다. `requirements.txt`만으로 설치되지 않습니다. 설치 방법은 [acados 공식 문서](https://docs.acados.org/python_interface/index.html#installation)를 참고하세요.

이 코드가 사용하는 `code_gen_opts`, `N_horizon`, `cost_scaling` 등의 API를 지원하는 버전이 필요합니다. 과거 실험의 acados 커밋과 CasADi 버전은 각 `provenance.json`에 기록되어 있습니다. 해당 버전의 재현 또는 새 버전에서의 테스트 확인이 필요합니다.

```bash
export ACADOS_SOURCE_DIR=/absolute/path/to/acados
export LD_LIBRARY_PATH="$ACADOS_SOURCE_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

# 최초 실행 시 C 코드 생성/컴파일. 다음 실행부터 내용 기반 캐시 사용.
bash run_acados.sh --solver acados --output runs/acados

# 전체 테스트: acados 설치가 필요함
python -m pytest -q test_mpcc.py test_acados.py test_validation_batch.py

# 초기 횡위치 변화
bash run_acados.sh --solver acados --offsets -0.1 0 0.1 --output runs/offsets
```

`--solver rti`도 있지만 실험용입니다. 저장된 cold-start 진단에서 실행 가능한 해를 얻지 못해 정체했으므로 기본값은 SQP입니다. `run_acados.sh`는 acados 경로를 먼저 확인하므로 acados가 없는 환경의 IPOPT 실행에는 위의 직접 Python 명령을 사용하세요.

새 결과는 `runs/`에 저장하여 보존된 실험 자료를 덮어쓰지 않도록 합니다. 생성되는 `acados_build/`, `runs/`, Python 캐시는 Git에서 제외됩니다.

## 입력과 출력

`MPCC(track, cfg).plan(state, field)` 또는 `AcadosMPCC(track, cfg).plan(state, field)`를 호출합니다.

| 항목 | 의미 |
|---|---|
| `Track(points, half_width)` | 폐곡선 중심선 `[x, y]`와 일정 반폭(m) |
| `state` | `[x, y, yaw, vx, vy, yaw_rate, steering, acceleration, progress]` |
| `field.clearance(points)` | 관측된 자유 공간에서의 여유거리 |
| `controls` | `[jerk, steering_rate, virtual_progress_rate]`의 제어열 |
| `trajectory` | 초기 상태와 검증된 적분 궤적, 추가 제동 구간 |
| `corridor` | `[progress, lower_lateral_bound, upper_lateral_bound]` |
| `status` | 아래의 채택/실패 대응 상태 |

위치는 무게중심 기준이며 `vx`, `vy`는 차체 좌표계 속도입니다. SI 단위를 사용합니다. **출력은 Ackermann 속도·조향 명령이 아닙니다.** 실차에 연결하려면 상태 추정, 명령 변환, 지연 처리 등이 별도로 필요합니다.

- `optimized`: 최적화와 잔차·재적분·제동 검사를 통과한 계획.
- `reused_verified`: 이전 계획의 남은 제어열을 현재 조건에서 다시 검증하여 사용.
- `brake_verified`: 현재 모델과 정적 스캔에서 제동 검사를 통과.
- `brake_unverified`: 검증되지 않은 제동 명령. 안전 판정을 의미하지 않음.

실행 기본 차량은 `vehicle_profile.py`의 잠정 `measured` 프로파일입니다. `--vehicle prototype`으로 이전 차량 설정을 선택할 수 있습니다. 아래 표는 비교용 `Config()` 설정이며 실측 프로파일은 문서 하단을 참고하세요.

| 설정 | 기본값 |
|---|---:|
| 제어 간격 / 예측 단계 | 0.1초 / 20단계(2초) |
| 전진 속도 상한 | 3m/s |
| 가속도 / 제동 크기 상한 | 2 / 3m/s² |
| 조향각 / 조향속도 상한 | 0.40rad / 1.5rad/s |
| jerk 상한 | 12m/s³ |
| 차량 외접원 반경 / 기본 여유거리 | 0.32m / 0.04m |
| 통로 종방향 간격 / 최대 단면 수 | 0.15m / 51 |
| 검증 적분 간격 | 0.01초 |

차량 질량·관성·마찰·타이어 계수는 예시 파라미터이며 특정 실차에서 식별한 값이 아닙니다.

## 업로드 전 확인 (2026-11-30)

분리한 저장소 사본에서 전체 테스트 **30개 통과**를 확인했습니다. acados 내부 API 사용 중 deprecation 경고 4개가 있었으며 테스트 실패는 없었습니다. IPOPT와 acados 모두 oval의 무장애물/장애물 조건을 각각 1초(10주기) 실행하고 CSV·JSON·그림 생성까지 확인했습니다. 짧은 실행은 설정한 시간 종료(`timeout`)이며 완주 검증이 아닙니다. 아래 6조건 성능 수치는 이번에 다시 측정하지 않았습니다.

## 저장된 실험 결과

아래는 **2026-11-20에 저장된 개발 실험**이며 현재 장비에서 새로 측정한 수치가 아닙니다. 각 조건 1회, 3개 합성 트랙 × 장애물 유무의 6조건입니다.

| 비교 | 전체 계산 평균 | P95 | 최대 | 완주 / 충돌 / 정체 |
|---|---:|---:|---:|---:|
| IPOPT (솔버 비교) | 110.9ms | 338.6ms | 345.0ms | 5 / 0 / 1 |
| acados SQP (솔버 비교) | 48.1ms | 57.2ms | 63.3ms | 5 / 0 / 1 |
| acados, 검증 최적화 전 (별도 비교) | 46.9ms | 55.9ms | 63.6ms | 5 / 0 / 1 |
| acados, 검증 배치 처리 후 (별도 비교) | 35.7ms | 44.8ms | 49.5ms | 5 / 0 / 1 |

자료: [솔버 비교](gap_mpcc/acados_comparison/report.txt), [검증 계산 전후 비교](gap_mpcc/compute_comparison/report.txt), [최적화 후 조건별 결과](gap_mpcc/compute_batched/summary.json).

검증 배치 처리는 10ms 검사 지점을 그대로 유지하면서 CasADi 호출과 NumPy 기하 계산을 묶습니다. 저장된 전후 실험의 상태·제어·여유거리·최적화 수락 여부는 CSV 정밀도에서 같았으며, 전체 평균 계산시간이 약 24% 감소했습니다. 두 비교 실험은 별도 실행이므로 표의 행들을 하나의 연속 측정으로 취급하지 마세요.

![검증 배치 처리 후 기록된 궤적](gap_mpcc/compute_batched/trajectories.png)

### 좁은 트랙 장애물 조건: 미해결

`tight_obstacles`에서는 기본 버전이 출발하지 못하고 정체합니다. 저장된 조사에서는 솔버 성공 상태에도 예측 궤적이 스캔 여유거리 검사에서 거부됐습니다. 횡단면 사이 보간과 현재 위치에 연결되지 않는 Gap 선택 문제가 확인됐지만, 수정 실험도 전체 랩을 완주하지 못했습니다. 기본 버전에 실험 변경을 섞지 않았습니다.

상세: [통로 정체 조사](gap_mpcc/corridor_investigation.txt). 이 문서가 참조하는 별도 실험 폴더는 이 저장소에 포함하지 않습니다.

## 검증 범위와 한계

- 이상적인 360도·720빔·8m LiDAR, 정적 장애물, 정확한 위치, 알려진 중심선/폭을 사용합니다.
- 단일 스캔만 사용합니다. 동적 장애물 예측, 누적 지도, 온라인 마찰 적응, GP 모델은 없습니다.
- 플랜트와 제어기가 같은 차량 모델을 사용합니다. 모델 불일치와 센서/액추에이터 지연 검증이 아닙니다.
- **시뮬레이션은 계산 중 차량을 움직이지 않습니다.** 계산시간이 짧다는 결과를 실제 지연이 있는 폐루프 주행 성능으로 해석할 수 없습니다.
- `compute_ms`는 스캔 격자 생성·계획·검증 시간이며, 합성 LiDAR ray casting과 최초 C 생성/컴파일은 제외합니다. NUC 실측이 아닙니다.
- `solve_ms`는 솔버 호출·파라미터 전송·결과 수집을 포함합니다. acados의 `core_solve_ms`는 C 내부 계측입니다.
- 시간 수락 한도는 늦게 반환된 계획을 거부하는 조건이며 하드 실시간 중단 장치가 아닙니다.
- 샘플 기반 충돌/제동 검사는 연속시간 안전 증명이나 강인 MPC 보장이 아닙니다.
- 다른 제어기와 동일 조건 성능 우위는 아직 검증하지 않았습니다.

## 참고

- [Liniger MPCC 공개 구현](https://github.com/alexliniger/MPCC)
- [참고 논문: arXiv 1711.07300](https://arxiv.org/abs/1711.07300)

별도 사용 허가를 임의로 추가하지 않았습니다. acados 등 외부 의존성의 라이선스는 각 프로젝트를 확인하세요.

### 선택형 직사각형 차량 모델

`Config(footprint='box', body_front=..., body_rear=..., body_width=...)`로
무게중심 기준 앞/뒤 길이와 전체 폭(m)을 지정합니다. 타이어와 최대 조향 시
돌출 범위를 포함해야 합니다. 저수준 `Config()`는 비교용 `circle`을 유지하고, 벤치마크 실행 기본값은 아래 실측 기반 박스 프로파일입니다.
박스 모드에서 생략한 앞/뒤 길이는 각각 기존 반경 0.32m, 생략한 폭은 0.64m로
대체됩니다. 이는 실차 치수가 아니라 기존 원을 포함하는 보수적 기본값입니다.

Gap 후보는 트랙 접선 방향으로 정렬된 박스로 검사하고, MPCC는 차량 방향에
따른 추가 횡폭을 통로 제약에 반영합니다. 곡선 통로에서의 정확한 다각형 포함
제약은 아니므로 최종 10ms 검증은 계속 필요합니다. 검증은 박스 내부 전체를
덮는 작은 원들의 거리 하한을 사용하며 `body_sample_step`으로 덮개 해상도를
설정합니다. 네 모서리만 검사하지 않습니다. 더 작은 간격은 추가 보수성을
줄이지만 계산 비용을 높입니다. 벤치마크의 실제 장애물 검사에도 같은 차량
모델을 사용합니다. `benchmark.run(..., cfg=Config(footprint='box', ...))`로
실측 치수를 전달할 수 있습니다. 기본 CLI는 실측 기반 박스 모델을 사용합니다.

글로벌 경로 최적화는 아직 기존 원 기반 경계 여유를 사용하므로 박스가 들어가는
모든 좁은 경로를 활용하지 못할 수 있습니다. 공간 샘플링과 10ms 시간 검사는
연속시간 안전 보장이 아닙니다. 박스 모드의 실시간 성능과 좁은 트랙 완주는
별도 검증이 필요합니다.

### 제공된 실측 프로파일 (잠정)

`vehicle_profile.py`는 사용자 제공 수치와 적용 가정을 보존합니다.
`source /workspace/setup/gap-env.sh` 후 `cd gap_mpcc`에서:

```bash
python benchmark.py --vehicle measured --solver acados --tracks tight --max-seconds 1 --output runs/measured
```

기본 CLI 및 `benchmark.run()` 프로파일은 `measured`입니다. 값은 잠정이며 추후 측정으로 변경할 수 있습니다. 기존 비교 실험은 `--vehicle prototype`으로 실행합니다.
`measured`는 박스 0.510×0.268m, 질량 3.889kg, 축간거리 0.321m를 사용합니다.
앞/뒤 축 하중 1.782/1.786kg의 **비율만** 이용해 lf≈0.160680m,
lr≈0.160320m로 추정합니다. 하중 합이 질량과 다르므로 확정 CG 측정이 아닙니다.
동일 앞뒤 돌출 0.0945m를 가정하여 COM 기준 박스 앞/뒤 길이는
0.255180/0.254820m입니다. 전체 폭과 뒤 윤거가 모두 0.268m인 모순은 미확인입니다.

`servo = 0.6392 - 2.6407 * steering_angle`을 가정하면 입력 범위
0.236~0.958은 약 -0.120726~+0.152687rad입니다. 현재 대칭 조향 제약에는
작은 쪽 ±0.120726rad를 적용합니다. 비대칭 조향 제약은 아직 구현하지 않았습니다.
가속 7.5m/s²·제동 8m/s²·속도 12m/s는 기록만 보존하고 제어 상한은 기존
2m/s²·3m/s²·3m/s를 유지합니다. 33ms에서 조향속도나 지연을 역산하지 않습니다.
관성·마찰·타이어 계수는 기존 예시 값이며, 센서 외부 파라미터·구름저항·공기저항·
구동 지연은 저장만 하고 현재 합성 시뮬레이터 모델에는 반영하지 않았습니다.
실행 결과 provenance.json에 실제 설정과 원시 측정값·가정을 함께 기록합니다.

초기 acados 실행 확인은 tight의 무장애물/장애물 각 0.2초만 수행했습니다.
완주 또는 성능 검증이 아니며, 장애물 조건에서는 ACADOS_4로 계획이 거부됐습니다.
