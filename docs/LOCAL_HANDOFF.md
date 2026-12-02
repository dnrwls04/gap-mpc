# 로컬 작업 인계 — 2026-12-02

## 이어서 할 목표

`ssh nuc14@192.168.70.14`로 NUC에 접속하여 실제 `~/unicorn_ws` 구성을 확인하고,
이 저장소를 `~/unicorn_ws/src/gap_mpcc_node`에 독립 패키지로 배치합니다.
기존 스택과 충돌하지 않게 ROS2 launch로 실행하는 것이 목표입니다.

## 현재 상태

- 기존 기준 커밋 `9280448`: gap-MPCC/acados 단일 구성, 중복 버전 정리 완료.
- 이 커밋 이후 추가한 ROS2 패키지: `package.xml`, `CMakeLists.txt`,
  `scripts/gap_mpcc_node`, `launch/gap_mpcc.launch.py`.
- launch는 `/gap_mpcc/controller` 하나만 시작하며 후보 명령과 진단만 발행합니다.
  실제 차량 명령 `/drive`로는 연결하지 않습니다.
- shadow 어댑터는 최신 gap 경로 생성과 공통 SQP 설정을 사용합니다. 차량 보정값과
  보수적 크기는 스택 파일에서 읽으며, 속도는 1m/s 이하입니다.
- **NUC에 파일을 복사하거나 설치한 적이 없습니다. ROS2 빌드·실행도 미검증입니다.**
- 클라우드는 NUC 사설망에 접근하지 못했습니다. 사용자 로컬 컴퓨터에서는 SSH
  host-key 변경 경고까지 도달했습니다. NUC에서 직접 키 지문을 확인한 뒤 로컬
  known_hosts를 갱신해야 합니다. 비밀번호/개인키는 저장소에 포함하지 않습니다.

## 먼저 실행할 순서

1. 이 저장소 최신 `main`을 로컬에 받습니다. 변경이 있는 기존 checkout에 강제 reset하지 않습니다.
2. 차량 네트워크에서 SSH 접속 후 `hostname`, `~/unicorn_ws`, 기존 Git 변경과
   실행 중인 ROS 노드/토픽을 확인합니다. 아직 기존 프로세스를 종료하지 않습니다.
3. `source ~/unicorn_ws/unicorn.sh` 이후 실제 ROS/Python/acados 버전을 확인합니다.
   참조 스택은 Conda `unicorn`의 ROS2 Jazzy / CycloneDDS / domain 14지만,
   NUC가 동일한지는 직접 확인해야 합니다.
4. 기존 `~/unicorn_ws/src/gap_mpcc_node`가 없을 때 이 저장소를 그 위치에 clone합니다.
   있다면 먼저 remote/branch/수정 상태를 확인합니다.
5. [배치 문서](unicorn_ws.md)에 나열한 보정 YAML, 활성 지도/raceline, 입력 토픽,
   frame, timestamp를 확인하고 필요한 어댑터 차이를 수정합니다.
6. 패키지만 선택하여 build하고 shadow launch로 상태/계산 시간/후보 명령을 확인합니다.
   기존 드라이버/제어기/cmd_gate 설정이나 실행 구성을 덮어쓰지 않습니다.

```bash
# NUC에서 해당 경로가 아직 없을 때
git clone https://github.com/dnrwls04/gap-mpc.git ~/unicorn_ws/src/gap_mpcc_node
source ~/unicorn_ws/unicorn.sh
cd ~/unicorn_ws
colcon build --packages-select gap_mpcc_node --symlink-install
source install/setup.bash
```

launch 명령과 토픽 인수는 [unicorn_ws.md](unicorn_ws.md)에 있습니다. 지도 경로는
예시를 그대로 쓰지 말고 활성 지도로 설정합니다. 실제 차량 구동 연결은 아직
구현하지 않았으며, 기존 명령 선택 구조와 watchdog에 맞춘 후속 통합이 필요합니다.

## 검증 범위와 남은 알고리즘 문제

이번 푸시 전 Python 회귀 테스트: **126 passed, 6 subtests passed**.
ROS 패키지 XML 및 launch/실행 파일 구문 검사는 통과했으나, ROS2 런타임이
없는 클라우드이므로 colcon build와 ROS2 launch 실행은 검증하지 못했습니다.

합성 시험에서 66cm 장애물–벽 공간의 회피·복귀와 기존 넓은 쪽 회피를 확인했습니다.
60cm·55cm, 1m 앞 장애물, 곡선 회피는 해결 완료가 아닙니다. 40ms 최악 시간도
보장하지 않습니다. 6~7m/s 실차 검증이나 3D 글로벌 플래너 연결은 하지 않았습니다.
[기존 합성 주행 결과](../gap_mpcc/diagnostics/gap_targets.md)를 참고하세요.

일반 실행 설정은 `release_config.py`, 차량 실측/가정은 `vehicle_profile.py`,
NUC 연결 경계는 `unicorn_adapter.py`/`unicorn_shadow_node.py`입니다.
실행 생성물은 `runs/`, `acados_build/`, `~/.cache/gap_mpcc/acados`로 분리합니다.

로컬 Codex에 다음과 같이 전달하면 이어서 작업할 수 있습니다:

> docs/LOCAL_HANDOFF.md와 docs/unicorn_ws.md를 읽고, NUC의 unicorn_ws 실제
> 구성을 먼저 조사한 뒤 gap_mpcc_node만 격리 배치하고 build/launch를 검증해 줘.
> 기존 제어기와 드라이버 설정을 덮어쓰지 말고, 현재 shadow 출력 상태부터 확인해 줘.
