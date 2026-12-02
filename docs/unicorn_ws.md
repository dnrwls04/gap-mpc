# unicorn_ws에 격리 배치

현재 상태: 패키지/launch를 클라우드에서 준비했습니다. **NUC에 배포하지 않았습니다.**
2026-12-02 클라우드에서 `nuc14@192.168.70.14:22` 접속은 `Connection refused`였습니다.
실제 NUC의 ROS 환경, 토픽, 설치된 acados, 파일 경로는 아직 미확인입니다.

확인 근거는 로컬의 `unicorn-racing-2027` 소스입니다: Conda `unicorn`의 ROS2
Jazzy, `unicorn.sh`의 CycloneDDS/ROS_DOMAIN_ID 14, `/locest/odometry`, `/scan`,
`/vesc/odom`, `/vesc/sensors/servo_position_command`, `/drive` → cmd_gate → VESC.
이 내용은 NUC의 현재 구성을 보증하지 않습니다.

## 충돌 방지 구성

- 패키지 이름 `gap_mpcc_node`, 노드 `/gap_mpcc/controller`.
- 발행은 `/gap_mpcc/drive_candidate`와 `/gap_mpcc/status`만 사용합니다.
- 기존 드라이버, localization, ff_controller, cmd_gate를 다시 실행하거나 수정하지 않습니다.
- `/drive` 또는 `/vesc/ackermann_cmd`로 명령을 연결하지 않습니다.
- 제어 모듈은 실행 파일 전용 디렉터리에 설치하여 다른 패키지의 Python import와 격리합니다.
- acados 생성물은 기본 `~/.cache/gap_mpcc/acados`에 저장합니다.
- 같은 노드가 이미 실행 중이면 중복 launch하지 않습니다.

현재 launch는 **shadow 관측용**입니다. 실제 구동을 시작하는 launch가 아닙니다.
새 gap 경로 생성과 공통 솔버 설정을 사용하되, 차량 크기/보정은 기존 스택 설정을
읽고 속도를 1m/s 이하로 제한합니다. 이 조합의 실차/ROS 실행은 아직 미검증입니다.

## NUC 접속 후 확인할 항목

1. `~/unicorn_ws`의 Git 변경, `colcon list`, `ros2 node list`, `ros2 topic list -t`.
2. `source ~/unicorn_ws/unicorn.sh` 후 Python/ROS 배포판 및 `acados_template`,
   `casadi`, `numpy`, `scipy`, `yaml`, `PIL` import와 `ACADOS_SOURCE_DIR`.
3. `src/unicorn_bringup/config/{vesc,cmd_gate,sensors_tf}.yaml`,
   `src/unicorn_control/config/ff_controller.yaml`, `tools/raceline/config/racecar_f110.ini`.
4. 현재 map과 raceline CSV, pose의 `map -> base_link`, laser frame 및 TF,
   servo feedback 실제 메시지 타입, scan/odom 시간 기준.

기존 Conda 환경이나 전역 패키지를 무조건 업그레이드하지 않습니다. 이미 설치된
acados/ROS ABI와 호환되는지 먼저 확인해야 합니다.

## 배치 후 사용할 명령

이 저장소를 다른 패키지와 겹치지 않는 `~/unicorn_ws/src/gap_mpcc_node`에 둡니다.
기존에 그 경로가 있으면 덮어쓰지 말고 내용을 먼저 확인합니다.

```bash
source ~/unicorn_ws/unicorn.sh
cd ~/unicorn_ws
colcon build --packages-select gap_mpcc_node --symlink-install
source install/setup.bash
ros2 launch gap_mpcc_node gap_mpcc.launch.py \
  stack_root:=$HOME/unicorn_ws \
  raceline:=/absolute/path/to/active/raceline.csv \
  map_yaml:=/absolute/path/to/matching/map.yaml
```

`map_yaml`은 raceline과 같은 지도의 occupancy YAML이어야 합니다. 기존 스택에서
확인한 실제 경로를 사용합니다. map을 임의로 선택하지 않습니다.
`pose_topic`, `scan_topic`, `wheel_topic`, `servo_topic` launch 인수로 입력 토픽을
명시할 수 있습니다. `pose_topic`을 생략하면 ff_controller.yaml 설정을 읽습니다.

ROS 환경에는 기존 acados의 `ACADOS_SOURCE_DIR`와 해당 lib 디렉터리의
`LD_LIBRARY_PATH`가 필요합니다. 첫 시작 시 솔버 생성/컴파일 시간이 발생할 수 있습니다.

```bash
ros2 topic echo /gap_mpcc/status
ros2 topic info /gap_mpcc/drive_candidate --verbose
```

기존 `/drive` publisher 구성이 바뀌지 않았는지도 확인합니다. 실제 주행 연결은
shadow 로그·시간·입력 좌표계 확인 후 기존 명령 선택 구조에 맞춰 별도로 통합해야 합니다.
