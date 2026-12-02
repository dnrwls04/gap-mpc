"""Launch only an isolated shadow controller; no driver or /drive publisher."""
from pathlib import Path
from launch import LaunchDescription
from launch.actions import DeclareLaunchArgument, OpaqueFunction
from launch.substitutions import LaunchConfiguration
from launch_ros.actions import Node


def _node(context):
    get = lambda name: LaunchConfiguration(name).perform(context)
    root = Path(get('stack_root')).expanduser()
    raceline = Path(get('raceline')).expanduser()
    map_yaml = Path(get('map_yaml')).expanduser()
    if not root.is_dir() or not raceline.is_file() or not map_yaml.is_file():
        raise RuntimeError('stack_root, raceline CSV and map_yaml must exist on this computer')
    return [Node(package='gap_mpcc_node', executable='gap_mpcc_node',
                 namespace='gap_mpcc', name='controller', output='screen',
                 parameters=[dict(stack_root=str(root), raceline=str(raceline),
                                  map_yaml=str(map_yaml), build_root=get('build_root'),
                                  pose_topic=get('pose_topic'), scan_topic=get('scan_topic'),
                                  wheel_topic=get('wheel_topic'), servo_topic=get('servo_topic'))],
                 additional_env={'OPENBLAS_NUM_THREADS':'1', 'OMP_NUM_THREADS':'1'})]


def generate_launch_description():
    return LaunchDescription([
        DeclareLaunchArgument('stack_root', default_value=str(Path.home()/'unicorn_ws')),
        DeclareLaunchArgument('raceline', description='Absolute path to active raceline CSV'),
        DeclareLaunchArgument('map_yaml', description='Absolute path to matching occupancy-map YAML'),
        DeclareLaunchArgument('build_root', default_value=str(Path.home()/'.cache/gap_mpcc/acados')),
        DeclareLaunchArgument('pose_topic', default_value='', description='Empty: read ff_controller.yaml'),
        DeclareLaunchArgument('scan_topic', default_value='/scan'),
        DeclareLaunchArgument('wheel_topic', default_value='/vesc/odom'),
        DeclareLaunchArgument('servo_topic', default_value='/vesc/sensors/servo_position_command'),
        OpaqueFunction(function=_node),
    ])
