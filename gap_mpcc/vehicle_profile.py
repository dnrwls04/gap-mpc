"""User measurements, with explicit provisional assumptions for simulation."""
from dataclasses import replace
import math
from mpcc_controller import Config

MEASUREMENTS = {
    'wheelbase_m': .321, 'overall_length_m': .510, 'overall_width_m': .268,
    'front_track_m': .263, 'rear_track_m': .268,
    'effective_wheel_radius_m': .0486, 'mass_kg': 3.889,
    'front_axle_scale_kg': 1.782, 'rear_axle_scale_kg': 1.786,
    'cg_height_raw': {'dw': 1.212, 'dh': .02}, 'yaw_inertia': None,
    'lidar_xyz_base_link_m': [.295, 0, .095],
    'imu_xyz_base_link_m': [.295, 0, .095],
    'servo_offset': .6392, 'servo_gain': -2.6407, 'servo_limits': [.236, .958],
    'steering_step_time_s': .033,
    'speed_to_erpm_gain': 7197.2, 'speed_to_erpm_offset': 6.9,
    'measured_acceleration_max_mps2': 7.5, 'measured_braking_max_mps2': 8.,
    'measured_speed_max_mps': 12., 'drive_latency_s': .020,
    'rolling_resistance_N': 2.568, 'aerodynamic_drag_N_s2_m2': .0899,
}
ASSUMPTIONS = [
    'Provisional simulation profile, not an identified real-vehicle model.',
    'Overall width conflicts with rear track width; .268m used as supplied pending confirmation.',
    'Axle loads sum to 3.568kg, unlike mass 3.889kg; only their normalized ratio estimates CG.',
    'Equal front/rear overhangs assumed: (.510-.321)/2 m; CG is not assumed at box center.',
    'Servo = offset + gain * angle(rad) assumed; symmetric limit uses the smaller measured side.',
    'Yaw inertia and tire/friction parameters retain prototype values, not measured values.',
    'Control speed/acceleration/braking limits remain conservative prototype settings.',
    '33ms is a step duration, not an identified rate limit or transport delay.',
    'Sensor extrinsics, drag, drivetrain calibration and latency are recorded but not modeled.',
    'Steering-dependent tire envelope has not been measured.',
]


def measured_config():
    m = MEASUREMENTS
    total = m['front_axle_scale_kg'] + m['rear_axle_scale_kg']
    lf = m['wheelbase_m'] * m['rear_axle_scale_kg'] / total
    lr = m['wheelbase_m'] - lf
    overhang = (m['overall_length_m'] - m['wheelbase_m']) / 2
    front, rear = lf + overhang, lr + overhang
    angles = [(v-m['servo_offset'])/m['servo_gain'] for v in m['servo_limits']]
    return replace(Config(), mass=m['mass_kg'], lf=lf, lr=lr,
                   footprint='box', body_front=front, body_rear=rear,
                   body_width=m['overall_width_m'],
                   body_radius=math.hypot(max(front,rear),m['overall_width_m']/2),
                   steer_max=min(abs(a) for a in angles))
