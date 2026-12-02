"""ROS 2 shadow node: candidate commands only, NEVER /drive or VESC commands.

Run with the same ROS Python environment as the vehicle, plus the MPCC deps.
No dynamic-obstacle model or per-beam scan deskew; reject stale data and report
uncertainties before considering a separately reviewed live-command integration.
"""
from collections import deque
from dataclasses import replace
import json
import time
import numpy as np
import rclpy
from rclpy.node import Node
from rclpy.qos import qos_profile_sensor_data
from nav_msgs.msg import Odometry
from sensor_msgs.msg import LaserScan
from std_msgs.msg import Float64, String
from ackermann_msgs.msg import AckermannDriveStamped
from acados_controller import AcadosMPCC
from release_config import solver_options
from cached_scan_field import ScanField
from unicorn_adapter import (stack_profile,load_raceline,rear_to_com,sensor_pose,
                             servo_angle,fresh,interpolate_pose,MapField,ObservedMapField)


def stamp(msg):return msg.header.stamp.sec+msg.header.stamp.nanosec*1.e-9


def pose2d(msg):
    p=msg.pose.pose.position;q=msg.pose.pose.orientation
    norm=np.linalg.norm([q.x,q.y,q.z,q.w])
    if not np.isfinite(norm) or abs(norm-1.)>.01:raise ValueError('invalid pose quaternion')
    return np.array([p.x,p.y,np.arctan2(2*(q.w*q.z+q.x*q.y),1-2*(q.y*q.y+q.z*q.z))])


class ShadowNode(Node):
    def __init__(self):
        super().__init__('gap_mpcc_shadow')
        root=self.declare_parameter('stack_root','').value
        csv=self.declare_parameter('raceline','').value
        map_yaml=self.declare_parameter('map_yaml','').value
        self.cfg,self.cal=stack_profile(root)
        self.track,cap=load_raceline(csv);self.cfg=replace(self.cfg,speed_max=min(self.cfg.speed_max,cap),
            local_reference=True,complete_bypass=True,accept_feasible_maxiter=True)
        self.map=MapField(map_yaml)
        build_root=self.declare_parameter('build_root','').value or None
        self.ctl=AcadosMPCC(self.track,self.cfg,build_root=build_root,**solver_options())
        pose_topic=self.declare_parameter('pose_topic','').value or self.cal['pose_topic']
        scan_topic=self.declare_parameter('scan_topic','/scan').value
        wheel_topic=self.declare_parameter('wheel_topic','/vesc/odom').value
        servo_topic=self.declare_parameter('servo_topic','/vesc/sensors/servo_position_command').value
        self.history=deque(maxlen=100);self.pose=None;self.wheel=None;self.servo=None;self.scan=None
        self.progress=None;self.invalid='waiting_for_inputs'
        self.candidate=self.create_publisher(AckermannDriveStamped,'drive_candidate',1)
        self.status=self.create_publisher(String,'status',10)
        self.create_subscription(Odometry,pose_topic,self.pose_cb,qos_profile_sensor_data)
        self.create_subscription(Odometry,wheel_topic,self.wheel_cb,qos_profile_sensor_data)
        self.create_subscription(Float64,servo_topic,self.servo_cb,10)
        self.create_subscription(LaserScan,scan_topic,self.scan_cb,qos_profile_sensor_data)
        self.create_timer(self.cfg.dt,self.tick)
        self.get_logger().info(f'SHADOW ONLY: {self.candidate.topic_name} is not connected to cmd_gate')

    def now(self):return self.get_clock().now().nanoseconds*1.e-9

    def pose_cb(self,msg):
        try:
            if msg.header.frame_id!='map' or msg.child_frame_id!='base_link':
                raise ValueError('expected map -> base_link odometry')
            p=pose2d(msg);w=float(msg.twist.twist.angular.z);t=stamp(msg)
            if not np.isfinite(np.r_[p,w,t]).all():raise ValueError('nonfinite pose')
            if self.history and t<=self.history[-1][0]:
                self.history.clear();self.progress=None;self.ctl.previous=None;self.ctl.backup=None
            self.history.append((t,p));self.pose=(t,p,w)
        except ValueError as e:self.pose=None;self.invalid=str(e)

    def wheel_cb(self,msg):
        t=stamp(msg);v=float(msg.twist.twist.linear.x)
        if msg.child_frame_id!='base_link' or not np.isfinite([t,v]).all():
            self.wheel=None;self.invalid='invalid wheel odometry';return
        a=0.
        if self.wheel and .005<t-self.wheel[0]<.2:
            a=.25*(v-self.wheel[1])/(t-self.wheel[0])+.75*self.wheel[2]
        self.wheel=(t,v,a)

    def servo_cb(self,msg):
        try:self.servo=(self.now(),servo_angle(msg.data,self.cal))
        except ValueError as e:self.servo=None;self.invalid=str(e)

    def scan_cb(self,msg):
        try:
            angles=msg.angle_min+np.arange(len(msg.ranges))*msg.angle_increment
            ScanField.prepare(angles,msg.range_max)
            self.scan=msg
        except ValueError as e:
            self.scan=None;self.invalid=str(e)

    def publish(self,speed,steer,reason,details=None):
        msg=AckermannDriveStamped();msg.header.stamp=self.get_clock().now().to_msg();msg.header.frame_id='base_link'
        msg.drive.speed=float(speed);msg.drive.steering_angle=float(steer);self.candidate.publish(msg)
        self.status.publish(String(data=json.dumps(dict(shadow=True,reason=reason,**(details or {})))))

    def tick(self):
        start=time.perf_counter()
        try:
            if self.pose is None or self.wheel is None or self.servo is None or self.scan is None:
                raise ValueError(self.invalid)
            stamps=[self.pose[0],self.wheel[0],self.servo[0],stamp(self.scan)]
            if not fresh(self.now(),stamps):raise ValueError('stale_or_future_input')
            if abs(self.pose[0]-self.wheel[0])>.05:raise ValueError('pose_wheel_time_skew')
            scan=self.scan;count=len(scan.ranges)
            if count<3 or scan.angle_increment<=0 or not np.isfinite([scan.range_min,scan.range_max,scan.angle_min,scan.angle_increment,scan.time_increment]).all() or scan.range_min<0 or scan.range_max<=scan.range_min or scan.time_increment<0:
                raise ValueError('invalid LaserScan metadata')
            extrinsic=self.cal['sensors'].get(scan.header.frame_id)
            if self.cal['sensor_parent']!='base_link' or extrinsic is None:raise ValueError('missing laser extrinsic')
            rear_at_scan=interpolate_pose(self.history,stamp(scan))
            origin=sensor_pose(rear_at_scan,extrinsic)
            duration=(count-1)*scan.time_increment
            # Conservative static-scene scan-motion reserve, not deskew. Large
            # motion is rejected; a real per-beam deskew still needs validation.
            reserve=duration*(abs(self.wheel[1])+abs(self.pose[2])*(min(scan.range_max,10.)+np.hypot(extrinsic['x'],extrinsic['y'])))
            if reserve>.03:raise ValueError('scan_motion_requires_deskew')
            ranges=np.asarray(scan.ranges,float)
            ranges=np.where((ranges>=scan.range_min)&((ranges<=scan.range_max)|np.isposinf(ranges)),ranges,np.nan)
            angles=scan.angle_min+np.arange(count)*scan.angle_increment
            field=ObservedMapField(ScanField(origin,angles,ranges,scan.range_max),self.map,reserve)
            x=rear_to_com(self.pose[1],self.wheel[1],self.pose[2],self.servo[1],self.wheel[2],self.cfg)
            if self.progress is None:
                self.progress=float(self.track.samples[self.track.tree.query(x[:2])[1]])
            x[8]=self.track.project(x[:2],self.progress)
            if x[8]>=self.track.length or x[8]<0.:
                x[8]%=self.track.length
                self.ctl.previous=None;self.ctl.backup=None
            self.progress=x[8]
            result=self.ctl.plan(x,field)
            elapsed=time.perf_counter()-start
            if elapsed>self.cfg.accept_wall_time or not fresh(self.now(),stamps):
                raise ValueError('stale_or_late_result')
            if result['status']=='brake_unverified':raise ValueError('unverified_braking_plan')
            next_state=np.asarray(self.ctl.step(x,result['controls'][0])).ravel()
            speed=max(0.,float(next_state[3]));steer=float(next_state[6])
            if not np.isfinite([speed,steer]).all() or speed>self.cfg.speed_max+.002 or abs(steer)>self.cfg.steer_max+.002:
                raise ValueError('invalid_candidate_command')
            self.publish(speed,steer,result['status'],dict(failure=result.get('failure'),
                cycle_ms=elapsed*1000,solver=self.ctl.solver.stats(),scan_motion_reserve_m=reserve,
                estimates='servo command, rear no-slip velocity, wheel-derived acceleration'))
        except (ValueError,RuntimeError) as e:
            self.ctl.previous=None;self.ctl.backup=None
            self.publish(0.,0.,str(e))


def main():
    rclpy.init();node=ShadowNode()
    try:rclpy.spin(node)
    except KeyboardInterrupt:pass
    finally:node.destroy_node();rclpy.shutdown()


if __name__=='__main__':main()
