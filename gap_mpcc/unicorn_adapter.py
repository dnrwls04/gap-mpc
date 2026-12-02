"""ROS-independent boundary adapter for unicorn-racing-2027.

This is a shadow/replay integration, not a vehicle release. Rear-axle velocity
and commanded servo position are estimates, not COM slip/steering measurements.
"""
from dataclasses import replace
import configparser
import json
from pathlib import Path
import numpy as np
import yaml
from mpcc_controller import Track
from vehicle_profile import measured_config


def ros_parameters(path):
    return yaml.safe_load(Path(path).read_text())['/**']['ros__parameters']


def stack_profile(root):
    root=Path(root)
    vesc=ros_parameters(root/'src/unicorn_bringup/config/vesc.yaml')
    gate=ros_parameters(root/'src/unicorn_bringup/config/cmd_gate.yaml')
    ff=ros_parameters(root/'src/unicorn_control/config/ff_controller.yaml')
    sensor=yaml.safe_load((root/'src/unicorn_bringup/config/sensors_tf.yaml').read_text())
    gain=float(vesc['steering_angle_to_servo_gain']);offset=float(vesc['steering_angle_to_servo_offset'])
    wheelbase=float(vesc['wheelbase'])
    if not np.isfinite([gain,offset,wheelbase]).all() or abs(gain)<1e-9 or wheelbase<=0:
        raise ValueError('invalid stack calibration')
    angles=sorted((float(vesc[k])-offset)/gain for k in ['servo_min','servo_max'])
    if not angles[0]<0<angles[1]:raise ValueError('servo calibration does not contain straight steering')
    limit=min(-angles[0],angles[1],float(gate['max_steering_left']),float(gate['max_steering_right']),
              float(ff['steer_max_left']),float(ff['steer_max_right']))
    old=measured_config();lr=wheelbase*old.lr/(old.lf+old.lr);lf=wheelbase-lr
    parser=configparser.ConfigParser()
    parser.read(root/'tools/raceline/config/racecar_f110.ini')
    planner=json.loads(parser['GENERAL_OPTIONS']['veh_params'])
    length=max(old.body_front+old.body_rear,float(planner['length']))
    width=max(old.body_width,float(planner['width']))
    if not np.isfinite([length,width]).all() or min(length,width)<=0:
        raise ValueError('invalid planner vehicle envelope')
    overhang=(length-wheelbase)/2
    if overhang<=0 or limit<=0:raise ValueError('inconsistent vehicle dimensions/limits')
    cfg=replace(old,lf=lf,lr=lr,body_front=lf+overhang,body_rear=lr+overhang,
                body_radius=float(np.hypot(max(lf,lr)+overhang,width/2)),
                body_width=width,steer_max=limit,speed_max=min(1.,float(gate['max_speed'])),
                global_reference=False,local_reference=False,max_cpu_time=.06,accept_wall_time=.08)
    return cfg,dict(servo_gain=gain,servo_offset=offset,servo_min=float(vesc['servo_min']),
                    servo_max=float(vesc['servo_max']),sensor_parent=sensor['parent'],
                    sensors=sensor['transforms'],pose_topic=ff['pose_topic'],
                    command_gate_timeout=float(gate['timeout']),
                    planner_vehicle=planner,
                    note='Envelope is max of user dimensions and stack planner; equal overhang/CG load ratio/inertia/tire model provisional; steering gain not remeasured after horn change')


def rear_to_com(pose,vx,yaw_rate,steering,accel,cfg,progress=0.):
    pose=np.asarray(pose,float)
    values=np.r_[pose,vx,yaw_rate,steering,accel,progress]
    if pose.shape!=(3,) or not np.isfinite(values).all():raise ValueError('invalid vehicle state')
    x=np.zeros(9);x[:3]=pose
    x[:2]+=cfg.lr*np.array([np.cos(pose[2]),np.sin(pose[2])])
    x[3:]=[vx,cfg.lr*yaw_rate,yaw_rate,steering,accel,progress]
    return x


def sensor_pose(rear_pose,extrinsic):
    yaw=rear_pose[2];dx,dy=extrinsic['x'],extrinsic['y']
    if abs(extrinsic.get('roll',0.))>.02 or abs(extrinsic.get('pitch',0.))>.02:
        raise ValueError('nonplanar laser requires 3D projection')
    result=np.array([rear_pose[0]+np.cos(yaw)*dx-np.sin(yaw)*dy,
                     rear_pose[1]+np.sin(yaw)*dx+np.cos(yaw)*dy,yaw+extrinsic['yaw']])
    if not np.isfinite(result).all():raise ValueError('invalid laser extrinsic')
    return result


def servo_angle(command,calibration):
    if not np.isfinite(command) or not calibration['servo_min']<=command<=calibration['servo_max']:
        raise ValueError('invalid servo feedback')
    return (command-calibration['servo_offset'])/calibration['servo_gain']


def fresh(now,stamps,max_age=.15):
    return bool(stamps and np.isfinite([now,*stamps]).all() and
                all(0.<=now-stamp<=max_age for stamp in stamps))


def interpolate_pose(history,stamp,max_gap=.15):
    times=np.asarray([p[0] for p in history])
    if len(times)<2 or stamp<times[0] or stamp>times[-1] or np.any(np.diff(times)<=0):
        raise ValueError('scan timestamp is not bracketed by pose history')
    j=min(max(int(np.searchsorted(times,stamp)),1),len(times)-1)
    if times[j]-times[j-1]>max_gap:raise ValueError('pose history gap')
    a,b=np.asarray(history[j-1][1]),np.asarray(history[j][1]);weight=(stamp-times[j-1])/(times[j]-times[j-1])
    result=a+weight*(b-a)
    result[2]=a[2]+weight*np.arctan2(np.sin(b[2]-a[2]),np.cos(b[2]-a[2]))
    return result


def load_raceline(path):
    data=np.genfromtxt(path,delimiter=',',names=True)
    needed=['x_m','y_m','vx_mps','d_left','d_right']
    if data.ndim!=1 or len(data)<5 or not set(needed)<=set(data.dtype.names or ()):
        raise ValueError('invalid unicorn raceline CSV')
    if not all(np.isfinite(data[n]).all() for n in needed) or np.any(data['d_left']<=0) or np.any(data['d_right']<=0) or np.any(data['vx_mps']<0):
        raise ValueError('nonfinite/invalid raceline values')
    # The optimized raceline is already the reference: do not optimize it again.
    # Width is an outer search envelope only; recorded map + scan must constrain
    # actual local boundaries. Variable CSV side widths are not assumed constant.
    track=Track(np.c_[data['x_m'],data['y_m']],float(max(data['d_left'].max(),data['d_right'].max())))
    return track,float(data['vx_mps'].min())


class MapField:
    """Conservative known-map clearance; unknown map cells remain occupied."""
    def __init__(self,path):
        from PIL import Image
        from scipy.ndimage import distance_transform_edt
        path=Path(path);meta=yaml.safe_load(path.read_text())
        pixels=np.asarray(Image.open(path.parent/meta['image']).convert('L'),float)/255.
        probability=pixels if int(meta.get('negate',0)) else 1.-pixels
        free=probability<float(meta['free_thresh'])
        free[[0,-1],:]=False;free[:,[0,-1]]=False
        self.resolution=float(meta['resolution']);self.origin=np.asarray(meta['origin'],float)
        if self.resolution<=0 or not np.isfinite(self.origin).all():raise ValueError('invalid map transform')
        self.distance=distance_transform_edt(np.flipud(free))*self.resolution

    def clearance(self,points):
        p=np.asarray(points)-self.origin[:2];c,s=np.cos(self.origin[2]),np.sin(self.origin[2])
        q=np.stack([c*p[...,0]+s*p[...,1],-s*p[...,0]+c*p[...,1]],axis=-1)
        ij=np.floor(q/self.resolution).astype(int)
        shape=np.array(self.distance.shape[::-1]);valid=np.all((ij>=0)&(ij<shape),axis=-1)
        ij=np.clip(ij,0,shape-1)
        return np.where(valid,self.distance[ij[...,1],ij[...,0]]-self.resolution*np.sqrt(2),0.)


class ObservedMapField:
    def __init__(self,scan,map_field,motion_reserve=0.):
        self.scan=scan;self.map=map_field;self.reserve=motion_reserve
        # Return points only rank/reject hypotheses; clearance still intersects
        # observed scan and known map, including the scan-motion reserve.
        self.obstacle_points=getattr(scan,'obstacle_points',None)
    def clearance(self,points):
        return np.minimum(self.scan.clearance(points)-self.reserve,self.map.clearance(points))
