import numpy as np
import pytest
from unicorn_adapter import rear_to_com,sensor_pose,servo_angle,fresh,interpolate_pose,MapField,stack_profile,load_raceline
from vehicle_profile import measured_config


def test_rear_axle_com_and_laser_are_distinct():
    c=measured_config();pose=np.array([1.,2.,np.pi/2])
    x=rear_to_com(pose,1.,.5,.1,0.,c)
    np.testing.assert_allclose(x[:2],[1.,2.+c.lr]);assert x[4]==c.lr*.5
    p=sensor_pose(pose,dict(x=.13,y=0.,yaw=.015))
    np.testing.assert_allclose(p,[1.,2.13,np.pi/2+.015])


def test_freshness_and_timestamp_interpolation():
    assert fresh(1.,[.9,1.]);assert not fresh(1.,[1.01]);assert not fresh(1.,[.5])
    h=[(1.,np.array([0.,0.,3.13])),(1.1,np.array([1.,0.,-3.13]))]
    p=interpolate_pose(h,1.05);assert p[0]==pytest.approx(.5);assert abs(p[2]-np.pi)<.02
    with pytest.raises(ValueError):interpolate_pose(h,.9)
    with pytest.raises(ValueError):interpolate_pose(h,1.2)


def test_servo_calibration():
    c=dict(servo_min=.06,servo_max=.89,servo_offset=.463,servo_gain=-1.)
    assert servo_angle(.083,c)==pytest.approx(.38)
    assert servo_angle(.843,c)==pytest.approx(-.38)
    with pytest.raises(ValueError):servo_angle(float('nan'),c)


def test_map_unknown_and_rotated_origin(tmp_path):
    from PIL import Image
    im=np.full((20,20),255,np.uint8);im[8:12,8:12]=205
    Image.fromarray(im).save(tmp_path/'map.pgm')
    (tmp_path/'map.yaml').write_text('image: map.pgm\nresolution: 0.1\norigin: [1, 2, 1.5707963267948966]\nfree_thresh: 0.196\nnegate: 0\n')
    f=MapField(tmp_path/'map.yaml')
    assert f.clearance(np.array([[0.,3.]]))[0]<0 # unknown center
    assert f.clearance(np.array([[.5,2.5]]))[0]>0
    assert f.clearance(np.array([[100.,100.]]))[0]<=0


def test_actual_stack_contract_when_checkout_available():
    from pathlib import Path
    root=Path('/workspace/unicorn-racing-2027')
    if not root.exists():pytest.skip('reference checkout not present')
    c,cal=stack_profile(root)
    assert c.lf+c.lr==pytest.approx(.33);assert c.steer_max==pytest.approx(.38)
    assert c.speed_max==1.;assert cal['servo_offset']==.463
    assert c.body_width==pytest.approx(.30);assert c.body_front+c.body_rear==pytest.approx(.535)
    t,v=load_raceline(root/'maps/map_1127_1959/raceline/raceline.csv')
    assert t.length>10 and v>0


def test_map_intersection_exposes_returns_without_marking_occluded_space_free():
    from unicorn_adapter import ObservedMapField
    class Scan:
        obstacle_points=np.array([[1.,0.]])
        def clearance(self,p):return np.array([.3,0.,.8])
    class Map:
        def clearance(self,p):return np.array([.5,2.,.1])
    scan=Scan();field=ObservedMapField(scan,Map(),.02)
    assert field.obstacle_points is scan.obstacle_points
    np.testing.assert_allclose(field.clearance(np.zeros((3,2))),[.28,-.02,.1])
