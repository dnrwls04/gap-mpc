"""Regression for the measured vehicle's original ACADOS_4 cold start."""
import numpy as np
from benchmark import World,Track,ScanField
from vehicle_profile import measured_config
from acados_controller import AcadosMPCC


def test_measured_obstacle_start_has_verified_forward_plan():
    world=World('tight',True)
    ctl=AcadosMPCC(Track(world.center[::6],world.width),measured_config())
    x=np.zeros(9);x[:3]=world.start[:3]
    field=ScanField(x,*world.scan(x))
    result=ctl.plan(x,field)
    assert result['status']=='optimized',result.get('failure')
    assert ctl.last_violation<=.002
    assert np.max(result['trajectory'][:,3])>.01
    assert ctl.validate(x,result['controls'],field)[0]
