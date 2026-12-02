"""Rejected acados iterates may initialize a later solve, never drive directly."""
import numpy as np
from benchmark import World,ScanField,Track
from acados_controller import AcadosMPCC
from vehicle_profile import measured_config


def test_stationary_retry_is_parameter_scoped_and_still_requires_success():
    w=World('tight',False);c=measured_config()
    ctl=AcadosMPCC(Track(w.center[::6],w.width),c)
    x=np.zeros(9);x[:3]=w.start[:3];f=ScanField(x,*w.scan(x))
    original=ctl.solver
    class IterationLimit:
        def __call__(self,**kw):
            # A stationary feasible seed, with success deliberately withheld.
            return {'x':kw['x0']}
        def stats(self):return dict(success=False,return_status='ACADOS_2')
    ctl.solver=IterationLimit()
    a=ctl.plan(x,f)
    assert a['status']=='brake_verified' and ctl.retry_seed is not None
    ctl.plan(x,f)
    assert ctl.last_seed=='stationary_retry'
    # Numerical drift at rest may reuse the seed, re-anchored to current state.
    tiny=x.copy();tiny[0]+=2e-5
    ctl.plan(tiny,f)
    assert ctl.last_seed=='stationary_retry'
    # Larger state changes invalidate the cached candidate.
    y=x.copy();y[0]+=.001
    ctl.plan(y,f)
    assert ctl.last_seed=='standard'
    ctl.solver=original
    result=ctl.plan(x,f)
    assert result['status']=='optimized'
    assert ctl.validate(x,result['controls'],f)[0]
