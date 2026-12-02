"""Suboptimal acceptance never bypasses feasibility, rollout or deadline gates."""
from dataclasses import replace
import numpy as np
import pytest
from benchmark import World,ScanField,Track
from mpcc_controller import MPCC
from vehicle_profile import measured_config

class ExpressionsOnly(MPCC):
    def create_solver(self,*args):return None

@pytest.mark.parametrize('enabled,status,corruption,expected',[
    (False,'ACADOS_2',None,'brake_verified'),
    (True,'ACADOS_2',None,'feasible_verified'),
    (True,'ACADOS_4',None,'brake_verified'),
    (True,'ACADOS_7',None,'brake_verified'),
    (True,'ACADOS_2','infeasible','brake_verified'),
    (True,'ACADOS_2','nan','brake_verified'),
    (True,'ACADOS_2','rollout','brake_verified'),
    (True,'ACADOS_2','deadline','brake_verified'),
])
def test_feasible_iterate_gates(enabled,status,corruption,expected):
    w=World('tight',False)
    c=replace(measured_config(),accept_feasible_maxiter=enabled,accept_wall_time=0. if corruption=='deadline' else .5)
    ctl=ExpressionsOnly(Track(w.center[::6],w.width),c)
    x=np.zeros(9);x[:3]=w.start[:3];field=ScanField(x,*w.scan(x))
    class Solver:
        def __call__(self,**kw):
            z=kw['x0'].copy()
            if corruption=='nan':z[0]=np.nan
            if corruption=='infeasible':z[3]=2.
            return {'x':z}
        def stats(self):return dict(success=False,return_status=status)
    ctl.solver=Solver()
    if corruption=='rollout':
        original=ctl.validate;calls=[]
        def reject_once(*args):
            calls.append(1);valid,trace,clear=original(*args)
            return (False if len(calls)==1 else valid),trace,clear
        ctl.validate=reject_once
    result=ctl.plan(x,field)
    assert result['status']==expected,result
    if expected=='feasible_verified':
        assert ctl.previous is not None and ctl.backup is not None
        assert ctl.validate(x,result['controls'],field)[0]
        assert ctl.retry_seed is None
    else:assert ctl.previous is None and ctl.backup is None
