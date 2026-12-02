from dataclasses import replace
import numpy as np
import pytest
from benchmark import World,ScanField
from mpcc_controller import Track,Config
from vehicle_profile import measured_config
from local_reference import plan_reference,plan_reference_scalar
from global_reference import GlobalReference
from test_local_reference import Straight,Field


def compare(track,field,state,cfg,reference=None):
    a={};b={};results=[]
    for fn,d in [(plan_reference_scalar,a),(plan_reference,b)]:
        try:results.append(fn(track,field,state,cfg,reference,d).states)
        except ValueError as e:results.append(str(e))
    if isinstance(results[0],str):assert results[0]==results[1]
    else:np.testing.assert_allclose(results[0],results[1],rtol=0,atol=2e-13)
    assert a['outcome']==b['outcome'] and a['selected_length_m']==b['selected_length_m']
    assert len(a['layers'])==len(b['layers'])
    for x,y in zip(a['layers'],b['layers']):
        assert x.keys()==y.keys()
        for k in x:
            if x[k] is None:assert y[k] is None
            else:np.testing.assert_allclose(x[k],y[k],rtol=0,atol=2e-12,err_msg=k)


@pytest.mark.parametrize('name',['oval','tight','winding'])
@pytest.mark.parametrize('obstacles',[False,True])
def test_real_scans_preserve_reference_and_rejection_feedback(name,obstacles):
    w=World(name,obstacles);t=Track(w.center[::6],w.width);c=measured_config()
    reference=GlobalReference(t,c.body_radius,c.margin)
    for shift,steer in [(0.,0.),(.12,c.steer_max)]:
        x=np.zeros(9);x[:3]=w.start[:3];x[:2]+=shift*t.normal(0);x[6]=steer
        compare(t,ScanField(x,*w.scan(x)),x,c,reference)


@pytest.mark.parametrize('kind',['free','unknown','nan','wall'])
@pytest.mark.parametrize('box',[False,True])
def test_blind_nonfinite_blocked_and_circle_paths(kind,box):
    class TestField:
        def clearance(self,p):
            shape=np.asarray(p).shape[:-1]
            if kind=='wall':return 1.3-np.asarray(p)[...,0]
            return np.full(shape,dict(free=10.,unknown=0.,nan=np.nan)[kind])
    c=measured_config() if box else Config()
    compare(Straight(),TestField(),np.zeros(9),c)
