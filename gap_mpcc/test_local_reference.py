import numpy as np
import pytest
from local_reference import plan_reference
from mpcc_controller import Config

class Straight:
    width=1.25
    def project(self,p,previous):return np.asarray(p)[...,0]
    def point(self,s):return np.stack([s,np.zeros_like(s)],axis=-1)
    def normal(self,s):return np.broadcast_to([0.,1.],np.asarray(s).shape+(2,))
class Field:
    def clearance(self,p):return np.full(np.asarray(p).shape[:-1],10.)

def test_free_reference_starts_at_vehicle_and_makes_progress():
    x=np.zeros(9);c=Config()
    ref=plan_reference(Straight(),Field(),x,c)
    np.testing.assert_array_equal(ref.states[0],x)
    assert ref.progress[-1]>3.9
    assert np.all(np.diff(ref.progress)>0)
    assert np.max(abs(ref.states[:,6]))<=c.steer_max
    np.testing.assert_allclose(ref.lateral([0.,1.,2.]),0.,atol=1e-10)

def test_unknown_space_is_not_a_reference():
    class Unknown:
        def clearance(self,p):return np.zeros(np.asarray(p).shape[:-1])
    with pytest.raises(ValueError,match='no reachable'):
        plan_reference(Straight(),Unknown(),np.zeros(9),Config())

def test_blocked_future_returns_only_observed_prefix():
    class Wall:
        def clearance(self,p):return 1.3-np.asarray(p)[...,0]
    ref=plan_reference(Straight(),Wall(),np.zeros(9),Config())
    assert .3<ref.progress[-1]<1.

def test_feedback_explains_rejection_without_changing_search():
    class Wall:
        def clearance(self,p):return .6-np.asarray(p)[...,0]
    d={}
    with pytest.raises(ValueError,match='no reachable'):
        plan_reference(Straight(),Wall(),np.zeros(9),Config(),diagnostics=d)
    assert d['outcome']=='too_short'
    assert d['selected_length_m']<.3
    last=d['layers'][-1]
    assert last['scan_rejected']==last['attempted']
    assert last['track_rejected']==0
    assert last['best_min_scan_clearance']<d['required_scan_clearance']


def test_feedback_does_not_change_reference():
    x=np.zeros(9)
    a=plan_reference(Straight(),Field(),x,Config())
    d={};b=plan_reference(Straight(),Field(),x,Config(),diagnostics=d)
    np.testing.assert_array_equal(a.states,b.states)
    assert d['outcome']=='reference_found'
