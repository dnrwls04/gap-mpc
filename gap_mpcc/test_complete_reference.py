from dataclasses import replace
import numpy as np
import pytest
from scenario_sweep import CorridorWorld,straight_track
from cached_scan_field import ScanField
from complete_reference import CompletePlanner,plan_complete
from vehicle_profile import measured_config
import footprint


def setup(offset=0.):
    c=replace(measured_config(),local_reference=True,global_reference=False,complete_bypass=True)
    world=CorridorWorld(2.1,2.5,offset);track=straight_track(2.1);x=np.zeros(9)
    return c,world,track,x,ScanField(x,*world.scan(x))


def test_complete_proposal_merges_but_only_observed_prefix_is_exposed():
    c,w,t,x,f=setup();d={};r=plan_complete(t,f,x,c,diagnostics=d)
    assert abs(r.proposal_states[-1,1])<1e-6
    assert abs(r.proposal_states[-1,2])<.01
    assert r.proposal_states[-1,0]>w.obstacle[0]+w.obstacle[2]+c.body_radius
    assert np.max(abs(r.proposal_states[:,6]))<=c.steer_max
    assert np.min(footprint.clearance(r.states,f,c))>=c.margin+.04
    assert not r.complete_observed and r.progress[-1]<r.proposal_states[-1,8]
    assert d['unobserved_suffix'] and np.max(abs(r.offsets))>.4
    # Ground truth is only a test oracle, never a planning input.
    assert np.min(footprint.clearance(r.proposal_states,w,c))>c.margin


def test_cached_route_is_rechecked_and_new_blockage_or_nan_is_not_free():
    c,w,t,x,f=setup();planner=CompletePlanner();planner.plan(t,f,x,c)
    d={};planner.plan(t,f,x,c,diagnostics=d);assert d['cached']
    class Blocked:
        obstacle_points=f.obstacle_points
        def clearance(self,p):return np.zeros(np.asarray(p).shape[:-1])
    with pytest.raises(ValueError):planner.plan(t,Blocked(),x,c)
    class Nonfinite:
        obstacle_points=f.obstacle_points
        def clearance(self,p):return np.full(np.asarray(p).shape[:-1],np.nan)
    with pytest.raises(ValueError):planner.plan(t,Nonfinite(),x,c)


def test_unknown_field_without_observed_returns_does_not_create_route():
    c,w,t,x,f=setup()
    class Unknown:
        def clearance(self,p):return np.zeros(np.asarray(p).shape[:-1])
    with pytest.raises(ValueError):plan_complete(t,Unknown(),x,c)


def test_scan_returns_exclude_no_return_and_nonfinite_ranges():
    a=np.linspace(-np.pi,np.pi,16,endpoint=False);r=np.full(16,np.inf);r[:4]=[2.,0.,np.nan,8.]
    f=ScanField(np.zeros(9),a,r,8.)
    assert f.obstacle_points.shape==(1,2)
    np.testing.assert_allclose(np.linalg.norm(f.obstacle_points,axis=1),[2.])


def test_driving_fallback_is_disabled_when_interior_obstacle_returns_appear():
    c,w,t,x,obstacle_field=setup()
    empty=CorridorWorld(2.1,None);clear=ScanField(x,*empty.scan(x))
    assert not CompletePlanner.interior_returns(t,clear)
    assert CompletePlanner.interior_returns(t,obstacle_field)
    planner=CompletePlanner();planner.driving_fallback=True;d={}
    planner.plan(t,clear,x,c,diagnostics=d)
    assert d['planner']=='observed_driving_fallback'
    d={};planner.plan(t,obstacle_field,x,c,diagnostics=d)
    assert d['planner']=='complete_bypass'


@pytest.mark.parametrize('offset,side',[(.3,'right'),(-.3,'left')])
def test_visible_gap_guides_route_toward_wider_side(offset,side):
    c,w,t,x,f=setup(offset);d={}
    ref=plan_complete(t,f,x,c,diagnostics=d)
    assert d['visible_side_gaps'][0]['side']==side
    assert d['selected_gap_side']==side
    assert np.min(footprint.clearance(ref.proposal_states,w,c))>c.margin
    assert np.min(footprint.clearance(ref.states,f,c))>=c.margin+.04


def test_66cm_passage_does_not_require_extra_12cm_observed_reserve():
    c,w,t,x,f=setup()
    w=CorridorWorld(1.8,4.);t=straight_track(1.8)
    # Vehicle is aligned within the actual 66cm side passage. Raster/disc
    # corrections leave less than 12cm measured clearance despite a valid box.
    x[0]=x[8]=3.85;x[1]=.57
    f=ScanField(x,*w.scan(x));d={}
    ref=plan_complete(t,f,x,c,diagnostics=d)
    assert c.margin+.04<=footprint.clearance(x,f,c)<c.margin+.08
    assert ref.progress[-1]>4.3
    assert np.min(footprint.clearance(ref.states,f,c))>=c.margin+.04
    assert np.min(footprint.clearance(ref.proposal_states,w,c))>c.margin


def test_failed_reference_records_timing_and_rejects_initial_pose_once():
    c,w,t,x,f=setup()
    class Blocked:
        obstacle_points=f.obstacle_points
        def clearance(self,p):return np.zeros(np.asarray(p).shape[:-1])
    d={}
    with pytest.raises(ValueError):CompletePlanner().plan(t,Blocked(),x,c,diagnostics=d)
    assert d['outcome']=='initial_clearance_rejected'
    assert d['attempted']==0 and d['reference_ms']>=0
