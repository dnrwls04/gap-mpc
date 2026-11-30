"""Numerical equivalence and inter-sample rejection for the faster checker."""
from dataclasses import replace
import numpy as np
import pytest
from mpcc_controller import Config, MPCC, Track
from test_mpcc import Field, track


class ValidationOnly(MPCC):
    def create_solver(self, nlp, opts):
        return None


@pytest.fixture(scope='module')
def controller():
    return ValidationOnly(track())


def test_projection_batch_matches_local_scalar_search():
    # The close parallel branches must not cause a jump in unwrapped progress.
    t=Track([[0,0],[6,0],[6,.3],[0,.3],[-1,.15]],.8)
    previous=np.array([.1,t.length-.1,t.length+.1,2*t.length+.1,2.])
    points=t.point(previous)+np.array([0,.2])
    expected=np.array([t.project(p,s) for p,s in zip(points,previous)])
    np.testing.assert_array_equal(t.project(points,previous),expected)
    # Independent expected progress at exact sampled coordinates across laps.
    progress=np.array([1.,t.length+1.,2*t.length+1.])
    np.testing.assert_allclose(t.project(t.point(progress),progress),progress,atol=1e-13)


@pytest.mark.parametrize('dt',[.05,.1,.2])
def test_block_matches_fine_steps_including_stop_projection(dt):
    ctl=ValidationOnly(track(),replace(Config(),dt=dt))
    x=np.array([7.,0,np.pi/2,.01,.1,.1,.1,-2.,0.])
    u=np.array([-2.,.2,1.])
    expected=[];raw_v=[]
    for _ in range(round(dt/.01)):
        x=np.array(ctl.fine(x,u)).ravel();raw_v.append(x[3])
        if x[3]<0:x[3]=0;x[7]=0
        expected.append(x.copy())
    states,velocity=ctl.fine_block(np.array([7.,0,np.pi/2,.01,.1,.1,.1,-2.,0.]),u)
    np.testing.assert_allclose(np.array(states).T,expected,atol=1e-13,rtol=1e-13)
    np.testing.assert_allclose(np.array(velocity).ravel(),raw_v,atol=1e-13,rtol=1e-13)


def test_validation_equivalence_across_rollouts(controller):
    ctl=controller;rng=np.random.default_rng(813)
    for i in range(60):
        s=rng.uniform(-.2,ctl.track.length*2)
        n=ctl.track.normal(s);xy=ctl.track.point(s)
        x=np.array([*xy,np.arctan2(-n[0],n[1]),rng.uniform(0,3.1),
                    rng.uniform(-.1,.1),rng.uniform(-.2,.2),rng.uniform(-.4,.4),
                    rng.uniform(-3,2),s])
        controls=rng.uniform([-12,-1.5,0],[12,1.5,4],size=(i%21,3))
        f=Field() if i%2 else Field((*xy+rng.uniform(-1,1,2),.1))
        a=ctl.validate_scalar(x,controls,f);b=ctl.validate(x,controls,f)
        assert a[0]==b[0]
        np.testing.assert_allclose(a[1],b[1],rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(a[2],b[2],rtol=1e-12,atol=1e-12)


def test_collision_between_control_nodes_is_rejected(controller):
    # Tiny synthetic forbidden patch at t=.05s: testing only dt endpoints misses it.
    x=np.array([7.,0,np.pi/2,1.,0,0,0,0,0])
    class Patch:
        def clearance(self,p):
            p=np.asarray(p)
            return np.where(np.abs(p[...,1]-.05)<.004,0.,10.)
    result=controller.validate(x,np.zeros((1,3)),Patch())
    assert not result[0]
    assert len(result[1])==1
    assert result[2]==-controller.cfg.body_radius


@pytest.mark.parametrize('controls',[
    np.array([[0.,1.51,0.]]),np.array([[12.1,0.,0.]]),
    np.array([[0.,0.,-1.]]),np.array([[np.nan,0.,0.]]),
])
def test_invalid_controls_rejected(controller,controls):
    x=np.array([7.,0,np.pi/2,0.,0,0,0,0,0])
    ok,trace,clear=controller.validate(x,controls,Field())
    assert not ok and len(trace)==1 and clear==-np.inf


@pytest.mark.parametrize('acceleration,accepted',[(-2.,True),(-3.,False)])
def test_reverse_threshold_and_clearance_prefix(controller,acceleration,accepted):
    # First raw vx is -.019 or -.029. The latter rejects before its clearance query.
    x=np.array([7.,0,np.pi/2,.001,0,0,0,acceleration,0])
    class VaryingField:
        def clearance(self,p):
            return 10.-100*np.abs(np.asarray(p)[...,1])
    result=controller.validate(x,np.zeros((1,3)),VaryingField())
    reference=controller.validate_scalar(x,np.zeros((1,3)),VaryingField())
    assert result[0]==accepted
    np.testing.assert_allclose(result[1],reference[1],atol=1e-13)
    assert result[2]==reference[2]
    if accepted:
        assert result[1][-1,3]==0 and result[1][-1,7]==0
    else:
        assert len(result[1])==1 and result[2]==10.-controller.cfg.body_radius


def test_braking_clamps_velocity_and_finishes(controller):
    x=np.array([7.,0,np.pi/2,.001,0,0,0,-3.,0])
    ok,trace,_=controller.validate(x,np.empty((0,3)),Field())
    assert ok and len(trace)==2
    assert trace[-1,3]==0 and trace[-1,7]==0


def test_track_boundary_checked_between_control_nodes(controller):
    x=np.array([7.88,0,0.,1.,0,0,0,0,0])
    ok,trace,_=controller.validate(x,np.zeros((1,3)),Field())
    assert not ok and len(trace)==1
