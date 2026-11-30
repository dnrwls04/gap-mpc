import numpy as np
import pytest
from mpcc_controller import Config, Track, MPCC, dynamics, make_corridor


def track():
    t=np.linspace(0,2*np.pi,150,endpoint=False)
    return Track(np.c_[7*np.cos(t),4*np.sin(t)],1.25)


class Field:
    def __init__(self, obstacle=None): self.obstacle=obstacle
    def clearance(self,p):
        p=np.asarray(p)
        if self.obstacle is None: return np.full(p.shape[:-1],10.)
        return np.linalg.norm(p-np.asarray(self.obstacle)[:2],axis=-1)-self.obstacle[2]


def test_periodic_track():
    t=track()
    assert np.allclose(t.point(.2),t.point(t.length+.2))
    assert abs(t.project(t.point(.1),t.length-.1)-(t.length+.1))<.04


def test_rest_and_steering_symmetry():
    c=Config();x=np.zeros(9);u=np.zeros(3)
    assert np.isfinite(np.array(dynamics(x,u,c))).all()
    x[3]=2.;x[6]=.1
    left=np.array(dynamics(x,u,c)).ravel()
    x[6]=-.1
    right=np.array(dynamics(x,u,c)).ravel()
    assert left[5]>0 and np.isclose(left[5],-right[5])


def test_gap_avoids_center_obstacle():
    t=track();s=2.;f=Field((*t.point(s),.25));c=Config()
    grid,lo,hi=make_corridor(t,f,0,0,c)
    j=np.argmin(abs(grid-s))
    assert lo[j]>0 or hi[j]<0
    center=t.point(grid[j])+t.normal(grid[j])*(lo[j]+hi[j])/2
    assert f.clearance(center)>c.body_radius+c.margin


def test_no_gap_on_unknown_scan():
    class Unknown:
        def clearance(self,p): return np.zeros(np.asarray(p).shape[:-1])
    with pytest.raises(ValueError,match='corridor'):
        make_corridor(track(),Unknown(),0,0,Config())


def test_free_track_accelerates_and_failure_brakes():
    t=track();c=Config();ctl=MPCC(t,c)
    p=t.point(0);n=t.normal(0)
    x=np.array([*p,np.arctan2(-n[0],n[1]),0,0,0,0,0,0])
    result=ctl.plan(x,Field())
    assert result['status']=='optimized',result
    assert result['controls'][0,0]>0
    class FailedSolver:
        def __call__(self,**kwargs): raise RuntimeError('injected failure')
    ctl.solver=FailedSolver()
    ctl.backup=None
    result=ctl.plan(x,Field())
    assert result['status']=='brake_verified'
    assert result['controls'][0,0]<=0


def test_collision_rollout_is_rejected():
    t=track();ctl=MPCC(t);n=t.normal(0)
    x=np.array([*t.point(0),np.arctan2(-n[0],n[1]),1.,0,0,0,0,0])
    obstacle=x[:2]+.5*np.array([np.cos(x[2]),np.sin(x[2])])
    valid,_,_=ctl.validate(x,np.zeros((20,3)),Field((*obstacle,.2)))
    assert not valid


def test_deadline_rejects_even_successful_optimization():
    from dataclasses import replace
    t=track();ctl=MPCC(t,replace(Config(),accept_wall_time=0.));n=t.normal(0)
    x=np.array([*t.point(0),np.arctan2(-n[0],n[1]),0,0,0,0,0,0])
    result=ctl.plan(x,Field())
    assert result['status']=='brake_verified'
    assert result['failure']=='deadline rejected'


def test_unobserved_space_cannot_be_labelled_verified():
    class Unknown:
        def clearance(self,p):return np.zeros(np.asarray(p).shape[:-1])
    t=track();ctl=MPCC(t);n=t.normal(0)
    x=np.array([*t.point(0),np.arctan2(-n[0],n[1]),0,0,0,0,0,0])
    ctl.backup=np.zeros((3,3))
    result=ctl.plan(x,Unknown())
    assert ctl.backup is None
    assert result['status']=='brake_unverified'


def test_initial_clearance_is_part_of_validation():
    t=track();ctl=MPCC(t)
    x=np.array([7,0,np.pi/2,1,0,0,0,0,0.])
    valid,_,minimum=ctl.validate(x,np.array([ctl.braking_controls(x)]),Field((7,-.359,0)))
    assert not valid and minimum<ctl.cfg.margin


def test_stop_requires_lateral_motion_to_decay():
    t=track();ctl=MPCC(t)
    x=np.array([7,0,np.pi/2,.01,.5,0,0,1.2,0.])
    valid,trace,_=ctl.validate(x,np.empty((0,3)),Field())
    assert not valid or (abs(trace[-1,4])<.02 and abs(trace[-1,5])<.05)


def test_time_step_must_match_validation_substeps():
    from dataclasses import replace
    with pytest.raises(ValueError,match='multiple'):
        MPCC(track(),replace(Config(),dt=.015))


def test_solver_failure_revalidates_remaining_plan():
    t=track();ctl=MPCC(t);n=t.normal(0)
    x=np.array([*t.point(0),np.arctan2(-n[0],n[1]),0,0,0,0,0,0])
    first=ctl.plan(x,Field());assert first['status']=='optimized'
    x=np.array(ctl.step(x,first['controls'][0])).ravel()
    class FailedSolver:
        def __call__(self,**kwargs):raise RuntimeError('injected')
    ctl.solver=FailedSolver()
    result=ctl.plan(x,Field())
    assert result['status']=='reused_verified'
    assert np.allclose(result['controls'],first['controls'][1:])


def test_backup_must_respect_current_actuator_state():
    t=track();ctl=MPCC(t)
    x=np.array([7,0,np.pi/2,0,0,0,.39,0,0.])
    ctl.backup=np.array([[0,.2,0.]])
    class FailedSolver:
        def __call__(self,**kwargs):raise RuntimeError('injected')
    ctl.solver=FailedSolver()
    result=ctl.plan(x,Field())
    assert result['status']=='brake_verified'
    assert np.max(np.abs(result['trajectory'][:,6]))<=ctl.cfg.steer_max
