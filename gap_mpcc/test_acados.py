import numpy as np
import casadi as ca
from test_mpcc import track, Field
from mpcc_controller import Config, MPCC
from acados_controller import AcadosMPCC


def test_acados_startup_and_new_parameters():
    t=track();ctl=AcadosMPCC(t);n=t.normal(0)
    x=np.array([*t.point(0),np.arctan2(-n[0],n[1]),0,0,0,0,0,0])
    r=ctl.plan(x,Field())
    assert r['status']=='optimized',r.get('failure')
    assert r['controls'][0,0]>0
    x=np.array(ctl.step(x,r['controls'][0])).ravel()
    r=ctl.plan(x,Field())
    assert r['status'] in ('optimized','reused_verified')
    assert ctl.solver.stats()['backend']=='acados'
    engine=ctl.solver.engine;n=ctl.cfg.steps
    xx=np.array([engine.get(k,'x') for k in range(n+1)])
    uu=np.array([engine.get(k,'u') for k in range(n)])
    p=engine.get_flat('p').reshape(n+1,-1)[0]
    assert np.isclose(engine.get_cost(),float(ctl.objective(np.r_[xx.ravel(),uu.ravel()],p)),atol=1e-8)


def test_generated_transition_and_cost_match_reference():
    t=track();ctl=AcadosMPCC(t);c=ctl.cfg
    rng=np.random.default_rng(14)
    for s in [0.,1.3,t.length+.1]:
        n=t.normal(s);x=np.array([*t.point(s),np.arctan2(-n[0],n[1]),1.2,.05,.2,.04,.3,s])
        u=np.array([.4,.1,1.2]);p=np.r_[x,s-.15,s+5,np.full(c.corridor_nodes,-.6),np.full(c.corridor_nodes,.7)]
        expected=np.array(ctl.step(x,u)).ravel()
        assert np.allclose(np.array(ctl.solver.transition(x,u)).ravel(),expected,atol=1e-10)
        # Compare total cost of an arbitrary (not necessarily feasible) trajectory.
        xx=np.tile(x,(c.steps+1,1));uu=np.tile(u,(c.steps,1))
        xx[:,:2]+=rng.normal(0,.01,xx[:,:2].shape)
        w=np.r_[xx.ravel(),uu.ravel()]
        total=sum(float(ctl.solver.stage_cost(xx[k],uu[k],p))*c.dt for k in range(c.steps))
        total+=float(ctl.solver.terminal_cost(xx[-1],p))*c.dt
        assert np.isclose(total,float(ctl.objective(w,p)),atol=1e-8)


def test_shared_refactor_preserves_original_ipopt_problem():
    import importlib.util
    from pathlib import Path
    spec=importlib.util.spec_from_file_location('original_mpcc',Path(__file__).parent/'baseline_source'/'mpcc_controller.py')
    original=importlib.util.module_from_spec(spec)
    import sys
    sys.modules[spec.name]=original;spec.loader.exec_module(original)
    t=track();old=original.MPCC(t);new=MPCC(t,Config(global_reference=False));c=new.cfg
    rng=np.random.default_rng(2)
    xx=np.tile(np.array([7.,0.,np.pi/2,1.,.01,.2,.04,.1,0.]),(c.steps+1,1))
    xx+=rng.normal(0,.01,xx.shape);uu=rng.normal(0,.1,(c.steps,3))
    w=np.r_[xx.ravel(),uu.ravel()]
    p=np.r_[xx[0],-.15,5.,np.full(c.corridor_nodes,-.6),np.full(c.corridor_nodes,.7)]
    assert np.allclose(old.constraint(w,p),new.constraint(w,p),atol=1e-10)
    assert np.isclose(float(old.solver.get_function('nlp_f')(w,p)),float(new.objective(w,p)),atol=1e-9)
    assert np.array_equal(old.lbx,new.lbx) and np.array_equal(old.ubx,new.ubx)
    assert np.array_equal(old.lbg,new.lbg) and np.array_equal(old.ubg,new.ubg)
