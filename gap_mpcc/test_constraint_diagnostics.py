import numpy as np
from types import SimpleNamespace
from constraint_diagnostics import summarize

def test_grouping_and_stage_indices():
    n=3;g=np.zeros(9+14*n+5+4);w=np.zeros(9*(n+1)+3*n)
    ctl=SimpleNamespace(cfg=SimpleNamespace(steps=n),constraint=lambda w,p:g,
       lbg=np.zeros(len(g)),ubg=np.zeros(len(g)),lbx=np.full(len(w),-1.),ubx=np.ones(len(w)))
    g[9+14*2]=-.2
    g[14+14*1+3]=.3
    g[-1]=.4
    w[9*2+6]=1.5
    r=summarize(ctl,w,None)
    assert r['corridor_lower']=={'maximum':.2,'stage':2}
    assert r['dynamics_vx']==.3
    assert r['bound_steering']['maximum']==.5
    assert r['bound_steering']['stage']==2
    assert r['terminal_stop']==.4
