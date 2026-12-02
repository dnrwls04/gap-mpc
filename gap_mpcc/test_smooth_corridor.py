import casadi as ca
import numpy as np
import pytest
from smooth_corridor import envelopes

@pytest.mark.parametrize('eps',[.005,.015,.05])
def test_envelopes_never_expand_the_original_corridor(eps):
    n=15;spacing=.15;rng=np.random.default_rng(4);grid=np.arange(n)*spacing
    low,high=envelopes(n,spacing,eps)
    points=np.unique(np.r_[np.linspace(0,grid[-1],1001),grid,grid[1:-1]-eps,grid[1:-1]+eps])
    for _ in range(8):
        values=rng.uniform(-1,1,n)
        linear=np.interp(points,grid,values)
        a=np.asarray(low.map(len(points))(points,values)).ravel()
        b=np.asarray(high.map(len(points))(points,values)).ravel()
        assert np.all(a>=linear-1e-11)
        assert np.all(b<=linear+1e-11)
    # A straight corridor requires no shrinkage.
    values=.3+.2*grid
    np.testing.assert_allclose(np.asarray(low.map(len(points))(points,values)).ravel(),.3+.2*points,atol=1e-12)


def test_envelope_has_continuous_first_and_second_derivatives():
    n=7;step=.15;eps=.015
    low,_=envelopes(n,step,eps);s=ca.MX.sym('s');v=ca.MX.sym('v',n)
    y=low(s,v);d=ca.jacobian(y,s);dd=ca.jacobian(d,s)
    f=ca.Function('derivatives',[s,v],[ca.vertcat(y,d,dd)])
    values=np.array([0,.1,-.1,.2,0,.1,0])
    for knot in np.arange(1,n-1)*step:
        for boundary in [knot-eps,knot,knot+eps]:
            np.testing.assert_allclose(np.asarray(f(boundary-1e-9,values)),np.asarray(f(boundary+1e-9,values)),atol=1e-4,rtol=0)

@pytest.mark.parametrize('eps',[-.01,0,.075,np.nan])
def test_invalid_radius(eps):
    with pytest.raises(ValueError):envelopes(10,.15,eps)
