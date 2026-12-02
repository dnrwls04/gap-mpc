"""The custom Gauss-Newton Hessian must preserve the original objective."""
from dataclasses import replace
import casadi as ca
import numpy as np
import pytest
from mpcc_controller import MPCC,Config
from test_mpcc import track

class ExpressionsOnly(MPCC):
    def create_solver(self,*args):return None

@pytest.mark.parametrize('local',[False,True])
@pytest.mark.parametrize('terminal',[False,True])
def test_cost_residual_identity_and_psd(local,terminal):
    c=replace(Config(),local_reference=local)
    ctl=ExpressionsOnly(track(),c);m=c.corridor_nodes
    x=ca.MX.sym('x',9);u=None if terminal else ca.MX.sym('u',3)
    p=ca.MX.sym('p',11+(4 if local else 2)*m)
    cost,h,res=ctl.stage_expressions(x,p,u,with_residuals=True)
    variables=x if terminal else ca.vertcat(u,x)
    jac=ca.jacobian(res,variables);H=2*jac.T@jac
    difference=cost-ca.dot(res,res)+(0 if terminal else 7*u[2])
    f=ca.Function('identity',[variables,p],[difference,H])
    rng=np.random.default_rng(3)
    for station in [0.,.15,1.,3.]:
        state=np.zeros(9);state[:2]=ctl.track.point(station)+[.1,-.1];state[2]=1.;state[3]=2.;state[7]=.4;state[8]=station
        params=np.r_[state,-.15,6.,np.full(m,-.6),np.full(m,.6)]
        if local:params=np.r_[params,np.linspace(-.2,.2,m),np.linspace(.2,.4,m)]
        v=state if terminal else np.r_[rng.normal(size=3),state]
        error,matrix=f(v,params);matrix=np.asarray(matrix)
        assert abs(float(error))<1e-10
        np.testing.assert_allclose(matrix,matrix.T,atol=1e-12)
        assert np.linalg.eigvalsh(matrix).min()>-1e-8
