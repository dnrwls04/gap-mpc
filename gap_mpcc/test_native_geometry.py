import numpy as np
import pytest
from benchmark import World,ScanField
from mpcc_controller import Track
from vehicle_profile import measured_config
import footprint
from native_geometry import library


@pytest.mark.parametrize('name',['oval','tight','winding'])
def test_native_geometry_matches_python_on_laps_remote_branches_and_ties(name):
    if library() is None:pytest.skip('build native kernel to exercise accelerated path')
    w=World(name,True);t=Track(w.center[::6],w.width);c=measured_config()
    rng=np.random.default_rng(71)
    s=rng.uniform(-t.length,2*t.length,150)
    x=np.zeros((150,9));x[:,:2]=t.point(s)+rng.normal(size=(150,2))*.3
    n=t.normal(s);x[:,2]=np.arctan2(-n[:,0],n[:,1])+rng.normal(size=150)*.1;x[:,8]=s
    field=ScanField(w.start,*w.scan(w.start));points,radius=footprint.world_points(x,c)
    for previous in [s,s+t.length/2]:
        a,b=t.native_geometry.evaluate(points,previous,radius,field,t.project)
        ss=t.project(points,np.broadcast_to(previous[:,None],points.shape[:-1]))
        np.testing.assert_allclose(a,np.min(field.clearance(points),axis=-1)-radius,atol=1e-12,rtol=0)
        np.testing.assert_allclose(b,np.max(np.linalg.norm(points-t.point(ss),axis=-1),axis=-1)+radius,atol=2e-12,rtol=0)
    p=(.5*(t.xy[:30]+t.xy[1:31]))[:,None,:];previous=t.samples[:30]
    a,b=t.native_geometry.evaluate(p,previous,0.,field,t.project)
    ss=t.project(p,previous[:,None]);np.testing.assert_allclose(b,np.linalg.norm(p-t.point(ss),axis=-1)[:,0],atol=1e-12)


def test_native_primitives_and_guidance_match_python_fallback():
    if library() is None:pytest.skip('build native kernel to exercise accelerated path')
    from local_reference import plan_reference
    w=World('winding',True);t=Track(w.center[::6],w.width);c=measured_config()
    x=np.zeros(9);x[:3]=w.start[:3];f=ScanField(x,*w.scan(x))
    accelerated=plan_reference(t,f,x,c).states
    t.native_geometry=None
    baseline=plan_reference(t,f,x,c).states
    np.testing.assert_allclose(accelerated,baseline,atol=2e-13,rtol=0)
