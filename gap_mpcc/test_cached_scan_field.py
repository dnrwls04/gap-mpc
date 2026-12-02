import numpy as np
import pytest
from benchmark import BaseScanField
from cached_scan_field import ScanField,_geometry

class Original(BaseScanField):
    resolution=.03


@pytest.mark.parametrize('fov',[2*np.pi,1.5*np.pi,np.pi])
@pytest.mark.parametrize('range_max',[2.,8.,25.])
def test_distance_grid_and_queries_exactly_match_original(fov,range_max):
    rng=np.random.default_rng(3);a=np.linspace(-fov/2,fov/2,720,endpoint=False)
    state=np.array([1.,-.3,.7])
    for iteration in range(2):
        r=rng.uniform(.1,range_max,720);r[::11]=np.inf;r[::13]=np.nan;r[::17]=0.;r[::19]=-np.inf
        old=Original(state,a,r,range_max);new=ScanField(state,a,r,range_max)
        np.testing.assert_array_equal(old.distance,new.distance)
        points=rng.uniform(-range_max,range_max,(4,28,2))
        np.testing.assert_array_equal(old.clearance(points),new.clearance(points))


def test_changed_ranges_do_not_reuse_old_free_space():
    a=np.linspace(-np.pi,np.pi,720,endpoint=False);x=np.zeros(3)
    first=ScanField(x,a,np.full(720,np.inf),2.)
    second=ScanField(x,a,np.full(720,np.nan),2.)
    assert first.clearance([[.5,0.]])[0]>0
    assert second.clearance([[.5,0.]])[0]<0
    assert first.clearance([[.5,0.]])[0]>0
    assert not first.axis.flags.writeable


def test_missing_sector_and_resolution_change():
    a=np.linspace(-np.pi,np.pi,720,endpoint=False);a=a[np.abs(a)>.3]
    for res in [.03,.06]:
        class A(Original):resolution=res
        class B(ScanField):resolution=res
        r=np.full(len(a),2.)
        np.testing.assert_array_equal(A(np.zeros(3),a,r,2.).distance,B(np.zeros(3),a,r,2.).distance)
    assert _geometry.cache_info().currsize<=4


def test_prepare_only_caches_geometry_not_free_space():
    _geometry.cache_clear()
    a=np.linspace(-np.pi,np.pi,720,endpoint=False)
    ScanField.prepare(a,2.)
    assert _geometry.cache_info().misses==1
    field=ScanField(np.zeros(3),a,np.full(720,np.nan),2.)
    assert _geometry.cache_info().hits==1
    assert field.clearance([[.5,0.]])[0]<0
    with pytest.raises(ValueError):ScanField.prepare(a[::-1],2.)
