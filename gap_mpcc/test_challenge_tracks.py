import numpy as np
import pytest
from challenge_tracks import ChallengeWorld
from cached_scan_field import ScanField,cropped_distance
from scipy.ndimage import distance_transform_edt


@pytest.mark.parametrize('name',['fast_oval','chicane','hairpin'])
def test_challenge_geometry_and_scan(name):
    w=ChallengeWorld(name);a,r,m=w.scan(w.start)
    assert len(a)==720 and np.isfinite(r).all() and np.all((r>0)&(r<=m))
    assert m==16 and w.clearance(w.start[:2][None])[0]==pytest.approx(w.width)
    assert len(w.gates)==24
    f=ScanField(w.start,a,r,m,extent_limit=13.)
    assert f.extent==13.


def test_cropped_distance_exact_for_sparse_and_full_free_regions():
    rng=np.random.default_rng(3)
    for density in [0.,.1,.5,1.]:
        free=rng.random((300,400))<density
        free[[0,-1]]=False;free[:,[0,-1]]=False
        np.testing.assert_array_equal(cropped_distance(free),distance_transform_edt(free))
    free=np.zeros((300,400),bool);free[90:120,50:350]=True
    np.testing.assert_array_equal(cropped_distance(free),distance_transform_edt(free))
