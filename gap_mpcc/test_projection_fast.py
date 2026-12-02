import numpy as np
import pytest
from benchmark import World
from mpcc_controller import Track


@pytest.mark.parametrize('name',['oval','tight','winding'])
def test_fast_projection_matches_full_search(name):
    world=World(name,False);t=Track(world.center[::6],world.width)
    rng=np.random.default_rng(32)
    prior=rng.uniform(-2*t.length,2*t.length,(16,28))
    points=t.point(prior)+rng.normal(size=(16,28,2))*.8
    np.testing.assert_array_equal(t.project(points,prior),t.project_reference(points,prior))
    # Remote global nearest neighbor must not jump to another progress branch.
    points=t.point(prior+t.length/2)
    np.testing.assert_array_equal(t.project(points,prior),t.project_reference(points,prior))
    # Exact sample midpoints exercise deterministic tie handling.
    points=.5*(t.xy[:30]+t.xy[1:31]);prior=t.samples[:30]
    np.testing.assert_array_equal(t.project(points,prior),t.project_reference(points,prior))
    assert t.project(t.xy[3],0.) == t.project_reference(t.xy[3],0.)
