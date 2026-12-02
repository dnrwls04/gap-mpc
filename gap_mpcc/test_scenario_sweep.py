import numpy as np
from scenario_sweep import CorridorWorld, straight_track


def test_analytic_scan_hits_obstacle_and_walls():
    world=CorridorWorld(1.2,2.,.0)
    angles,ranges,_=world.scan(np.zeros(9))
    assert abs(ranges[np.argmin(abs(angles))]-1.76)<1e-10
    assert abs(ranges[np.argmin(abs(angles-np.pi/2))]-.6)<1e-10
    assert world.clearance(np.array([[2.,0.]]))[0]<0


def test_straight_reference_and_clear_control():
    track=straight_track(1.2)
    assert np.max(abs(track.point(np.linspace(0,8,30))[:,1]))<1e-6
    assert abs(track.width-.6)<1e-12
    world=CorridorWorld(1.2,None)
    _,ranges,_=world.scan(np.zeros(9))
    assert ranges[360]==8.
    assert np.allclose(world.clearance(np.array([[0.,0.],[3.,.2]])),[.6,.4])
