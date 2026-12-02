from dataclasses import replace
import numpy as np
from mpcc_controller import make_corridor
from vehicle_profile import measured_config
from scenario_sweep import straight_track

def test_corridor_uses_reference_heading_for_full_box_check(monkeypatch):
    import footprint
    c=replace(measured_config(),local_reference=True,complete_bypass=True)
    t=straight_track(2.1);seen=[]
    class Reference:
        progress=np.array([0.,4.])
        def heading(self,s):return np.full_like(s,.3)
        def lateral(self,s):return np.zeros_like(s)
    def capture(states,field,cfg):
        seen.append(states[...,2].copy())
        return np.ones(states.shape[:-1])
    monkeypatch.setattr(footprint,'clearance',capture)
    make_corridor(t,object(),0.,0.,c,Reference())
    np.testing.assert_allclose(seen[0],.3)
