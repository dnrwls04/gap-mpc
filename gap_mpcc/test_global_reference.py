import unittest
from dataclasses import replace
import numpy as np
from mpcc_controller import Config, Track, make_corridor
from global_reference import GlobalReference
from test_nonfinite import ValidationOnly, Field


class ReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        a=np.linspace(0,2*np.pi,150,endpoint=False)
        cls.track=Track(np.c_[7*np.cos(a),4*np.sin(a)],1.25)
        cls.ctl=ValidationOnly(cls.track)

    def test_cost_bounds_and_periodicity(self):
        ref=self.ctl.global_reference
        self.assertLess(ref.final_cost,ref.initial_cost)
        s=np.linspace(-self.track.length,3*self.track.length,3000)
        np.testing.assert_allclose(ref.lateral(s),ref.lateral(s+self.track.length),atol=1e-12)
        self.assertLessEqual(np.max(np.abs(ref.lateral(s))),1.25-.32-.04-.05+1e-10)

    def test_symbolic_target_matches_offline_reference(self):
        for s in np.linspace(0,self.track.length,50):
            self.assertAlmostEqual(float(self.ctl.target(s)),float(self.ctl.global_reference.lateral(s)),delta=.003)

    def test_optional_centerline_mode(self):
        ctl=ValidationOnly(self.track,replace(Config(),global_reference=False))
        self.assertIsNone(ctl.global_reference)
        self.assertEqual(float(ctl.target(1.)),0.)

    def test_gap_cannot_exclude_initial_state(self):
        class Straight:
            width=1.25
            def point(self,s):return np.stack([s,np.zeros_like(s)],axis=-1)
            def normal(self,s):return np.tile([0.,1.],(len(s),1))
        class Split:
            def clearance(self,p):
                y=p[...,1]
                return np.where((y<-.1)|(y>.3),10.,0.)
        grid,lo,hi=make_corridor(Straight(),Split(),0.,.5,Config())
        self.assertLessEqual(lo[1],.5)
        self.assertGreaterEqual(hi[1],.5)
        self.assertTrue(np.all(lo>.3))
        with self.assertRaisesRegex(ValueError,'corridor'):
            make_corridor(Straight(),Split(),0.,0.,Config())


if __name__=='__main__':unittest.main()
