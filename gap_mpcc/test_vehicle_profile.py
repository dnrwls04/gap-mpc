import unittest
import math
from vehicle_profile import measured_config,MEASUREMENTS

class VehicleProfileTests(unittest.TestCase):
    def test_geometry(self):
        c=measured_config()
        self.assertAlmostEqual(c.lf+c.lr,.321)
        self.assertAlmostEqual(c.body_front+c.body_rear,.510)
        self.assertEqual(c.body_width,.268)
        self.assertAlmostEqual(c.lf/c.lr,1.786/1.782)
        self.assertGreaterEqual(c.body_radius,math.hypot(max(c.body_front,c.body_rear),c.body_width/2))
    def test_actuator_limit(self):
        c=measured_config()
        for angle in [-c.steer_max,c.steer_max]:
            servo=.6392-2.6407*angle
            self.assertGreaterEqual(servo,.236-1e-12)
            self.assertLessEqual(servo,.958+1e-12)
        self.assertLess(c.speed_max,MEASUREMENTS['measured_speed_max_mps'])
        self.assertLess(c.accel_max,7.5)
        self.assertEqual(c.footprint,'box')
