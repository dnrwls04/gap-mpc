import unittest
from dataclasses import replace
import numpy as np
from mpcc_controller import Config
from footprint import clearance, world_points

class FootprintTests(unittest.TestCase):
    def setUp(self):
        self.cfg=replace(Config(),footprint='box',body_front=.25,body_rear=.2,body_width=.25)
        self.x=np.zeros(9)
    def test_orientation(self):
        class Walls:
            def clearance(self,p):return .22-np.abs(p[...,1])
        self.assertGreater(clearance(self.x,Walls(),self.cfg),self.cfg.margin)
        self.x[2]=np.pi/2
        self.assertLess(clearance(self.x,Walls(),self.cfg),self.cfg.margin)
    def test_interior_obstacle(self):
        class Obstacle:
            def clearance(self,p):return np.linalg.norm(p,axis=-1)-.01
        self.assertLess(clearance(self.x,Obstacle(),self.cfg),0.)
    def test_full_cover(self):
        points,radius=world_points(self.x,self.cfg)
        xx,yy=np.meshgrid(np.linspace(-.2,.25,61),np.linspace(-.125,.125,61))
        q=np.c_[xx.ravel(),yy.ravel()]
        self.assertLessEqual(np.linalg.norm(q[:,None]-points,axis=-1).min(axis=1).max(),radius+1e-12)
    def test_invalid_dimensions(self):
        with self.assertRaises(ValueError):world_points(self.x,replace(self.cfg,body_width=np.nan))
