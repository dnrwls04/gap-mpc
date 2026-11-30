"""Fail closed on undefined sensor distances and nonlinear residuals."""
import unittest
import numpy as np
from mpcc_controller import MPCC, Track


class ValidationOnly(MPCC):
    def create_solver(self, nlp, opts):
        return None


class Field:
    def __init__(self, value=10., initial_only=False):
        self.value = value
        self.initial_only = initial_only

    def clearance(self, points):
        points = np.asarray(points)
        if self.initial_only:
            return np.where(np.abs(points[..., 1]) < 1e-12, self.value, 10.)
        return np.full(points.shape[:-1], self.value)


class NonfiniteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        angles = np.linspace(0, 2*np.pi, 150, endpoint=False)
        cls.controller = ValidationOnly(Track(np.c_[7*np.cos(angles), 4*np.sin(angles)], 1.25))

    def setUp(self):
        self.x = np.array([7., 0., np.pi/2, 1., 0., 0., 0., 0., 0.])

    def test_initial_distance_must_be_finite(self):
        for checker in (self.controller.validate, self.controller.validate_scalar):
            for value in (np.nan, np.inf, -np.inf):
                with self.subTest(checker=checker.__name__, value=value):
                    ok, trace, _ = checker(self.x, np.zeros((1, 3)), Field(value, True))
                    self.assertFalse(ok)
                    self.assertEqual(len(trace), 1)

    def test_later_distance_must_be_finite(self):
        class InvalidAhead:
            def clearance(self, points):
                return np.where(np.asarray(points)[..., 1] > .005, np.nan, 10.)
        for checker in (self.controller.validate, self.controller.validate_scalar):
            self.assertFalse(checker(self.x, np.zeros((1, 3)), InvalidAhead())[0])

    def test_nonfinite_residual_rejects_solver_success(self):
        ctl = self.controller
        class Solver:
            def __call__(self, **kwargs):
                return {'x': kwargs['x0']}
            def stats(self):
                return {'success': True, 'return_status': 'success'}
        original_constraint, original_solver = ctl.constraint, ctl.solver
        try:
            ctl.solver = Solver()
            ctl.constraint = lambda w, p: np.full(len(ctl.lbg), np.nan)
            result = ctl.plan(self.x, Field())
            self.assertEqual(result['failure'], 'nonfinite solver result')
            self.assertNotEqual(result['status'], 'optimized')
        finally:
            ctl.constraint, ctl.solver = original_constraint, original_solver

    def test_finite_stationary_rollout_still_passes(self):
        self.x[3] = 0.
        for checker in (self.controller.validate, self.controller.validate_scalar):
            self.assertTrue(checker(self.x, np.zeros((1, 3)), Field())[0])


if __name__ == '__main__':
    unittest.main()
