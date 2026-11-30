"""Offline, bounded lateral racing-line optimization in centerline coordinates.

Minimizes a discrete curvature-energy approximation, not lap time. The result
is a soft reference; scan corridors and vehicle constraints remain authoritative.
"""
import numpy as np
from scipy.optimize import least_squares


class GlobalReference:
    def __init__(self, track, body_radius, margin, nodes=100):
        bound = track.width - body_radius - margin - .05
        if bound <= 0:
            raise ValueError('track too narrow for global reference')
        self.s = np.linspace(0., track.length, nodes, endpoint=False)
        self.length = track.length
        center, normal = track.point(self.s), track.normal(self.s)

        def residual(offset):
            points = center + normal * offset[:, None]
            edge = np.roll(points, -1, axis=0) - points
            length = np.linalg.norm(edge, axis=1)
            tangent = edge / np.maximum(length[:, None], 1e-8)
            ds = .5 * (length + np.roll(length, 1))
            curvature = (tangent - np.roll(tangent, 1, axis=0)) / np.sqrt(ds[:, None])
            # Small regularization avoids gratuitous lateral displacement.
            return np.r_[curvature.ravel(), .01 * offset]

        zero = np.zeros(nodes)
        solution = least_squares(residual, zero, bounds=(-bound, bound),
                                 max_nfev=100, ftol=1e-7, xtol=1e-7, gtol=1e-7)
        self.initial_cost = float(np.sum(residual(zero)**2))
        self.final_cost = float(np.sum(residual(solution.x)**2))
        if (not solution.success or not np.isfinite(solution.x).all()
                or self.final_cost > self.initial_cost + 1e-9):
            raise RuntimeError('global reference optimization failed')
        self.offsets = solution.x

    def lateral(self, progress):
        # Periodic linear interpolation cannot overshoot the lateral bounds.
        return np.interp(np.asarray(progress) % self.length,
                         np.r_[self.s, self.length], np.r_[self.offsets, self.offsets[0]])
