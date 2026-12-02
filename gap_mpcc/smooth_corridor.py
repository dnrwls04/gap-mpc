"""C2 conservative envelopes of a uniform-grid piecewise-linear corridor."""
import casadi as ca
import numpy as np

def envelopes(nodes,spacing,epsilon):
    if not np.isfinite(epsilon) or not 0<epsilon<spacing/2:
        raise ValueError('smoothing radius must be between zero and half grid spacing')
    s=ca.MX.sym('s');v=ca.MX.sym('values',nodes)
    slopes=(v[1:]-v[:-1])/spacing;change=slopes[1:]-slopes[:-1]
    # Only one knot can be inside the smoothing radius. Reconstruct its two
    # adjacent line segments; floor selects an interval but the resulting
    # function and its first two derivatives agree at every selection boundary.
    linear=ca.interpolant('envelope_nodes','linear',[np.arange(nodes)*spacing],1)
    k=ca.fmin(nodes-2,ca.fmax(1,ca.floor(s/spacing+.5)))
    vk=linear(k*spacing,v)
    left=(vk-linear((k-1)*spacing,v))/spacing
    right=(linear((k+1)*spacing,v)-vk)/spacing
    z=s-k*spacing
    inside=(z+epsilon)**3*(3*epsilon-z)/(16*epsilon**3)
    hinge=ca.if_else(z<=-epsilon,0,ca.if_else(z>=epsilon,z,inside))
    base=vk+left*z+(right-left)*hinge
    lower=base+(3*epsilon/16)*ca.sum1(ca.fmax(-change,0))
    upper=base-(3*epsilon/16)*ca.sum1(ca.fmax(change,0))
    return ca.Function('smooth_lower',[s,v],[lower]),ca.Function('smooth_upper',[s,v],[upper])
