"""Oriented rectangle covered by discs, including its interior.

Disc coverage avoids the unsafe four-corner-only obstacle test. Clearance must
be a conservative distance bound. Sampling adds conservatism, not exact polygon
collision detection. Dimensions include tires and the steering envelope.
"""
import numpy as np
from functools import lru_cache


@lru_cache(maxsize=32)
def cover(cfg):
    front = cfg.body_front if cfg.body_front is not None else cfg.body_radius
    rear = cfg.body_rear if cfg.body_rear is not None else cfg.body_radius
    width = cfg.body_width if cfg.body_width is not None else 2*cfg.body_radius
    if not np.isfinite([front,rear,width,cfg.body_sample_step]).all() or min(front,rear,width,cfg.body_sample_step)<=0:
        raise ValueError('positive finite footprint dimensions required')
    nx=max(1,int(np.ceil((front+rear)/cfg.body_sample_step)))
    ny=max(1,int(np.ceil(width/cfg.body_sample_step)))
    dx=(front+rear)/nx;dy=width/ny
    xx,yy=np.meshgrid(-rear+(np.arange(nx)+.5)*dx,-width/2+(np.arange(ny)+.5)*dy)
    points=np.c_[xx.ravel(),yy.ravel()]
    points.setflags(write=False)
    return points,.5*np.hypot(dx,dy)


def world_points(state, cfg):
    local,radius=cover(cfg)
    state=np.asarray(state)
    c=np.cos(state[...,2])[...,None];s=np.sin(state[...,2])[...,None]
    points=np.stack([c*local[:,0]-s*local[:,1],s*local[:,0]+c*local[:,1]],axis=-1)
    return points+state[... ,None,:2],radius


def clearance(state,field,cfg):
    points,radius=world_points(state,cfg)
    return np.min(field.clearance(points),axis=-1)-radius
