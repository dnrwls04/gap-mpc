"""Single-scan clearance with bounded caching of range-independent geometry.

Same raster and clearance rules as the independent simulation.ScanField oracle at 3cm resolution. Only
beam/grid associations are cached, never observed free space or distance fields.
"""
from functools import lru_cache
import numpy as np
from scipy.ndimage import distance_transform_edt


@lru_cache(maxsize=4)
def _geometry(angle_bytes,extent,resolution):
    a=np.frombuffer(angle_bytes,dtype=float)
    axis=np.arange(-extent,extent+resolution/2,resolution)
    xx,yy=np.meshgrid(axis,axis)
    theta=np.arctan2(yy,xx);dist=np.hypot(xx,yy)
    spacing=float(np.median(np.diff(a)))
    full=a[-1]-a[0]+spacing>=2*np.pi-1e-4
    if full:a=np.r_[a[-1]-2*np.pi,a,a[0]+2*np.pi]
    j=np.clip(np.searchsorted(a,theta),1,len(a)-1)
    seen=(theta>=a[0])&(theta<=a[-1])&((a[j]-a[j-1])<=.03)
    for array in [axis,dist,j,seen]:array.setflags(write=False)
    return axis,dist,j,seen,full


def cropped_distance(free):
    """Exact EDT on the free-cell bounding box plus an occupied-cell border."""
    rows=np.flatnonzero(free.any(axis=1));columns=np.flatnonzero(free.any(axis=0))
    result=np.zeros(free.shape,dtype=float)
    if len(rows):
        y0=max(0,int(rows[0])-1);y1=min(len(free),int(rows[-1])+2)
        x0=max(0,int(columns[0])-1);x1=min(free.shape[1],int(columns[-1])+2)
        result[y0:y1,x0:x1]=distance_transform_edt(free[y0:y1,x0:x1])
    return result


class ScanField:
    resolution=.03

    @classmethod
    def prepare(cls,angles,max_range,extent_limit=10.):
        """Prepare geometry at first sensor receipt, before the control timer.

        This moves one-time setup out of the timed control cycle; it does not
        eliminate that CPU cost and does not create any observed free space.
        """
        a=np.asarray(angles,float)
        if not np.isfinite(extent_limit) or extent_limit<=0:raise ValueError('invalid extent limit')
        if (a.ndim!=1 or len(a)<3 or not np.isfinite(a).all() or
                np.any(np.diff(a)<=0) or not np.isfinite(max_range) or max_range<=0):
            raise ValueError('invalid scan geometry')
        _geometry(a.tobytes(),min(float(max_range),float(extent_limit)),cls.resolution)

    def __init__(self,state,angles,ranges,max_range,extent_limit=10.):
        if not np.isfinite(extent_limit) or extent_limit<=0:raise ValueError('invalid extent limit')
        self.origin=np.asarray(state[:2],float);self.yaw=float(state[2])
        a=np.asarray(angles,float);r=np.asarray(ranges,float)
        if (a.ndim!=1 or a.shape!=r.shape or len(a)<3 or
            not np.all(np.isfinite(a)) or np.any(np.diff(a)<=0) or
            not np.isfinite(max_range) or max_range<=0):
            raise ValueError('Scan requires increasing finite angles and a positive range')
        valid_returns=np.isfinite(r)&(r>0)&(r<max_range)
        direction=a[valid_returns]+self.yaw
        self.obstacle_points=self.origin+np.column_stack((np.cos(direction),np.sin(direction)))*r[valid_returns,None]
        self.extent=min(float(max_range),float(extent_limit))
        self.axis,dist,j,seen,full=_geometry(a.tobytes(),self.extent,self.resolution)
        r=np.where(np.isposinf(r),max_range,r)
        r=np.where(np.isfinite(r)&(r>0),np.minimum(r,max_range),0.)
        if full:r=np.r_[r[-1],r,r[0]]
        limit=np.minimum(r[j-1],r[j])
        free=seen&(dist<limit-self.resolution)
        free[[0,-1],:]=False;free[:,[0,-1]]=False
        self.distance=cropped_distance(free)*self.resolution

    def clearance(self,points):
        p=np.asarray(points)-self.origin;c,s=np.cos(self.yaw),np.sin(self.yaw)
        q=np.stack((c*p[...,0]+s*p[...,1],-s*p[...,0]+c*p[...,1]),axis=-1)
        ij=np.rint((q-self.axis[0])/self.resolution).astype(int)
        valid=np.all((ij>=0)&(ij<len(self.axis)),axis=-1)
        ij=np.clip(ij,0,len(self.axis)-1)
        return np.where(valid,self.distance[ij[...,1],ij[...,0]]-self.resolution*np.sqrt(2),0.)
