"""Synthetic worlds and independent scan oracle for Gap MPCC tests."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import distance_transform_edt

class World:
    def __init__(self,name='oval',obstacles=False):
        self.name=name
        t=np.linspace(0,2*np.pi,1800,endpoint=False)
        if name=='oval':a,b,w=7.,4.,1.25;rad=np.ones_like(t)
        elif name=='tight':a,b,w=5.,3.,1.05;rad=np.ones_like(t)
        elif name=='winding':a,b,w=7.,5.,1.2;rad=1+.16*np.cos(3*t)
        else:raise ValueError(name)
        self.center=np.c_[a*rad*np.cos(t),b*rad*np.sin(t)]
        tangent=np.roll(self.center,-1,axis=0)-np.roll(self.center,1,axis=0)
        tangent/=np.linalg.norm(tangent,axis=1)[:,None]
        normal=np.c_[-tangent[:,1],tangent[:,0]]
        self.outer=self.center-w*normal;self.inner=self.center+w*normal
        self.tree=cKDTree(self.center);self.width=w
        self.start=np.r_[self.center[0],np.arctan2(tangent[0,1],tangent[0,0]),0.,0.]
        # Sparse, ordered gates every ~3-5m. No dense line is passed to control.
        ids=np.arange(150,1801,150)%1800
        self.gates=np.c_[self.center[ids],tangent[ids],np.full(len(ids),w-.25)]
        self.obstacles=[]
        if obstacles:
            for i,offset in [(100,-.1),(670,.22),(1250,-.22)]:
                self.obstacles.append((* (self.center[i]+offset*normal[i]),.24))
        self.angles=np.linspace(-np.pi,np.pi,720,endpoint=False)
        self.distances=np.arange(.04,8.001,.04)
        # Simulator-only lookup accelerates ray casting. Ground-truth collision
        # checks still use continuous geometry, not this raster.
        self.resolution=.03
        self.origin=self.center.min(axis=0)-w-1
        upper=self.center.max(axis=0)+w+1
        self.shape=np.ceil((upper-self.origin)/self.resolution).astype(int)+1
        xx,yy=np.meshgrid(self.origin[0]+np.arange(self.shape[0])*self.resolution,
                         self.origin[1]+np.arange(self.shape[1])*self.resolution)
        self.occupied=self.clearance(np.stack((xx,yy),axis=-1))<self.resolution

    def clearance(self,points):
        shape=points.shape[:-1];p=points.reshape(-1,2)
        distance=self.tree.query(p)[0]
        clear=self.width-distance
        for ox,oy,r in self.obstacles:
            clear=np.minimum(clear,np.hypot(p[:,0]-ox,p[:,1]-oy)-r)
        return clear.reshape(shape)

    def scan(self,state):
        angles=self.angles+state[2]
        direction=np.c_[np.cos(angles),np.sin(angles)]
        p=state[:2]+direction[:,None,:]*self.distances[None,:,None]
        ij=np.rint((p-self.origin)/self.resolution).astype(int)
        outside=np.any((ij<0)|(ij>=self.shape),axis=-1)
        ij=np.clip(ij,0,self.shape-1)
        blocked=outside|self.occupied[ij[...,1],ij[...,0]]
        first=np.argmax(blocked,axis=1)
        ranges=np.where(blocked.any(axis=1),self.distances[first],8.)
        return self.angles,ranges,8.

    def vehicle_clearance(self,state,cfg):
        direction=np.array([np.cos(state[2]),np.sin(state[2])])
        p=state[:2]+np.array([-.12,0,.12])[:,None]*direction
        return float(self.clearance(p).min()-cfg.radius)


class ScanField:
    """Conservative local free-space grid from a single body-frame scan.

Unknown/blind regions and invalid returns are occupied. +inf denotes an
explicit no-return at max_range. This is not a temporal mapping system.
"""
    resolution=.06
    def __init__(self, state, angles, ranges, max_range):
        self.origin=np.asarray(state[:2],float)
        self.yaw=float(state[2])
        a=np.asarray(angles,float);r=np.asarray(ranges,float)
        if (a.ndim!=1 or a.shape!=r.shape or len(a)<3 or
            not np.all(np.isfinite(a)) or np.any(np.diff(a)<=0) or
            not np.isfinite(max_range) or max_range<=0):
            raise ValueError('Scan requires increasing finite angles and a positive range')
        self.extent=min(float(max_range),10.)
        self.axis=np.arange(-self.extent,self.extent+self.resolution/2,self.resolution)
        xx,yy=np.meshgrid(self.axis,self.axis)
        theta=np.arctan2(yy,xx);dist=np.hypot(xx,yy)
        # Wrap full-circle scans; partial scans retain occupied blind sectors.
        spacing=float(np.median(np.diff(a)))
        full=a[-1]-a[0]+spacing>=2*np.pi-1e-4
        r=np.where(np.isposinf(r),max_range,r)
        r=np.where(np.isfinite(r)&(r>0),np.minimum(r,max_range),0.)
        if full:
            a=np.r_[a[-1]-2*np.pi,a,a[0]+2*np.pi];r=np.r_[r[-1],r,r[0]]
        j=np.clip(np.searchsorted(a,theta),1,len(a)-1)
        limit=np.minimum(r[j-1],r[j])
        # Never interpolate across a missing sector. 0.03 rad is the maximum
        # supported beam gap for this prototype, not an obstacle-size guarantee.
        seen=(theta>=a[0])&(theta<=a[-1])&((a[j]-a[j-1])<=.03)
        free=seen&(dist<limit-self.resolution)
        free[[0,-1],:]=False;free[:,[0,-1]]=False
        self.distance=distance_transform_edt(free)*self.resolution

    def clearance(self, points):
        p=np.asarray(points)-self.origin
        c,s=np.cos(self.yaw),np.sin(self.yaw)
        q=np.stack((c*p[...,0]+s*p[...,1],-s*p[...,0]+c*p[...,1]),axis=-1)
        ij=np.rint((q-self.axis[0])/self.resolution).astype(int)
        valid=np.all((ij>=0)&(ij<len(self.axis)),axis=-1)
        ij=np.clip(ij,0,len(self.axis)-1)
        # Lower bound accounting for query-to-grid-center and discretization.
        return np.where(valid,self.distance[ij[...,1],ij[...,0]]-self.resolution*np.sqrt(2),0.)


def advance_gate(before, after, indices, gates):
    """Unwrapped index increments only on a forward crossing within gate width."""
    idx=np.asarray(indices).copy();g=gates[idx%len(gates)]
    d0=np.sum((before-g[:,:2])*g[:,2:4],axis=1)
    d1=np.sum((after-g[:,:2])*g[:,2:4],axis=1)
    t=np.clip(-d0/np.maximum(d1-d0,1e-12),0,1)
    point=before+t[:,None]*(after-before)
    lateral=np.abs((point[:,0]-g[:,0])*(-g[:,3])+(point[:,1]-g[:,1])*g[:,2])
    return idx+((d0<=0)&(d1>0)&(lateral<=g[:,4]))
