"""Long acceleration straights with narrow chicanes/hairpins. Simulation only."""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
from benchmark import World


class ChallengeWorld(World):
    def __init__(self,name,obstacles=False):
        if obstacles:raise ValueError('challenge suite currently has no discrete obstacles')
        self.name=name
        if name=='fast_oval':
            a=np.linspace(0,2*np.pi,3600,endpoint=False)
            center=np.c_[18*np.cos(a),10*np.sin(a)];width=1.25
            # Start on the lower-curvature region instead of at a tight end.
            center=np.roll(center,-900,axis=0)
        else:
            if name=='chicane':
                p=np.array([[0,0],[12,0],[24,0],[32,1],[35,6],[32,13],[25,14],[21,10],[17,14],[13,10],[8,14],[1,12],[-5,8],[-5,3]],float);width=1.05
            elif name=='hairpin':
                p=np.array([[0,0],[12,0],[24,0],[32,0],[34,2],[32,4],[27,4],[23,7],[19,4],[15,7],[11,4],[5,5],[0,4],[-2,2]],float);width=.9
            else:raise ValueError(name)
            p=np.vstack([p,p[0]]);s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
            curve=CubicSpline(s,p,bc_type='periodic')
            center=curve(np.linspace(0,s[-1],max(1800,int(s[-1]/.025)),endpoint=False))
        self.center=center;self.width=width
        tangent=np.roll(center,-1,axis=0)-np.roll(center,1,axis=0)
        tangent/=np.linalg.norm(tangent,axis=1)[:,None]
        normal=np.c_[-tangent[:,1],tangent[:,0]]
        self.inner=center+width*normal;self.outer=center-width*normal
        self.tree=cKDTree(center);self.start=np.r_[center[0],np.arctan2(tangent[0,1],tangent[0,0]),0.,0.]
        ids=np.linspace(0,len(center),25,dtype=int)[1:]%len(center)
        self.gates=np.c_[center[ids],tangent[ids],np.full(len(ids),width-.25)]
        self.obstacles=[];self.angles=np.linspace(-np.pi,np.pi,720,endpoint=False)
        self.range_max=16.;self.distances=np.arange(.04,self.range_max+.001,.04)
        self.resolution=.03;self.origin=center.min(axis=0)-width-1
        upper=center.max(axis=0)+width+1
        self.shape=np.ceil((upper-self.origin)/self.resolution).astype(int)+1
        xx,yy=np.meshgrid(self.origin[0]+np.arange(self.shape[0])*self.resolution,
                         self.origin[1]+np.arange(self.shape[1])*self.resolution)
        self.occupied=self.clearance(np.stack([xx,yy],axis=-1))<self.resolution

    def scan(self,state):
        angles=self.angles+state[2];direction=np.c_[np.cos(angles),np.sin(angles)]
        p=state[:2]+direction[:,None,:]*self.distances[None,:,None]
        ij=np.rint((p-self.origin)/self.resolution).astype(int)
        outside=np.any((ij<0)|(ij>=self.shape),axis=-1);ij=np.clip(ij,0,self.shape-1)
        blocked=outside|self.occupied[ij[...,1],ij[...,0]]
        first=np.argmax(blocked,axis=1)
        return self.angles,np.where(blocked.any(axis=1),self.distances[first],self.range_max),self.range_max
