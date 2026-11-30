"""Synthetic sensor-in-the-loop benchmark; geometry belongs only to simulator.

The controller receives a scan, pose/velocity, and sparse gates. It never receives
track geometry, centerline samples, target speeds, or obstacle ground truth.
"""
import argparse
import json
from pathlib import Path
import time
import numpy as np
from scipy.spatial import cKDTree
from gate_controller import Config, Controller, step, advance_gate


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


def run(name,obstacles,seed,output,max_seconds=80.,samples=384):
    world=World(name,obstacles);cfg=Config(samples=samples)
    ctl=Controller(cfg,seed);state=world.start.copy();gate=0
    rows=[];statuses={};min_clear=np.inf;reason='timeout';stopped=0
    for k in range(round(max_seconds/cfg.dt)):
        result=ctl.plan(state,world.scan(state),world.gates,gate)
        status=result['status'];statuses[status]=statuses.get(status,0)+1
        before=state[:2].copy()
        # Ground truth collision checks at 10ms, independent of planner sampling.
        for _ in range(10):
            state=step(state[None],result['action'][None],cfg.dt/10,cfg)[0]
            clear=world.vehicle_clearance(state,cfg);min_clear=min(min_clear,clear)
            if clear<=0:reason='collision';break
        gate=int(advance_gate(before[None],state[None,:2],np.array([gate]),world.gates)[0])
        rows.append([ (k+1)*cfg.dt,*state,*result['action'],gate,result['feasible'],result['compute_ms'],clear])
        if reason=='collision':break
        if gate>=len(world.gates):reason='lap_complete';break
        stopped=stopped+1 if state[3]<.05 else 0
        if stopped>=40:reason='stalled';break
    rows=np.array(rows);key=f'{name}_{"obstacles" if obstacles else "clear"}_seed{seed}'
    record=dict(case=key,track=name,obstacles=obstacles,seed=seed,reason=reason,
        time_s=float(rows[-1,0]),gates_passed=gate,total_gates=len(world.gates),
        max_speed=float(rows[:,4].max()),min_clearance=float(min_clear),
        mean_compute_ms=float(rows[:,10].mean()),p95_compute_ms=float(np.percentile(rows[:,10],95)),
        max_compute_ms=float(rows[:,10].max()),statuses=statuses,samples=samples,
        sensor='ideal 360deg 720-beam 8m scan',model='lagged kinematic bicycle; matched plant',
        dt=cfg.dt,host_timing_not_nuc=True)
    output.mkdir(parents=True,exist_ok=True)
    np.savetxt(output/f'{key}.csv',rows,delimiter=',',header='t,x,y,yaw,v,delta,a,delta_target,gate,feasible,compute_ms,clearance',comments='')
    (output/f'{key}.json').write_text(json.dumps(record,indent=2))
    print(json.dumps(record),flush=True)
    return record


def plot(output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    files=sorted(output.glob('*_seed*.csv'))
    if not files:return
    fig,axes=plt.subplots(2,3,figsize=(15,9),layout='constrained')
    for ax,(name,obstacles) in zip(axes.flat,[(n,o) for n in ['oval','tight','winding'] for o in [False,True]]):
        world=World(name,obstacles)
        ax.plot(*world.inner.T,color='.5',lw=1);ax.plot(*world.outer.T,color='.5',lw=1)
        for gx,gy,nx,ny,width in world.gates:
            ax.plot([gx-ny*width,gx+ny*width],[gy+nx*width,gy-nx*width],color='#b3c6d3',lw=1)
        for ox,oy,r in world.obstacles:ax.add_patch(plt.Circle((ox,oy),r,color='#c35232'))
        selected=list(output.glob(f'{name}_{"obstacles" if obstacles else "clear"}_seed*.csv'))
        success=0
        for f in selected:
            data=np.loadtxt(f,delimiter=',',skiprows=1);meta=json.loads(f.with_suffix('.json').read_text())
            ax.plot(data[:,1],data[:,2],lw=1,label=f'seed {meta["seed"]}: {meta["time_s"]:.1f}s')
            success+=meta['reason']=='lap_complete'
            if meta['reason']!='lap_complete':ax.plot(data[-1,1],data[-1,2],'rx')
        ax.set_title(f'{name} / {"obstacles" if obstacles else "clear"}: {success}/{len(selected)} laps')
        ax.set_aspect('equal');ax.legend(fontsize=7);ax.set_xlabel('x [m]');ax.set_ylabel('y [m]')
    fig.suptitle('Gate-guided direct MPPI — no raceline or speed profile\nIdeal 360° scans; static obstacles; matched kinematic model',fontsize=13)
    fig.savefig(output/'trajectories.png',dpi=150);plt.close(fig)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--track',choices=['oval','tight','winding'],default='oval')
    ap.add_argument('--obstacles',action='store_true');ap.add_argument('--seed',type=int,default=0)
    ap.add_argument('--samples',type=int,default=384);ap.add_argument('--max-seconds',type=float,default=80)
    ap.add_argument('--output',type=Path,default=Path(__file__).parent/'results');ap.add_argument('--plot',action='store_true')
    args=ap.parse_args()
    if args.plot:plot(args.output)
    else:run(args.track,args.obstacles,args.seed,args.output,args.max_seconds,args.samples)
