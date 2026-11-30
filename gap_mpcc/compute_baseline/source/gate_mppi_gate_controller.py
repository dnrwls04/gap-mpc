"""Gate-guided sampling MPC prototype. No reference path or speed profile inputs.

MPPI-style weighted shooting with bounded/correlated proposals and explicit
feasibility selection; not an exact implementation of unconstrained MPPI theory.
All safety results are conditional predictions for a static scan and this model.
"""
from dataclasses import dataclass
import time
import numpy as np
from scipy.ndimage import distance_transform_edt


@dataclass(frozen=True)
class Config:
    dt: float = .1
    steps: int = 24
    samples: int = 384
    wheelbase: float = .28
    steer_max: float = .40
    steer_rate: float = 1.5
    steer_tau: float = .08
    accel_max: float = 2.
    brake: float = 4.
    speed_max: float = 5.
    lateral_max: float = 6.
    radius: float = .18
    axle_offset: float = .12
    margin: float = .04
    temperature: float = .3


def step(states, actions, dt, cfg):
    """COM bicycle, lagged/rate-limited steering, nonnegative speed.

State x,y,yaw,v,actual_delta. Action acceleration, desired_delta.
"""
    x=np.array(states, dtype=float, copy=True)
    u=np.asarray(actions)
    for _ in range(2):
        h=dt/2
        v0=x[:,3].copy()
        x[:,3]=np.clip(v0+np.clip(u[:,0],-cfg.brake,cfg.accel_max)*h,0,cfg.speed_max)
        desired=np.clip(u[:,1],-cfg.steer_max,cfg.steer_max)
        change=(desired-x[:,4])*(1-np.exp(-h/cfg.steer_tau))
        delta=x[:,4]+np.clip(change,-cfg.steer_rate*h,cfg.steer_rate*h)
        mid=.5*(delta+x[:,4]); x[:,4]=delta
        beta=np.arctan(.5*np.tan(mid)); v=.5*(v0+x[:,3])
        rate=v*np.cos(beta)*np.tan(mid)/cfg.wheelbase
        heading=x[:,2]+.5*h*rate+beta
        x[:,0]+=h*v*np.cos(heading);x[:,1]+=h*v*np.sin(heading)
        x[:,2]+=h*rate
    return x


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


class Controller:
    def __init__(self,cfg=Config(),seed=0):
        self.cfg=cfg;self.rng=np.random.default_rng(seed)
        self.nominal=np.zeros((cfg.steps,2))
        self.last_action=np.zeros(2)

    def _clearance(self,x,field):
        c=self.cfg
        direction=np.stack((np.cos(x[:,2]),np.sin(x[:,2])),axis=1)
        points=x[:,:2,None]+direction[:,:,None]*np.array([-c.axle_offset,0,c.axle_offset])
        points=points.transpose(0,2,1)
        return field.clearance(points).min(axis=1)-c.radius

    def evaluate(self,state,sequences,field,gates,index,keep=False):
        c=self.cfg;n=len(sequences)
        x=np.repeat(np.asarray(state)[None,:],n,axis=0)
        ids=np.full(n,index,dtype=int);cost=np.zeros(n);valid=np.ones(n,dtype=bool)
        prev=np.broadcast_to(self.last_action,(n,2));minimum=self._clearance(x,field)
        valid&=minimum>=c.margin
        valid&=x[:,3]**2*np.abs(np.tan(x[:,4]))/c.wheelbase<=c.lateral_max
        trace=[]
        for k in range(c.steps):
            before=x[:,:2].copy();old_speed=x[:,3].copy();g=gates[ids%len(gates)]
            old_dist=np.linalg.norm(before-g[:,:2],axis=1)
            # Collision sample every 50ms; inflate by max possible translation.
            for _ in range(2):
                x=step(x,sequences[:,k],c.dt/2,c)
                clear=self._clearance(x,field)
                minimum=np.minimum(minimum,clear)
                valid&=clear>=c.margin+x[:,3]*c.dt/4
                valid&=(x[:,3]**2*np.abs(np.tan(x[:,4]))/c.wheelbase<=c.lateral_max)
            new_ids=advance_gate(before,x[:,:2],ids,gates)
            new_dist=np.linalg.norm(x[:,:2]-g[:,:2],axis=1)
            progress=old_dist-new_dist
            # Crossing a wide gate should not require hitting its center.
            progress+=np.where(new_ids>ids,new_dist,0.)
            cost-=7.*progress
            cost+=.15*c.dt*new_dist
            # Penalize realized acceleration, not a brake command held after
            # standstill; otherwise safe move-then-stop plans are overcharged.
            effective_accel=(x[:,3]-old_speed)/c.dt
            cost+=c.dt*(.02/(np.maximum(clear,.01)+.1)**2+.02*effective_accel**2)
            cost+=1.5*(sequences[:,k,1]-prev[:,1])**2
            ids=new_ids;prev=sequences[:,k]
            if keep:trace.append(x.copy())
        # Append an emergency braking tail, holding steering target at actual
        # steering. Includes one control-period response delay. Static scan only.
        brake_x=x.copy()
        brake_u=np.stack((np.full(n,-c.brake),brake_x[:,4]),axis=1)
        for k in range(int(np.ceil(c.speed_max/c.brake/(c.dt/2)))+3):
            tail_u=brake_u.copy()
            if k<2:tail_u[:,0]=0.
            brake_x=step(brake_x,tail_u,c.dt/2,c)
            clear=self._clearance(brake_x,field)
            valid&=clear>=c.margin+brake_x[:,3]*c.dt/4
        cost[~valid]=np.inf
        return cost, np.stack(trace,axis=1) if keep else None,minimum

    def _samples(self,state):
        c=self.cfg
        # Temporal knots reduce white-noise steering chatter; both controls remain
        # decision variables. Warm-start plus straight/left/right exploration.
        knots=self.rng.normal(size=(c.samples,7,2))*np.array([1.7,.25])
        grid=np.linspace(0,6,c.steps);j=np.minimum(grid.astype(int),5);f=grid-j
        noise=knots[:,j]*(1-f)[None,:,None]+knots[:,j+1]*f[None,:,None]
        seq=self.nominal[None,:,:]+noise
        # Broad proposals prevent a previous turning solution trapping search.
        seq[c.samples//2:]=noise[c.samples//2:]
        seq[:,:,0]=np.clip(seq[:,:,0],-c.brake,c.accel_max)
        seq[:,:,1]=np.clip(seq[:,:,1],-c.steer_max,c.steer_max)
        seq[0]=self.nominal
        # Explicit acceleration, coast, and full-brake candidates at several angles.
        i=1
        for acceleration in [-c.brake,0.,c.accel_max]:
            for delta in [state[4],0.,-.2,.2]:
                if i<len(seq):seq[i,:,0]=acceleration;seq[i,:,1]=delta;i+=1
        # Short move-then-brake proposals let the car gather a new scan rather
        # than demanding a complete pass through the current occlusion shadow.
        for acceleration in [.5,1.,c.accel_max]:
            for delta in [-c.steer_max,-.25,0.,.25,c.steer_max]:
                for duration in [4,7,10]:
                    if i<len(seq):
                        seq[i,:,0]=-c.brake
                        seq[i,:min(duration,c.steps),0]=acceleration
                        seq[i,:,1]=delta;i+=1
        # At zero speed, negative acceleration is physically clipped to zero.
        # Average the realizable inputs: redundant negative commands otherwise
        # outweigh useful positive inputs and cause receding-horizon standstill.
        speed=np.full(c.samples,state[3],dtype=float)
        for k in range(c.steps):
            seq[:,k,0]=np.clip(seq[:,k,0],-speed/c.dt,(c.speed_max-speed)/c.dt)
            speed=np.clip(speed+c.dt*seq[:,k,0],0,c.speed_max)
        return seq

    def plan(self,state,scan,gates,index):
        start=time.perf_counter();c=self.cfg
        state=np.asarray(state,float);gates=np.asarray(gates,float)
        if state.shape!=(5,) or not np.all(np.isfinite(state)):
            raise ValueError('finite x,y,yaw,v,delta state required')
        if (gates.ndim!=2 or gates.shape[1]!=5 or not len(gates) or
            not np.all(np.isfinite(gates)) or np.any(gates[:,4]<=0) or
            not np.allclose(np.linalg.norm(gates[:,2:4],axis=1),1.)):
            raise ValueError('gates require x,y,unit normal x/y,positive halfwidth')
        field=ScanField(state,*scan)
        seq=self._samples(state)
        costs,_,_=self.evaluate(state,seq,field,gates,index)
        good=np.isfinite(costs)
        if good.any():
            # Revalidate weighted sequence: collision-free samples can average
            # into a colliding sequence when obstacle choices are multimodal.
            finite=costs[good];w=np.exp(-(finite-finite.min())/c.temperature);w/=w.sum()
            average=np.einsum('n,ntd->td',w,seq[good])
            score,trace,_=self.evaluate(state,average[None],field,gates,index,True)
            if np.isfinite(score[0]):selected=average;status='weighted'
            else:
                selected=seq[np.argmin(costs)];status='feasible_sample'
                _,trace,_=self.evaluate(state,selected[None],field,gates,index,True)
            action=selected[0].copy();prediction=trace[0]
            self.nominal=np.vstack((selected[1:],selected[-1:]))
        else:
            # Explicitly NOT certified safe: initial states may already be
            # unrecoverable. Do not label emergency braking as a feasible plan.
            action=np.array([-c.brake,np.clip(state[4],-c.steer_max,c.steer_max)])
            prediction=np.empty((0,5));status='emergency_unverified'
            self.nominal[:]=action
        self.last_action=action.copy()
        return dict(action=action,prediction=prediction,status=status,
                    feasible=int(good.sum()),compute_ms=1000*(time.perf_counter()-start))
