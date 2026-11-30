"""Liniger-inspired nonlinear MPCC with scan-derived lateral gap corridors.

Independent formulation, not a copy of upstream. SI units, COM coordinates.
Static-scan experimental controller, no real-time or collision-safety guarantee.
"""
from dataclasses import dataclass
import time
import casadi as ca
import numpy as np
from scipy.interpolate import CubicSpline
from global_reference import GlobalReference
import footprint


@dataclass(frozen=True)
class Config:
    global_reference: bool = True
    dt: float = .1
    steps: int = 20
    mass: float = 3.47
    inertia: float = .047
    lf: float = .158
    lr: float = .172
    mu: float = .85
    tire_b: float = 4.
    tire_c: float = 1.3
    speed_max: float = 3.
    accel_max: float = 2.
    brake: float = 3.
    steer_max: float = .40
    steer_rate: float = 1.5
    jerk_max: float = 12.
    lateral_max: float = 6.
    footprint: str = 'circle'  # Set 'box' after supplying measured dimensions.
    body_front: float | None = None  # COM to front tire envelope.
    body_rear: float | None = None
    body_width: float | None = None
    body_sample_step: float = .08
    body_radius: float = .32  # Circumscribing circle, not axle point.
    margin: float = .04
    grid_step: float = .15
    corridor_nodes: int = 51
    max_cpu_time: float = .3
    accept_wall_time: float = .5  # Prototype acceptance ceiling, NOT a scheduler.


class Track:
    def __init__(self,points,half_width):
        p=np.asarray(points,float)
        if p.ndim!=2 or p.shape[1]!=2 or len(p)<5 or not np.isfinite(p).all():
            raise ValueError('finite closed-loop points required')
        if np.linalg.norm(p[-1]-p[0])<1e-8:p=p[:-1]
        p=np.vstack([p,p[0]])
        ds=np.linalg.norm(np.diff(p,axis=0),axis=1)
        if np.any(ds<1e-7) or not np.isfinite(half_width) or half_width<=0:
            raise ValueError('nonduplicate points and positive width required')
        self.s=np.r_[0,np.cumsum(ds)];self.length=self.s[-1];self.width=half_width
        self.spline=CubicSpline(self.s,p,bc_type='periodic')
        self.samples=np.arange(0,self.length,.02)
        self.xy=self.point(self.samples)

    def point(self,s):return self.spline(np.asarray(s)%self.length)

    def normal(self,s):
        d=self.spline(np.asarray(s)%self.length,1)
        d=d/np.linalg.norm(d,axis=-1,keepdims=True)
        return np.stack([-d[...,1],d[...,0]],axis=-1)

    def project(self,p,previous):
        # Local unwrapped search avoids jumping to a remote branch of the track.
        previous=np.asarray(previous)[...,None]
        ss=self.samples+self.length*np.round((previous-self.samples)/self.length)
        allowed=np.abs(ss-previous)<3.
        d=np.sum((self.xy-np.asarray(p)[...,None,:])**2,axis=-1)
        index=np.argmin(np.where(allowed,d,np.inf),axis=-1)
        result=np.take_along_axis(ss,index[...,None],axis=-1)[...,0]
        return float(result) if result.ndim==0 else result


def dynamics(x,u,c):
    """x=[X,Y,psi,vx,vy,r,delta,a,s]; u=[jerk,delta_rate,progress_rate]."""
    vx,vy,r,d,a=x[3],x[4],x[5],x[6],x[7]
    v=ca.sqrt(vx*vx+.25)
    af=d-ca.atan2(vy+c.lf*r,v);ar=ca.atan2(c.lr*r-vy,v)
    fz=c.mass*9.81
    fyf=c.mu*fz*c.lr/(c.lf+c.lr)*ca.sin(c.tire_c*ca.atan(c.tire_b*af))
    fyr=c.mu*fz*c.lf/(c.lf+c.lr)*ca.sin(c.tire_c*ca.atan(c.tire_b*ar))
    beta=ca.atan(c.lr/(c.lf+c.lr)*ca.tan(d))
    target_vy=vx*ca.tan(beta);target_r=vx*ca.tan(d)/(c.lf+c.lr)
    blend=ca.fmin(1.,ca.fmax(0.,(vx-.5)/1.))
    dvx=a+blend*(vy*r-fyf*ca.sin(d)/c.mass)
    dvy=blend*((fyr+fyf*ca.cos(d))/c.mass-vx*r)+(1-blend)*(target_vy-vy)/.15
    dr=blend*(c.lf*fyf*ca.cos(d)-c.lr*fyr)/c.inertia+(1-blend)*(target_r-r)/.15
    return ca.vertcat(vx*ca.cos(x[2])-vy*ca.sin(x[2]),
                      vx*ca.sin(x[2])+vy*ca.cos(x[2]),r,dvx,dvy,dr,u[1],u[0],u[2])


def integrate(x,u,dt,c):
    # Four midpoint steps resolve the fast lateral dynamics.
    for _ in range(4):
        h=dt/4;k=dynamics(x,u,c);x=x+h*dynamics(x+h*k/2,u,c)
    return x


def make_corridor(track,field,s0,lateral,c,reference=None):
    """Connected lateral gap chain. Returns fixed-length arrays for the NLP.

Inflated scan samples form cross-track gaps; DP selects a chain of overlapping
intervals. This is not angular vanilla FTG and does not guarantee reachability.
"""
    grid=s0-c.grid_step+np.arange(c.corridor_nodes)*c.grid_step
    lateral_radius=(c.body_width/2 if c.footprint=='box' and c.body_width is not None else c.body_radius)
    width=track.width-lateral_radius-c.margin
    offsets=np.arange(-width,width+.001,.035)
    if len(offsets)<3:raise ValueError('no corridor: track too narrow')
    points=track.point(grid)[:,None,:]+track.normal(grid)[:,None,:]*offsets[None,:,None]
    if c.footprint=='box':
        poses=np.zeros((*points.shape[:-1],9));poses[...,:2]=points
        normal=track.normal(grid)
        poses[...,2]=np.arctan2(-normal[:,0],normal[:,1])[:,None]
        free=footprint.clearance(poses,field,c)>c.margin+.04
    else:
        free=field.clearance(points)>c.body_radius+c.margin+.04
    choices=[]
    for row in free:
        edges=np.diff(np.r_[False,row,False].astype(int))
        runs=[(offsets[a],offsets[b-1]) for a,b in zip(np.where(edges==1)[0],np.where(edges==-1)[0]) if b-a>=3]
        if not runs:break
        choices.append(runs)
    if len(choices)<3:raise ValueError('no corridor: insufficient observed space')
    costs=[];parents=[]
    for k,runs in enumerate(choices):
        values=[];links=[]
        for lo,hi in runs:
            mid=(lo+hi)/2
            target=0. if reference is None else float(reference.lateral(grid[k]))
            own=.12*(mid-target)**2-.1*(hi-lo)
            # The station at s0 must contain the actual initial lateral state.
            if k==1 and not lo<=lateral<=hi:
                values.append(np.inf);links.append(-1);continue
            if k==0:
                values.append(own+5*max(lo-lateral,lateral-hi,0)**2);links.append(-1)
            else:
                trans=[]
                for j,(pl,ph) in enumerate(choices[k-1]):
                    # Overlap is needed for a connected free strip.
                    trans.append(costs[-1][j]+2*(mid-(pl+ph)/2)**2 if min(hi,ph)>=max(lo,pl) else np.inf)
                j=int(np.argmin(trans));values.append(own+trans[j]);links.append(j)
        if not np.isfinite(values).any():
            choices=choices[:k];break
        costs.append(values);parents.append(links)
    if len(costs)<3:raise ValueError('no corridor: disconnected')
    j=int(np.argmin(costs[-1]));selected=[]
    for k in reversed(range(len(costs))):
        selected.append(choices[k][j]);j=parents[k][j]
    selected=np.asarray(selected[::-1]);n=len(selected)
    # Caller uses the last observed station as a hard progress cap.
    return grid[:n],selected[:,0],selected[:,1]


class MPCC:
    def __init__(self,track,cfg=Config()):
        if cfg.dt<=0 or not np.isclose(cfg.dt/.01,round(cfg.dt/.01)):
            raise ValueError('dt must be a positive multiple of .01 seconds')
        if cfg.footprint not in ('circle','box'):raise ValueError('unknown footprint')
        if cfg.footprint=='box':footprint.cover(cfg)
        self.track=track;self.cfg=cfg;self.previous=None;self.backup=None
        self.global_reference=(GlobalReference(track,cfg.body_radius,cfg.margin)
                               if cfg.global_reference else None)
        self._build()

    def _build(self):
        c=self.cfg;n=c.steps;m=c.corridor_nodes
        xs=ca.SX.sym('state',9);us=ca.SX.sym('control',3)
        transition=ca.Function('transition',[xs,us],[integrate(xs,us,c.dt,c)])
        # Fixed smooth periodic geometry, extended to support lap wrap.
        ss=np.linspace(-self.track.length,3*self.track.length,1601)
        xy=self.track.point(ss)
        fx=ca.interpolant('refx','bspline',[ss],xy[:,0]);fy=ca.interpolant('refy','bspline',[ss],xy[:,1])
        z=ca.MX.sym('s');px=fx(z);py=fy(z)
        tx=ca.jacobian(px,z);ty=ca.jacobian(py,z);norm=ca.sqrt(tx*tx+ty*ty)
        self.ref=ca.Function('ref',[z],[ca.vertcat(px,py,tx/norm,ty/norm)])
        target_offsets=(self.global_reference.lateral(ss) if self.global_reference is not None
                        else np.zeros_like(ss))
        self.target=ca.interpolant('global_lateral','linear',[ss],target_offsets)
        # Gap bounds use progress-indexed interpolants, not horizon-index bounds.
        gg=np.arange(m)*c.grid_step
        self.low=ca.interpolant('lower','linear',[gg],1)
        self.high=ca.interpolant('upper','linear',[gg],1)
        X=ca.MX.sym('X',9,n+1);U=ca.MX.sym('U',3,n)
        P=ca.MX.sym('P',9+2+2*m)  # initial state, grid origin/end, lower/upper
        constraints=[X[:,0]-P[:9]];lb=[0.]*9;ub=[0.]*9;cost=0
        for k in range(n+1):
            x=X[:,k]
            stage_cost,h=self.stage_expressions(x,P,U[:,k] if k<n else None)
            cost+=c.dt*stage_cost
            constraints.append(h)
            lb.extend([0,0,-np.inf,-c.lateral_max,-.04]);ub.extend([np.inf,np.inf,0,c.lateral_max,.04])
            if k<n:
                constraints.append(X[:,k+1]-transition(x,U[:,k]))
                lb.extend([0.]*9);ub.extend([0.]*9)
        # A stopping terminal condition supplies a feasible braking end, rather
        # than hoping a fast terminal state can brake inside the observed scan.
        constraints.extend([X[3,n],X[4,n],X[5,n],X[7,n]])
        lb.extend([0,-.05,-.1,-c.brake]);ub.extend([.03,.05,.1,0])
        w=ca.vertcat(ca.vec(X),ca.vec(U));g=ca.vertcat(*constraints)
        opts={'ipopt.print_level':0,'print_time':False,'ipopt.sb':'yes','ipopt.max_iter':100,
              'ipopt.max_cpu_time':c.max_cpu_time,'ipopt.tol':1e-4,'ipopt.acceptable_tol':1e-3}
        self.objective=ca.Function('objective',[w,P],[cost])
        self.solver=self.create_solver({'x':w,'p':P,'f':cost,'g':g},opts)
        self.constraint=ca.Function('constraints',[w,P],[g]);self.lbg=np.array(lb);self.ubg=np.array(ub)
        xmin=[-np.inf,-np.inf,-np.inf,0,-2,-5,-c.steer_max,-c.brake,-self.track.length]
        xmax=[np.inf,np.inf,np.inf,c.speed_max,2,5,c.steer_max,c.accel_max,3*self.track.length]
        self.lbx=np.r_[np.tile(xmin,n+1),np.tile([-c.jerk_max,-c.steer_rate,0],n)]
        self.ubx=np.r_[np.tile(xmax,n+1),np.tile([c.jerk_max,c.steer_rate,c.speed_max+1],n)]
        xs=ca.SX.sym('state',9);us=ca.SX.sym('control',3)
        self.step=ca.Function('step',[xs,us],[integrate(xs,us,c.dt,c)])
        self.fine=ca.Function('fine',[xs,us],[integrate(xs,us,.01,c)])
        # Keep every 10ms sample, including the stop projection, but avoid one
        # Python/CasADi boundary crossing per sample. No coarser integration.
        xb=ca.MX.sym('block_state',9);ub=ca.MX.sym('block_control',3)
        current=xb;states=[];raw_velocity=[]
        for _ in range(round(c.dt/.01)):
            current=self.fine(current,ub);raw_velocity.append(current[3])
            stopped=current[3]<0
            current=ca.vertcat(current[:3],ca.if_else(stopped,0,current[3]),
                              current[4:7],ca.if_else(stopped,0,current[7]),current[8])
            states.append(current)
        self.fine_block=ca.Function('fine_block',[xb,ub],
                                    [ca.horzcat(*states),ca.horzcat(*raw_velocity)])

    def stage_expressions(self,x,P,u=None):
        c=self.cfg;m=c.corridor_nodes
        ref=self.ref(x[8]);dx=x[0]-ref[0];dy=x[1]-ref[1]
        ec=-ref[3]*dx+ref[2]*dy;el=ref[2]*dx+ref[3]*dy
        lower=self.low(x[8]-P[9],P[11:11+m]);upper=self.high(x[8]-P[9],P[11+m:])
        guide_s=ca.fmin(x[8]+.7,P[10])-P[9]
        guide_lower=self.low(guide_s,P[11:11+m]);guide_upper=self.high(guide_s,P[11+m:])
        guide=(ca.fmin(guide_upper,ca.fmax(guide_lower,self.target(guide_s+P[9])))
               if self.global_reference is not None else .5*(guide_lower+guide_upper))
        gap_width=self.high(guide_s,P[11+m:])-self.low(guide_s,P[11:11+m])
        guide_weight=25/(1+ca.exp(20*(gap_width-.5)))
        cost=3*(ec-self.target(x[8]))**2+35*el**2+.12*x[7]**2+.1*x[5]**2+guide_weight*(ec-guide)**2
        if u is not None:cost+=.015*u[0]**2+.3*u[1]**2-7*u[2]
        if c.footprint=='box':
            width=c.body_width if c.body_width is not None else 2*c.body_radius
            front=c.body_front if c.body_front is not None else c.body_radius
            rear=c.body_rear if c.body_rear is not None else c.body_radius
            sine=-ref[3]*ca.cos(x[2])+ref[2]*ca.sin(x[2])
            cosine=ref[2]*ca.cos(x[2])+ref[3]*ca.sin(x[2])
            support=.5*(front+rear)*ca.sqrt(sine*sine+1e-8)+.5*width*ca.sqrt(cosine*cosine+1e-8)
            shift=.5*(front-rear)*sine
            lower+=ca.fmax(0,support-shift-width/2)
            upper-=ca.fmax(0,support+shift-width/2)
        h=ca.vertcat(ec-lower,upper-ec,x[8]-P[10],x[3]*x[5],el)
        return cost,h

    def create_solver(self,nlp,opts):
        return ca.nlpsol('mpcc','ipopt',nlp,opts)

    def braking_controls(self,x):
        c=self.cfg
        return np.array([-min(c.jerk_max,max(0,(x[7]+c.brake)/c.dt)),0.,0.])

    def state_valid(self,x):
        c=self.cfg;tol=.002
        return (np.isfinite(x).all() and -tol<=x[3]<=c.speed_max+tol and
                abs(x[4])<=2+tol and abs(x[5])<=5+tol and
                abs(x[6])<=c.steer_max+tol and -c.brake-tol<=x[7]<=c.accel_max+tol and
                abs(x[3]*x[5])<=c.lateral_max+.1)

    def geometry(self,x,field):
        x=np.asarray(x);c=self.cfg
        if c.footprint=='box':
            points,radius=footprint.world_points(x,c)
            clear=np.min(field.clearance(points),axis=-1)-radius
            progress=np.broadcast_to(x[...,8,None],points.shape[:-1])
            projected=self.track.project(points,progress)
            distance=np.max(np.linalg.norm(points-self.track.point(projected),axis=-1),axis=-1)+radius
        else:
            clear=field.clearance(x[...,:2])-c.body_radius
            projected=self.track.project(x[...,:2],x[...,8])
            distance=np.linalg.norm(x[...,:2]-self.track.point(projected),axis=-1)+c.body_radius
        return clear,distance

    def validate(self,x,controls,field):
        """Batch the checks within each control interval, retaining 10ms samples."""
        c=self.cfg;x=np.array(x,float);trace=[x.copy()]
        if not self.state_valid(x):return False,np.asarray(trace),-np.inf
        controls=np.asarray(controls,float)
        if (not np.isfinite(controls).all() or controls.ndim!=2 or controls.shape[1]!=3 or
            np.any(np.abs(controls[:,0])>c.jerk_max+.002) or
            np.any(np.abs(controls[:,1])>c.steer_rate+.002) or
            np.any(controls[:,2]<-.002) or np.any(controls[:,2]>c.speed_max+1.002)):
            return False,np.asarray(trace),-np.inf
        minimum,distance=self.geometry(x,field)
        minimum=float(minimum)
        if (not np.isfinite(minimum) or minimum<c.margin or distance+c.margin>self.track.width):
            return False,np.asarray(trace),minimum
        for k in range(len(controls)+30):
            braking=k>=len(controls)
            u=self.braking_controls(x) if braking else controls[k]
            block,raw_velocity=self.fine_block(x,u)
            block=np.asarray(block).T;raw_velocity=np.asarray(raw_velocity).ravel()
            # Rare numerical failure follows the scalar path and its exact
            # early-exit semantics, without passing NaNs to geometry queries.
            if not np.isfinite(block).all():
                return self.validate_scalar(trace[0],controls,field)
            clearance,distance=self.geometry(block,field)
            tol=.002
            valid=((block[:,3]>=-tol)&(block[:,3]<=c.speed_max+tol)&
                   (np.abs(block[:,4])<=2+tol)&(np.abs(block[:,5])<=5+tol)&
                   (np.abs(block[:,6])<=c.steer_max+tol)&
                   (block[:,7]>=-c.brake-tol)&(block[:,7]<=c.accel_max+tol)&
                   (np.abs(block[:,3]*block[:,5])<=c.lateral_max+.1)&
                   (np.isfinite(clearance))&(clearance>=c.margin)&(distance+c.margin<=self.track.width))
            reverse=(raw_velocity<-.02) if not braking else np.zeros(len(block),bool)
            failed=np.flatnonzero(~valid|reverse)
            if len(failed):
                first=int(failed[0])
                # Scalar rejects excessive reverse speed before the distance
                # query; all other failures include the failing sample.
                count=first if reverse[first] else first+1
                if count:minimum=min(minimum,float(np.min(clearance[:count])))
                return False,np.asarray(trace),minimum
            minimum=min(minimum,float(np.min(clearance)))
            x=block[-1].copy();trace.append(x.copy())
            if braking and x[3]<.02 and abs(x[4])<.02 and abs(x[5])<.05:
                return True,np.asarray(trace),minimum
        return False,np.asarray(trace),minimum

    def validate_scalar(self,x,controls,field):
        """Original checker retained as a diagnostic numerical reference."""
        c=self.cfg;x=np.array(x,float);trace=[x.copy()]
        if not self.state_valid(x):return False,np.asarray(trace),-np.inf
        controls=np.asarray(controls,float)
        if (not np.isfinite(controls).all() or controls.ndim!=2 or controls.shape[1]!=3 or
            np.any(np.abs(controls[:,0])>c.jerk_max+.002) or
            np.any(np.abs(controls[:,1])>c.steer_rate+.002) or
            np.any(controls[:,2]<-.002) or np.any(controls[:,2]>c.speed_max+1.002)):
            return False,np.asarray(trace),-np.inf
        minimum,distance=self.geometry(x,field)
        minimum=float(minimum)
        if (not np.isfinite(minimum) or minimum<c.margin or distance+c.margin>self.track.width):
            return False,np.asarray(trace),minimum
        # Check trajectory plus up to 3 seconds braking. Clamp vx only after stop.
        for k in range(len(controls)+30):
            braking=k>=len(controls)
            u=self.braking_controls(x) if braking else controls[k]
            for _ in range(round(c.dt/.01)):
                x=np.array(self.fine(x,u)).ravel()
                if x[3]<0:
                    if not braking and x[3]<-.02:return False,np.asarray(trace),minimum
                    x[3]=0;x[7]=0
                if not np.isfinite(x).all():return False,np.asarray(trace),-np.inf
                clearance,e=self.geometry(x,field)
                clearance=float(clearance)
                if not np.isfinite(clearance):return False,np.asarray(trace),-np.inf
                minimum=min(minimum,clearance)
                # Include track bound independently of scan geometry.

                if (not self.state_valid(x) or clearance<c.margin or
                    e+c.margin>self.track.width or
                    abs(x[3]*x[5])>c.lateral_max+.1):
                    return False,np.asarray(trace),minimum
            trace.append(x.copy())
            if braking and x[3]<.02 and abs(x[4])<.02 and abs(x[5])<.05:return True,np.asarray(trace),minimum
        return False,np.asarray(trace),minimum

    def plan(self,state,field):
        start=time.perf_counter();self.last_solve_ms=0.;self.last_core_solve_ms=0.;c=self.cfg;x=np.asarray(state,float).copy()
        if x.shape!=(9,) or not np.isfinite(x).all():raise ValueError('finite 9-state vector required')
        # Re-anchor virtual progress to physical progress each control call.
        x[8]=self.track.project(x[:2],x[8]);s0=x[8]
        e=float(np.dot(x[:2]-self.track.point(s0),self.track.normal(s0)))
        solver_status='not_run';corridor=None
        try:
            grid,lo,hi=make_corridor(self.track,field,s0,e,c,self.global_reference);end=grid[-1]-.02
            corridor=np.c_[grid,lo,hi]
            pad=c.corridor_nodes-len(grid)
            P=np.r_[x,grid[0],end,np.pad(lo,(0,pad),mode='edge'),np.pad(hi,(0,pad),mode='edge')]
            if self.previous is not None:
                xx,uu=self.previous;xx=np.vstack([x,xx[2:],xx[-1]]);uu=np.vstack([uu[1:],uu[-1]])
            else:
                ss=np.minimum(s0+np.arange(c.steps+1)*c.dt*max(x[3],1.),end)
                pos=self.track.point(ss);normal=self.track.normal(ss)
                target=(self.global_reference.lateral(ss) if self.global_reference is not None else np.zeros_like(ss))
                mid=np.clip(target,np.interp(ss,grid,lo),np.interp(ss,grid,hi));pos+=normal*mid[:,None]
                xx=np.zeros((c.steps+1,9));xx[:,:2]=pos;xx[:,2]=np.unwrap(np.arctan2(-normal[:,0],normal[:,1]))
                xx[:,2]+=2*np.pi*round((x[2]-xx[0,2])/(2*np.pi))
                xx[:,3]=max(x[3],1.);xx[:,8]=ss;xx[0]=x
                uu=np.zeros((c.steps,3));uu[:,2]=max(x[3],1.)
            guess=np.r_[xx.ravel(),uu.ravel()]
            solve_start=time.perf_counter()
            try:
                sol=self.solver(x0=guess,p=P,lbx=self.lbx,ubx=self.ubx,lbg=self.lbg,ubg=self.ubg)
            finally:
                self.last_solve_ms=1000*(time.perf_counter()-solve_start)
            self.last_core_solve_ms=self.solver.stats().get('solve_ms',self.last_solve_ms)
            solver_status=self.solver.stats()['return_status'];w=np.array(sol['x']).ravel()
            gg=np.array(self.constraint(w,P)).ravel()
            if not np.isfinite(w).all() or not np.isfinite(gg).all():
                raise ValueError('nonfinite solver result')
            violation=max(np.max(self.lbg-gg),np.max(gg-self.ubg),np.max(self.lbx-w),np.max(w-self.ubx))
            if not self.solver.stats()['success'] or not np.isfinite(w).all() or violation>2e-3:
                raise ValueError('solver rejected')
            xx=w[:9*(c.steps+1)].reshape(-1,9);uu=w[9*(c.steps+1):].reshape(-1,3)
            valid,trace,clear=self.validate(x,uu,field)
            if not valid:raise ValueError('rollout rejected')
            if time.perf_counter()-start>c.accept_wall_time:raise ValueError('deadline rejected')
            self.previous=(xx,uu)
            self.backup=uu[1:].copy()
            return dict(controls=uu,trajectory=trace,status='optimized',solver_status=solver_status,
                        corridor=corridor,clearance=clear,compute_ms=1000*(time.perf_counter()-start))
        except (RuntimeError,ValueError) as exc:
            failure=str(exc)
        self.previous=None
        if self.backup is not None and len(self.backup):
            controls=self.backup.copy()
            valid,trace,clear=self.validate(x,controls,field)
            if valid:
                self.backup=controls[1:].copy()
                return dict(controls=controls,trajectory=trace,status='reused_verified',
                            solver_status=solver_status,failure=failure,corridor=corridor,clearance=clear,
                            compute_ms=1000*(time.perf_counter()-start))
        self.backup=None
        controls=np.array([self.braking_controls(x)])
        valid,trace,clear=self.validate(x,controls,field)
        return dict(controls=controls,trajectory=trace,status='brake_verified' if valid else 'brake_unverified',
                    solver_status=solver_status,failure=failure,corridor=corridor,clearance=clear,
                    compute_ms=1000*(time.perf_counter()-start))
