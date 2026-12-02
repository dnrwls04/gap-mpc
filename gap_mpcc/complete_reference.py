"""Complete bypass proposals with a separately verified observed prefix.

Unobserved suffixes are hypotheses, never collision-free execution space. The
MPCC corridor and rollout continue to use only the original observed scan field.
"""
import time
import numpy as np
from scipy.spatial import cKDTree
import footprint
from local_reference import LocalReference,plan_reference


def quintic(y0,d0,dd0,y1,d1,dd1,length,z):
    a=np.array([y0,d0,dd0/2.])
    T=length
    b=np.linalg.solve([[T**3,T**4,T**5],[3*T*T,4*T**3,5*T**4],[6*T,12*T*T,20*T**3]],
        [y1-a[0]-a[1]*T-a[2]*T*T,d1-a[1]-2*a[2]*T,dd1-2*a[2]])
    return np.polynomial.polynomial.polyval(z,np.r_[a,b])


def gap_targets(track, field, state, cfg, diagnostics):
    """Rank proposal targets using visible interior returns and map boundaries.

    Widths are estimates from visible returns, NOT free-space certificates. The
    same dense observed-space and footprint gates validate every resulting path.
    """
    cloud = getattr(field, 'obstacle_points', None)
    if cloud is None or not len(cloud):
        return []
    cloud = np.asarray(cloud)
    cloud = cloud[np.isfinite(cloud).all(axis=1)]
    if not len(cloud):
        return []
    distance, index = track.tree.query(cloud)
    progress = track.samples[index]
    progress += track.length*np.round((state[8]-progress)/track.length)
    mask = (distance < track.width-.12) & (progress > state[8]-.3) & (progress < state[8]+6.)
    if not np.any(mask):
        return []
    cloud, progress = cloud[mask], progress[mask]
    first = np.min(progress)
    # Nearest longitudinal cluster; later obstacles still undergo collision checks.
    mask = progress <= first+.8
    cloud, progress = cloud[mask], progress[mask]
    lateral = np.sum((cloud-track.point(progress))*track.normal(progress), axis=1)
    lower, upper = float(np.min(lateral)), float(np.max(lateral))
    gaps = [('left', track.width-upper, (track.width+upper)/2),
            ('right', track.width+lower, (-track.width+lower)/2)]
    gaps.sort(key=lambda item: -item[1])
    diagnostics['visible_side_gaps'] = [dict(side=side, width_m=width, target_m=target)
                                       for side,width,target in gaps]
    diagnostics['gap_width_basis'] = 'visible_returns_not_visibility_certificate'
    diagnostics['obstacle_front_ahead_m'] = float(first-state[8])
    return [(side, target, float(first-state[8])) for side,width,target in gaps
            if width > cfg.body_width+2*cfg.margin]


def plan_complete(track,field,state,c,global_reference=None,diagnostics=None):
    d=diagnostics if diagnostics is not None else {};x=np.asarray(state,float);s0=x[8]
    target=lambda s: np.zeros_like(np.asarray(s)) if global_reference is None else global_reference.lateral(s)
    normal=track.normal(s0);theta=np.arctan2(-normal[0],normal[1])
    e0=float((x[:2]-track.point(s0))@normal)
    beta=np.arctan(c.lr/(c.lf+c.lr)*np.tan(x[6]))
    relative=np.arctan2(np.sin(x[2]+beta-theta),np.cos(x[2]+beta-theta))
    slope=np.tan(relative)
    if abs(relative)>.7:raise ValueError('complete reference: initial heading outside search family')
    # Curvature cancellation at entry; the exact sampled curvature is checked below.
    h=.01;n1=track.normal(s0+h);n0=track.normal(s0-h)
    kt=np.arctan2(n0[0]*n1[1]-n0[1]*n1[0],n0@n1)/(2*h)
    curvature=np.cos(beta)*np.tan(x[6])/(c.lf+c.lr)
    dd0=curvature*(1+slope*slope)**1.5-kt
    pointcloud=getattr(field,'obstacle_points',None)
    obstacle_tree=cKDTree(pointcloud) if pointcloud is not None and len(pointcloud) else None
    d.update(planner='complete_bypass',attempted=0,geometry_rejected=0,kinematic_rejected=0,
             prefix_rejected=0,outcome='no_complete_candidate',selected_length_m=0.)
    initial_clearance=float(footprint.clearance(x,field,c))
    d['initial_observed_clearance_m']=initial_clearance
    # Every candidate starts at x: reject once instead of repeating identical work.
    if not np.isfinite(initial_clearance) or initial_clearance<c.margin+.04:
        d['outcome']='initial_clearance_rejected'
        raise ValueError('insufficient current footprint clearance for reference')
    candidates=[];extent=min(7.2,(c.corridor_nodes-2)*c.grid_step)
    # Try gap-centred routes first, wider side first. Dense validation remains
    # identical; fall back to the original family if these proposals all fail.
    guides=gap_targets(track,field,x,c,d)
    specs=[]
    for side,mid,ahead in guides:
        for peak in np.unique(np.clip([ahead-.3,ahead+.3,3.6],1.8,extent-1.8)):
            for shift in [0.,-.03,.03]:
                specs.append((extent,float(peak),mid+shift,side))
    if not guides:
        peak=min(3.6,extent-.9)
        specs.append((extent,peak,float(target(s0+peak)),'merge'))
    offsets=np.unique(np.r_[0.,np.arange(-track.width+.3,track.width-.29,.15)])
    for end in [min(4.5,extent),extent]:
        for peak in np.unique(np.minimum([1.8,2.7,3.6],end-.9)):
            for offset in offsets:
                specs.append((end,peak,float(target(s0+peak))+offset,'legacy'))
    grids={}
    for end,peak,mid,side in specs:
        if end not in grids:
            s=np.linspace(s0,s0+end,int(np.ceil(end/.015))+1)
            grids[end]=(s,s-s0,track.point(s),track.normal(s),target(s))
        s,z,center,normals,target_values=grids[end]
        d['attempted']+=1
        goal=float(target(s[-1]))
        lateral=np.empty(len(s));first=z<=peak
        lateral[first]=quintic(e0,slope,dd0,mid,0.,0.,peak,z[first])
        lateral[~first]=quintic(mid,0.,0.,goal,0.,0.,end-peak,z[~first]-peak)
        xy=center+normals*lateral[:,None]
        velocity=np.gradient(xy,s,axis=0,edge_order=2)
        acceleration=np.gradient(velocity,s,axis=0,edge_order=2)
        speed=np.linalg.norm(velocity,axis=1)
        k=(velocity[:,0]*acceleration[:,1]-velocity[:,1]*acceleration[:,0])/speed**3
        if np.any(abs(c.lr*k)>=1):d['kinematic_rejected']+=1;continue
        steer=np.arctan((c.lf+c.lr)*k/np.sqrt(1-(c.lr*k)**2))
        if (np.max(abs(steer))>c.steer_max or
            np.max(abs(np.gradient(steer,s))*.5/np.maximum(speed,.1))>c.steer_rate or
            np.max(np.linalg.norm(np.diff(xy,axis=0),axis=1))>.02):
            d['kinematic_rejected']+=1;continue
        states=np.zeros((len(s),9));states[:,:2]=xy
        states[:,2]=np.unwrap(np.arctan2(velocity[:,1],velocity[:,0])-np.arcsin(c.lr*k))
        states[:,2]+=2*np.pi*round((x[2]-states[0,2])/(2*np.pi))
        states[:,6]=steer;states[:,8]=s;states[0]=x
        lower_cost=.15*float(np.mean((lateral-target_values)**2))+.02*float(np.mean(steer**2))-.2*end
        if candidates and lower_cost>=min(item[0] for item in candidates):continue
        # Reject using a subset first; all surviving candidates still
        # receive the full dense check. This cannot admit an unsafe path.
        coarse,radius=footprint.world_points(states[::8],c)
        coarse_distance=track.tree.query(coarse.reshape(-1,2))[0].reshape(coarse.shape[:-1])
        if np.max(coarse_distance)+radius+c.margin>track.width:
            d['geometry_rejected']+=1;continue
        if obstacle_tree is not None and np.min(obstacle_tree.query(coarse.reshape(-1,2))[0])-radius<c.margin+.06:
            d['geometry_rejected']+=1;continue
        points,radius=footprint.world_points(states,c)
        nearest=track.tree.query(points.reshape(-1,2))[0].reshape(points.shape[:-1])
        if np.any(np.max(nearest,axis=-1)+radius+c.margin>track.width):
            d['geometry_rejected']+=1;continue
        observed=np.min(field.clearance(points),axis=-1)-radius
        # Known returns reject hypotheses. Their absence never establishes
        # free space: only 'observed' decides the executable prefix.
        if obstacle_tree is not None:
            known=obstacle_tree.query(points.reshape(-1,2))[0].reshape(points.shape[:-1])
            if np.min(known)-radius<c.margin+.06:
                d['geometry_rejected']+=1;continue
        elif np.any(~np.isfinite(observed)|(observed<c.margin+.04)):
            d['geometry_rejected']+=1;continue
        bad=np.flatnonzero(~np.isfinite(observed)|(observed<c.margin+.04))
        stop=int(bad[0]) if len(bad) else len(states)
        if stop<2 or s[stop-1]-s0<.45:
            d['prefix_rejected']+=1;continue
        # Prefer substantial observable progress; retain an early detour
        # when centerline proposals collide with a known return farther on.
        score=.15*float(np.mean((lateral-target_values)**2))+.02*float(np.mean(steer**2))-.2*(s[stop-1]-s0)
        candidates.append((score,states,stop,float(np.min(observed[:stop])),side))
        if side!='legacy':break
    if not candidates:raise ValueError('no complete bypass proposal with observed prefix')
    _,states,stop,clear,side=min(candidates,key=lambda v:v[0])
    d['selected_gap_side']=side
    ref=LocalReference(states[:stop],track)
    ref.proposal_states=states;ref.complete_observed=stop==len(states)
    d.update(outcome='complete_observed' if ref.complete_observed else 'proposal_with_observed_prefix',
             selected_length_m=float(ref.progress[-1]-s0),proposal_length_m=float(states[-1,8]-s0),
             unobserved_suffix=not ref.complete_observed,min_observed_clearance=clear,
             merge_lateral=float(target(states[-1,8])))
    return ref


class CompletePlanner:
    """Reuse a route hypothesis only after rechecking it against the latest scan."""
    def __init__(self):self.proposal=None;self.driving_fallback=False

    @staticmethod
    def interior_returns(track,field):
        cloud=getattr(field,'obstacle_points',None)
        if cloud is None:return True  # No evidence for classifying returns.
        if not len(cloud):return False
        return bool(np.any(track.width-track.tree.query(cloud)[0]>.12))

    def observed_driving(self,track,field,x,c,reference,d,reason):
        ref=plan_reference(track,field,x,c,reference,d)
        d.update(planner='observed_driving_fallback',complete_bypass_found=False,fallback_reason=reason)
        self.driving_fallback=True
        return ref

    def plan(self,track,field,state,c,global_reference=None,diagnostics=None):
        d=diagnostics if diagnostics is not None else {}
        begin=time.perf_counter()
        try:
            return self._plan(track,field,state,c,global_reference,d)
        finally:
            d['reference_ms']=1000*(time.perf_counter()-begin)

    def _plan(self,track,field,state,c,global_reference=None,diagnostics=None):
        d=diagnostics if diagnostics is not None else {};x=np.asarray(state)
        interior=self.interior_returns(track,field)
        if self.driving_fallback and not interior:
            return self.observed_driving(track,field,x,c,global_reference,d,'no interior obstacle returns')
        self.driving_fallback=False
        if self.proposal is not None:
            old=self.proposal
            remaining=old[old[:,8]>x[8]+.01].copy()
            expected=np.array([np.interp(x[8],old[:,8],old[:,j]) for j in [0,1,2]])
            yaw_error=np.arctan2(np.sin(x[2]-expected[2]),np.cos(x[2]-expected[2]))
            if (len(remaining)>2 and remaining[-1,8]-x[8]>.75 and
                    np.linalg.norm(x[:2]-expected[:2])<.08 and abs(yaw_error)<.12):
                states=np.vstack([x,remaining]);points,radius=footprint.world_points(states,c)
                observed=np.min(field.clearance(points),axis=-1)-radius
                cloud=getattr(field,'obstacle_points',None)
                known_ok=cloud is not None and len(cloud)>0
                if known_ok:
                    known_ok=np.min(cKDTree(cloud).query(points.reshape(-1,2))[0])-radius>=c.margin+.06
                else:known_ok=bool(np.all(observed>=c.margin+.04))
                bad=np.flatnonzero(~np.isfinite(observed)|(observed<c.margin+.04));stop=int(bad[0]) if len(bad) else len(states)
                boundary_ok=np.max(track.tree.query(points[0])[0])+radius+c.margin<=track.width
                if boundary_ok and known_ok and stop>2 and states[stop-1,8]-x[8]>=.45:
                    ref=LocalReference(states[:stop],track);ref.proposal_states=states
                    ref.complete_observed=stop==len(states)
                    d.update(planner='complete_bypass',cached=True,outcome='complete_observed' if ref.complete_observed else 'proposal_with_observed_prefix',
                        selected_length_m=float(ref.progress[-1]-x[8]),proposal_length_m=float(states[-1,8]-x[8]),
                        unobserved_suffix=not ref.complete_observed)
                    return ref
        previous=self.proposal
        self.proposal=None
        try:ref=plan_complete(track,field,x,c,global_reference,d)
        except ValueError as exc:
            self.proposal=previous
            if not interior:
                return self.observed_driving(track,field,x,c,global_reference,d,str(exc))
            raise
        self.proposal=ref.proposal_states.copy();d['cached']=False
        return ref
