"""Experimental scan-checked kinematic beam search, not a safety certificate."""
import numpy as np
import footprint
from scipy.spatial import cKDTree

class LocalReference:
    def __init__(self,states,track):
        self.states=np.asarray(states)
        self.progress=self.states[:,8]
        normals=track.normal(self.progress)
        self.offsets=np.sum((self.states[:,:2]-track.point(self.progress))*normals,axis=1)
    def lateral(self,s):return np.interp(s,self.progress,self.offsets)
    def heading(self,s):return np.interp(s,self.progress,np.unwrap(self.states[:,2]))


def plan_reference_scalar(track,field,state,c,global_reference=None,diagnostics=None):
    """Search up to 4m ahead with bounded steering and sampled body clearance.

    Uses 0.1m primitives, checked every 0.02m, at a nominal 0.5m/s. Speed,
    tire dynamics and stopping remain MPCC/validator responsibilities.
    Returns the longest surviving prefix when occlusion blocks further search.
    """
    state=np.asarray(state,float).copy()
    feedback=diagnostics if diagnostics is not None else {}
    feedback.update(required_scan_clearance=float(c.margin+.02),layers=[],selected_length_m=0.)
    # Exact fast path for Track.project's sampled nearest point. If the global
    # nearest sample is outside the permitted progress window, use local search.
    if hasattr(track,'xy'):
        tree=cKDTree(track.xy)
        def project(points,previous):
            points=np.asarray(points);previous=np.broadcast_to(previous,points.shape[:-1])
            _,idx=tree.query(points.reshape(-1,2))
            base=track.samples[idx].reshape(previous.shape)
            result=base+track.length*np.round((previous-base)/track.length)
            bad=np.abs(result-previous)>=3.
            if np.any(bad):result[bad]=track.project(points[bad],previous[bad])
            return result
    else:project=track.project
    beam=[(0.,[state])];best=None
    for depth in range(40):
        candidates=[]
        layer=dict(depth=depth,attempted=0,progress_rejected=0,scan_rejected=0,
                   track_rejected=0,nonfinite_rejected=0,accepted=0,
                   best_min_scan_clearance=None,best_track_slack=None)
        feedback['layers'].append(layer)
        for score,path in beam:
            start=path[-1]
            for steering in np.clip(start[6]+np.array([-1.,0.,1.])*min(.15,.2*c.steer_rate),-c.steer_max,c.steer_max):
                layer['attempted']+=1
                x=start.copy();samples=[]
                # Smoothly change steering within the primitive.
                for j in range(5):
                    delta=start[6]+(steering-start[6])*(j+1)/5
                    beta=np.arctan(c.lr/(c.lf+c.lr)*np.tan(delta))
                    turn=np.cos(beta)*np.tan(delta)/(c.lf+c.lr)
                    direction=x[2]+beta+.01*turn
                    x[:2]+=.02*np.array([np.cos(direction),np.sin(direction)])
                    x[2]+=.02*turn;x[6]=delta
                    samples.append(x.copy())
                samples=np.asarray(samples)
                ss=project(samples[:,:2],np.full(len(samples),start[8]))
                if ss[-1]<=start[8]+.01:
                    layer['progress_rejected']+=1;continue
                normals=track.normal(ss)
                lateral=np.sum((samples[:,:2]-track.point(ss))*normals,axis=1)
                if c.footprint=='box':
                    clear=footprint.clearance(samples,field,c)
                    points,radius=footprint.world_points(samples,c)
                    ps=project(points,np.broadcast_to(ss[:,None],points.shape[:-1]))
                    distance=np.max(np.linalg.norm(points-track.point(ps),axis=-1),axis=-1)+radius
                else:
                    clear=field.clearance(samples[:,:2])-c.body_radius
                    distance=np.linalg.norm(samples[:,:2]-track.point(ss),axis=-1)+c.body_radius
                finite=bool(np.isfinite(clear).all() and np.isfinite(distance).all())
                scan_bad=bool(np.any(clear<c.margin+.02))
                track_bad=bool(np.any(distance+c.margin>track.width))
                layer['nonfinite_rejected']+=int(not finite)
                layer['scan_rejected']+=int(scan_bad)
                layer['track_rejected']+=int(track_bad)
                if finite:
                    minimum=float(np.min(clear));slack=float(np.min(track.width-distance-c.margin))
                    if layer['best_min_scan_clearance'] is None or minimum>layer['best_min_scan_clearance']:
                        layer['best_min_scan_clearance']=minimum
                        layer['best_scan_candidate_worst_pose']=samples[int(np.argmin(clear)),:3].tolist()
                    layer['best_track_slack']=max(slack,layer['best_track_slack']) if layer['best_track_slack'] is not None else slack
                if not finite or scan_bad or track_bad:continue
                layer['accepted']+=1
                x[8]=ss[-1]
                target=0. if global_reference is None else float(global_reference.lateral(x[8]))
                cost=score+.1*(lateral[-1]-target)**2+.02*steering**2+.1*(steering-start[6])**2
                candidates.append((cost,path+[x.copy()]))
        if not candidates:break
        # Keep geometrically distinct alternatives rather than identical seeds.
        unique={}
        for candidate in sorted(candidates,key=lambda item:item[0]):
            x=candidate[1][-1];key=tuple(np.round(x[[0,1,2,6]]/[.04,.04,.04,.04]).astype(int))
            if key not in unique:unique[key]=candidate
        beam=list(unique.values())[:8]
        best=min(beam,key=lambda item:item[0])
    feedback['selected_length_m']=0. if best is None else .1*(len(best[1])-1)
    feedback['outcome']='too_short' if best is None or len(best[1])<4 else 'reference_found'
    if best is None or len(best[1])<4:raise ValueError('no reachable local reference')
    return LocalReference(best[1],track)


def plan_reference(track,field,state,c,global_reference=None,diagnostics=None):
    """Same beam search as plan_reference_scalar, batched across each depth.

    Candidate order, primitive integration, 2cm collision samples, all footprint
    discs, progress restriction, costs and beam pruning are preserved. Batching
    reduces Python/NumPy/SciPy boundary crossings, not the search or validation.
    """
    state=np.asarray(state,float).copy()
    feedback=diagnostics if diagnostics is not None else {}
    feedback.update(required_scan_clearance=float(c.margin+.02),layers=[],selected_length_m=0.)
    if hasattr(track,'xy'):
        tree=track.tree if hasattr(track,'tree') else cKDTree(track.xy)
        def project(points,previous):
            points=np.asarray(points);previous=np.broadcast_to(previous,points.shape[:-1])
            _,idx=tree.query(points.reshape(-1,2))
            base=track.samples[idx].reshape(previous.shape)
            result=base+track.length*np.round((previous-base)/track.length)
            bad=np.abs(result-previous)>=3.
            if np.any(bad):result[bad]=track.project(points[bad],previous[bad])
            return result
    else:project=track.project
    beam=[(0.,[state])];best=None
    for depth in range(40):
        # Preserve parent-major, negative/zero/positive action order, including
        # duplicate clipped steering actions, for identical tie/beam behavior.
        starts=np.repeat(np.asarray([path[-1] for _,path in beam]),3,axis=0)
        steering=np.clip(starts[:,6]+np.tile([-1.,0.,1.],len(beam))*min(.15,.2*c.steer_rate),-c.steer_max,c.steer_max)
        native=getattr(track,'native_geometry',None)
        if native is not None:
            samples=native.integrate(starts,steering,c.lf,c.lr);x=samples[:,-1,:].copy()
        else:
            x=starts.copy();samples=np.empty((len(x),5,9))
            for j in range(5):
                delta=starts[:,6]+(steering-starts[:,6])*(j+1)/5
                beta=np.arctan(c.lr/(c.lf+c.lr)*np.tan(delta))
                turn=np.cos(beta)*np.tan(delta)/(c.lf+c.lr)
                direction=x[:,2]+beta+.01*turn
                x[:,:2]+=.02*np.stack([np.cos(direction),np.sin(direction)],axis=-1)
                x[:,2]+=.02*turn;x[:,6]=delta;samples[:,j]=x
        ss=project(samples[:,:,:2],starts[:,8,None])
        progress_bad=ss[:,-1]<=starts[:,8]+.01
        layer=dict(depth=depth,attempted=len(x),progress_rejected=int(np.sum(progress_bad)),
                   scan_rejected=0,track_rejected=0,nonfinite_rejected=0,accepted=0,
                   best_min_scan_clearance=None,best_track_slack=None)
        feedback['layers'].append(layer)
        indices=np.flatnonzero(~progress_bad);candidates=[]
        if len(indices):
            subset=samples[indices];progress=ss[indices]
            centers=track.point(progress)
            lateral=np.sum((subset[:,:,:2]-centers)*track.normal(progress),axis=-1)
            if c.footprint=='box':
                # Saturation often makes two actions from the same parent
                # identical. Evaluate their geometry once, then restore every
                # candidate in its original order (including diagnostics).
                _,representative,inverse=np.unique(np.c_[starts[indices],steering[indices]],
                    axis=0,return_index=True,return_inverse=True)
                points,radius=footprint.world_points(subset[representative],c)
                native=getattr(track,'native_geometry',None)
                if native is not None and native.supports(field):
                    clear_unique,distance_unique=native.evaluate(points,progress[representative],radius,field,project)
                else:
                    clear_unique=np.min(field.clearance(points),axis=-1)-radius
                    projected=project(points,progress[representative,:,None])
                    distance_unique=np.max(np.linalg.norm(points-track.point(projected),axis=-1),axis=-1)+radius
                clear=clear_unique[inverse];distance=distance_unique[inverse]
            else:
                clear=field.clearance(subset[:,:,:2])-c.body_radius
                distance=np.linalg.norm(subset[:,:,:2]-centers,axis=-1)+c.body_radius
            finite=np.isfinite(clear).all(axis=1)&np.isfinite(distance).all(axis=1)
            scan_bad=np.any(clear<c.margin+.02,axis=1)
            track_bad=np.any(distance+c.margin>track.width,axis=1)
            layer['nonfinite_rejected']=int(np.sum(~finite))
            layer['scan_rejected']=int(np.sum(scan_bad));layer['track_rejected']=int(np.sum(track_bad))
            minimums=np.min(clear,axis=1)
            slacks=np.min(track.width-distance-c.margin,axis=1)
            worst=np.argmin(clear,axis=1)
            targets=np.zeros(len(indices)) if global_reference is None else global_reference.lateral(progress[:,-1])
            for k,i in enumerate(indices):
                if finite[k]:
                    minimum=float(minimums[k]);slack=float(slacks[k])
                    if layer['best_min_scan_clearance'] is None or minimum>layer['best_min_scan_clearance']:
                        layer['best_min_scan_clearance']=minimum
                        layer['best_scan_candidate_worst_pose']=subset[k,int(worst[k]),:3].tolist()
                    layer['best_track_slack']=max(slack,layer['best_track_slack']) if layer['best_track_slack'] is not None else slack
                if not finite[k] or scan_bad[k] or track_bad[k]:continue
                layer['accepted']+=1
                score,path=beam[i//3];endpoint=x[i].copy();endpoint[8]=progress[k,-1]
                target=float(targets[k])
                cost=score+.1*(lateral[k,-1]-target)**2+.02*steering[i]**2+.1*(steering[i]-starts[i,6])**2
                candidates.append((cost,path+[endpoint]))
        if not candidates:break
        unique={}
        ordered=sorted(candidates,key=lambda item:item[0])
        endpoints=np.asarray([candidate[1][-1] for candidate in ordered])
        keys=np.round(endpoints[:,[0,1,2,6]]/.04).astype(int)
        for candidate,key_array in zip(ordered,keys):
            key=tuple(key_array)
            if key not in unique:unique[key]=candidate
        beam=list(unique.values())[:8]
        best=min(beam,key=lambda item:item[0])
    feedback['selected_length_m']=0. if best is None else .1*(len(best[1])-1)
    feedback['outcome']='too_short' if best is None or len(best[1])<4 else 'reference_found'
    if best is None or len(best[1])<4:raise ValueError('no reachable local reference')
    return LocalReference(best[1],track)
