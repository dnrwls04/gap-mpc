"""Sensor-in-loop synthetic static-obstacle experiment. No ROS outputs."""
import argparse
from collections import Counter
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import sys
import platform
import time
import numpy as np
from mpcc_controller import Config, Track, MPCC
from vehicle_profile import measured_config, MEASUREMENTS, ASSUMPTIONS

ROOT=Path(__file__).resolve().parent
from simulation import World, ScanField as BaseScanField, advance_gate

from cached_scan_field import ScanField


def run(name,obstacles,offset,out,max_seconds=60,solver="acados",cfg=None,observed_space=False,world_override=None,field_extent=10.,acados_options=None):
    from release_config import controller_config, solver_options
    from acados_controller import AcadosMPCC
    if solver != 'acados' or observed_space:
        raise ValueError('Only acados with current-scan validation is supported')
    world=World(name,obstacles) if world_override is None else world_override
    cfg=controller_config() if cfg is None else cfg;track=Track(world.center[::6],world.width)
    ctl=AcadosMPCC(track,cfg,**(solver_options() if acados_options is None else acados_options))
    state=np.zeros(9);state[:3]=world.start[:3]
    state[:2]+=offset*track.normal(0)
    gate=0
    rows=[];feedback=[];violations=[];statuses=Counter();failures=Counter();min_clear=np.inf;stopped=0;reason='timeout';snapshots=[]
    for k in range(round(max_seconds/cfg.dt)):
        scan=world.scan(state)
        begin=time.perf_counter()
        field=ScanField(state,*scan,extent_limit=field_extent)
        result=ctl.plan(state,field)
        total_ms=1000*(time.perf_counter()-begin)
        violations.append(ctl.last_violation)
        feedback.append(dict(t=k*cfg.dt,state=state.tolist(),status=result['status'],
                             failure=result.get('failure'),solver_status=result['solver_status'],
                             local_planner=ctl.last_planner_feedback,solver_seed=ctl.last_seed,
                             solver_iterations=ctl.solver.stats().get('iterations') if ctl.last_solve_ms else None,
                             observed_space=None))
        statuses[result['status']]+=1
        if 'failure' in result:failures[result['failure']+' / '+result['solver_status']]+=1
        if k%5==0:
            snapshots.append(dict(t=k*cfg.dt,trajectory=result['trajectory'][:cfg.steps+1].tolist(),
                corridor=None if result['corridor'] is None else result['corridor'].tolist()))
        u=result['controls'][0]
        before=state[:2].copy()
        for _ in range(round(cfg.dt/.01)):
            state=np.array(ctl.fine(state,u)).ravel()
            if state[3]<0:state[3]=0;state[7]=0
            # Independent ground-truth circumscribed body check at 10 ms.
            clear=float(ctl.geometry(state,world)[0])
            min_clear=min(min_clear,clear)
            if clear<=0:reason='collision';break
        state[8]=track.project(state[:2],state[8])
        gate=int(advance_gate(before[None],state[None,:2],np.array([gate]),world.gates)[0])
        rows.append([ (k+1)*cfg.dt,*state,*u,total_ms,clear,int(result['status']=='optimized'),ctl.last_solve_ms,ctl.last_core_solve_ms])
        if reason=='collision':break
        if gate>=len(world.gates):reason='lap_complete';break
        stopped=stopped+1 if state[3]<.04 else 0
        if stopped>=30:reason='stalled';break
    rows=np.asarray(rows);key=f'{name}_{"obstacles" if obstacles else "clear"}_{offset:+.2f}'
    record=dict(case=key,solver_settings=getattr(ctl,'solver_settings',None),field_extent=field_extent,observed_space=observed_space,solver=solver,config=asdict(cfg),track=name,obstacles=obstacles,offset=offset,reason=reason,
        gates_passed=gate,total_gates=len(world.gates),time_s=float(rows[-1,0]),progress=float(state[8]/track.length),min_clearance=float(min_clear),
        max_speed=float(rows[:,4].max()),mean_compute_ms=float(rows[:,13].mean()),
        p95_compute_ms=float(np.percentile(rows[:,13],95)),max_compute_ms=float(rows[:,13].max()),
        mean_solve_ms=float(rows[:,16].mean()),p95_solve_ms=float(np.percentile(rows[:,16],95)),
        mean_core_solve_ms=float(rows[:,17].mean()),over_100ms=int(np.sum(rows[:,13]>100)),steps=len(rows),statuses=dict(statuses),failures=dict(failures),solver_max_violation=violations)
    out.mkdir(parents=True,exist_ok=True)
    np.savetxt(out/f'{key}.csv',rows,delimiter=',',comments='',header='t,x,y,yaw,vx,vy,r,delta,a,s,jerk,steer_rate,progress_rate,compute_ms,clearance,optimized,solve_ms,core_solve_ms')
    (out/f'{key}.json').write_text(json.dumps(record,indent=2))
    (out/f'{key}_feedback.json').write_text(json.dumps(feedback,indent=2))
    (out/f'{key}_plans.json').write_text(json.dumps(snapshots))
    print(json.dumps(record),flush=True);return record


def plot(out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,3,figsize=(14,8),layout='constrained')
    for ax,(name,obs) in zip(axes.flat,[(n,o) for o in [False,True] for n in ['oval','tight','winding']]):
        world=World(name,obs)
        ax.plot(*world.inner.T,color='.5');ax.plot(*world.outer.T,color='.5')
        ax.plot(*world.center.T,'--',color='.8',lw=.7)
        for ox,oy,r in world.obstacles:ax.add_patch(plt.Circle((ox,oy),r,color='tomato'))
        for file in sorted(out.glob(f'{name}_{"obstacles" if obs else "clear"}_*.csv')):
            data=np.loadtxt(file,delimiter=',',skiprows=1,ndmin=2)
            rec=json.loads(file.with_suffix('.json').read_text())
            ax.plot(data[:,1],data[:,2],label=f'{rec["offset"]:+.2f}m: {rec["reason"]}')
            if rec['reason']!='lap_complete':ax.plot(*data[-1,1:3],'rx')
        ax.set_title(f'{name} / {"static obstacles" if obs else "clear"}')
        ax.set_aspect('equal')
        if ax.lines and ax.get_legend_handles_labels()[0]:ax.legend(fontsize=6)
    fig.suptitle('Gap-guided nonlinear MPCC | ideal 360-degree LiDAR | matched dynamic model')
    fig.savefig(out/'trajectories.png',dpi=140);plt.close(fig)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--tracks',nargs='+',default=['oval','tight','winding'])
    ap.add_argument('--offsets',nargs='+',type=float,default=[0.]);ap.add_argument('--output',type=Path,default=None)
    ap.add_argument('--max-seconds',type=float,default=60.);ap.add_argument('--plot-only',action='store_true')
    args=ap.parse_args()
    from release_config import controller_config
    cfg=controller_config()
    if args.output is None:args.output=ROOT/'runs/benchmark'
    if not args.plot_only:
        args.output.mkdir(parents=True,exist_ok=True)
        sources=list(ROOT.glob('*.py'))
        source_hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
        snapshot=args.output/'source';snapshot.mkdir(exist_ok=True)
        for p in sources:
            name=p.name
            (snapshot/name).write_bytes(p.read_bytes())
        results=[run(n,o,d,args.output,args.max_seconds,cfg=cfg) for n in args.tracks for o in [False,True] for d in args.offsets]
        (args.output/'summary.json').write_text(json.dumps(results,indent=2))
        assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in source_hashes.items()), 'source changed during benchmark'
        provenance=dict(observed_space=False,solver='acados',config=asdict(cfg),vehicle='measured',source_sha256=source_hashes,python=platform.python_version(),
            system=platform.platform(),
            assumptions=['static obstacles','ideal 360deg 720-beam 8m scan','exact pose','synthetic centerline provided',
                         'matched dynamic model with 10ms plant step','offline simulation: solver delay NOT applied to plant',
                         'host timing, not NUC','no controller baseline comparison'])
        provenance.update(vehicle_measurements=MEASUREMENTS,vehicle_assumptions=ASSUMPTIONS)
        import acados_template, casadi
        source=Path(acados_template.__file__).resolve().parents[3]
        provenance.update(acados_commit=(source/'lib'/'git_commit_hash').read_text().strip(),casadi=casadi.__version__)
        (args.output/'provenance.json').write_text(json.dumps(provenance,indent=2))
    plot(args.output)
