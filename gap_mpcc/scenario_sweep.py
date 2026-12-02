"""Factorial straight-corridor experiment; analytic ideal scans, no ROS outputs."""
import argparse
from collections import Counter
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import time
import numpy as np
from cached_scan_field import ScanField
from mpcc_controller import Track
from vehicle_profile import measured_config
from acados_controller import AcadosMPCC


class CorridorWorld:
    def __init__(self, width, distance, offset=0., radius=.24):
        self.width = width/2
        self.obstacle = None if distance is None else np.array([distance, offset, radius])
        self.angles = np.linspace(-np.pi, np.pi, 720, endpoint=False)

    def clearance(self, points):
        points = np.asarray(points)
        clear = self.width - np.abs(points[..., 1])
        if self.obstacle is not None:
            clear = np.minimum(clear, np.linalg.norm(points-self.obstacle[:2], axis=-1)-self.obstacle[2])
        return clear

    def scan(self, state):
        a = self.angles + state[2]
        directions = np.c_[np.cos(a), np.sin(a)]
        dy = directions[:, 1]
        ranges = np.full(len(a), 8.)
        for wall in [-self.width, self.width]:
            t = np.divide(wall-state[1], dy, out=np.full(len(a), np.inf), where=np.abs(dy)>1e-12)
            ranges = np.minimum(ranges, np.where(t>0, t, np.inf))
        if self.obstacle is not None:
            relative = np.asarray(state[:2])-self.obstacle[:2]
            b = directions@relative
            discriminant = b*b - (relative@relative-self.obstacle[2]**2)
            t = -b - np.sqrt(np.maximum(discriminant, 0.))
            ranges = np.minimum(ranges, np.where((discriminant>=0)&(t>0), t, np.inf))
        return self.angles, ranges, 8.


def straight_track(width):
    # Remote stadium closure only supplies the periodic reference representation.
    # All evaluated poses remain on the straight part; world walls are y=+/-w/2.
    front = np.c_[np.arange(0., 15., .15), np.zeros(100)]
    t = np.linspace(-np.pi/2, np.pi/2, 64, endpoint=False)
    right = np.c_[15+3*np.cos(t), 3+3*np.sin(t)]
    back_x = np.arange(15., -10., -.15)
    back = np.c_[back_x, np.full(len(back_x), 6.)]
    t = np.linspace(np.pi/2, 3*np.pi/2, 64, endpoint=False)
    left = np.c_[-10+3*np.cos(t), 3+3*np.sin(t)]
    end_x = np.arange(-10., 0., .15)
    return Track(np.vstack([front, right, back, left, np.c_[end_x, np.zeros(len(end_x))]]), width/2)


def run_case(width, distance, offset, out, seconds=10., offline_no_deadline=False,cfg_override=None,acados_options=None):
    key = f'w{width:.1f}_d{distance if distance is not None else "clear"}_e{offset:.1f}'
    world = CorridorWorld(width, distance, offset)
    track = straight_track(width)
    cfg = replace(measured_config(), local_reference=True, global_reference=False)
    if cfg_override is not None:cfg=cfg_override
    if offline_no_deadline:
        cfg = replace(cfg, accept_wall_time=1.e6)
    ctl = AcadosMPCC(track, cfg,**(acados_options or {}))
    state = np.zeros(9)
    statuses, failures = Counter(), Counter()
    feedback, rows = [], []
    stopped = 0
    outcome = 'time_limit'
    passed = False
    minimum = float('inf')
    for k in range(round(seconds/cfg.dt)):
        begin = time.perf_counter()
        field = ScanField(state, *world.scan(state))
        result = ctl.plan(state, field)
        milliseconds = (time.perf_counter()-begin)*1000
        statuses[result['status']] += 1
        if result.get('failure'):
            failures[result['failure']+' / '+result['solver_status']] += 1
        feedback.append(dict(t=k*cfg.dt, failure=result.get('failure'), solver=result['solver_status'],
                             solve_ms=ctl.last_solve_ms, core_solve_ms=ctl.last_core_solve_ms,
                             local=ctl.last_planner_feedback))
        for _ in range(round(cfg.dt/.01)):
            state = np.asarray(ctl.fine(state, result['controls'][0])).ravel()
            if state[3]<0:
                state[3]=0.; state[7]=0.
            clear = float(ctl.geometry(state, world)[0])
            minimum = min(minimum, clear)
            if clear<=0:
                outcome='collision'; break
        state[8] = track.project(state[:2], state[8])
        rows.append([ (k+1)*cfg.dt, *state, milliseconds, clear ])
        if outcome=='collision': break
        if distance is None:
            if state[0]>=5.:
                outcome='clear_5m'; break
        else:
            # Conservative all-orientation rear extent for the passage criterion.
            passed |= bool(state[0]-cfg.body_radius > distance+.24)
            if passed and abs(state[1])<.15 and abs(state[2])<.15:
                outcome='passed_and_returned'; break
        stopped = stopped+1 if state[3]<.04 else 0
        if stopped>=30:
            outcome='stalled'; break
    rows = np.asarray(rows)
    record = dict(case=key, offline_no_deadline=offline_no_deadline, width_m=width, distance_to_center_m=distance,
                  obstacle_offset_m=offset, radius_m=.24,
                  widest_side_gap_m=None if distance is None else width/2+abs(offset)-.24,
                  nominal_lateral_shift_m=None if distance is None else max(0.,.24+cfg.body_width/2+cfg.margin-abs(offset)),
                  outcome=outcome, passed_obstacle=passed, elapsed_s=rows[-1,0],
                  final_x_m=state[0], max_speed_mps=rows[:,4].max(), min_clearance_m=minimum,
                  mean_cycle_ms=rows[:,10].mean(), p95_cycle_ms=np.percentile(rows[:,10],95),
                  statuses=dict(statuses), failures=dict(failures), config=asdict(cfg))
    (out/f'{key}.json').write_text(json.dumps(record, indent=2))
    (out/f'{key}_feedback.json').write_text(json.dumps(feedback))
    np.savetxt(out/f'{key}.csv',rows,delimiter=',',header='t,x,y,yaw,vx,vy,r,delta,a,s,compute_ms,clearance',comments='')
    print(json.dumps({k:record[k] for k in ['case','outcome','passed_obstacle','final_x_m','max_speed_mps','failures']}),flush=True)
    return record


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,default=Path('runs/scenario_sweep'))
    parser.add_argument('--seconds',type=float,default=10.)
    parser.add_argument('--offline-no-deadline',action='store_true',help='Diagnostic only: bypass wall-time acceptance, preserve all other checks')
    parser.add_argument('--extra-only',action='store_true',help='Append far-center and nonblocking-side controls to existing results')
    args=parser.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    sources={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(__file__).parent.glob('*.py')}
    snapshot=args.output/('source_extra' if args.extra_only else 'source'); snapshot.mkdir(exist_ok=True)
    for p in Path(__file__).parent.glob('*.py'):
        (snapshot/p.name).write_bytes(p.read_bytes())
    results=json.loads((args.output/'summary.json').read_text()) if args.extra_only else []
    cases=([(2.1,6.,0.),(2.1,2.5,.6)] if args.extra_only else
           [(w,d,e) for w in [1.2,2.1] for d,e in
            [(None,0.)]+[(d,e) for d in [1.,2.5,4.] for e in [0.,.3]]])
    for width,distance,offset in cases:
        results.append(run_case(width,distance,offset,args.output,args.seconds,args.offline_no_deadline))
        (args.output/'summary.json').write_text(json.dumps(results,indent=2))
    (args.output/('provenance_extra.json' if args.extra_only else 'provenance.json')).write_text(json.dumps(dict(source_sha256=sources,
        assumptions=['straight infinite corridor; remote periodic reference closure',
                     'ideal analytic 360-degree 720-beam 8m scans; differs from old raster simulator',
                     'static circle radius .24m; exact pose; start at rest; matched dynamic plant',
                     'local reference on; global reference off (straight centerline); history off; measured profile',
                     '10ms collision checks; compute delay not applied to plant; host timing, single trial'],
        seconds=args.seconds, extra_only=args.extra_only, offline_no_deadline=args.offline_no_deadline),indent=2))


if __name__=='__main__': main()
