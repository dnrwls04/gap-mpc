"""Gap width regression. Ground-truth gap sizes are evaluation labels only."""
import argparse
import contextlib
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import numpy as np
from scenario_sweep import run_case
from vehicle_profile import measured_config

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=ROOT/'runs/gap_targets_release')
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    snapshot = out/'source'
    snapshot.mkdir(exist_ok=True)
    hashes = {}
    for source in ROOT.glob('*.py'):
        data = source.read_bytes()
        (snapshot/source.name).write_bytes(data)
        hashes[source.name] = hashlib.sha256(data).hexdigest()
    from release_config import controller_config, solver_options
    cfg = controller_config()
    options = solver_options()
    cases = [(1.8,4.,0.), (2.1,2.5,0.), (2.1,4.,0.),
             (2.1,2.5,.3), (2.1,2.5,-.3), (2.1,None,0.),
             (1.68,4.,0.), (1.58,4.,0.), (1.2,2.5,0.), (2.1,1.,0.)]
    results = []
    for width,distance,offset in cases:
        with (out/f'{width}_{distance}_{offset}.log').open('w') as log, contextlib.redirect_stdout(log):
            result = run_case(width,distance,offset,out,15.,cfg_override=cfg,acados_options=options)
        key = result['case']
        feedback = json.loads((out/f'{key}_feedback.json').read_text())
        rows = np.loadtxt(out/f'{key}.csv',delimiter=',',skiprows=1)
        reference = [item['local'].get('reference_ms',0.) for item in feedback]
        replans = [item['local']['reference_ms'] for item in feedback if not item['local'].get('cached',False)]
        result.update(left_surface_gap_m=None if distance is None else width/2-offset-.24,
                      right_surface_gap_m=None if distance is None else width/2+offset-.24,
                      max_cycle_ms=float(rows[:,10].max()),
                      max_reference_ms=max(reference), p95_reference_ms=float(np.percentile(reference,95)),
                      replan_count=len(replans), max_replan_ms=max(replans,default=0.))
        results.append(result)
        (out/'summary.json').write_text(json.dumps(results,indent=2))
        print(json.dumps({k:v for k,v in result.items() if k!='config'}),flush=True)
    (out/'provenance.json').write_text(json.dumps(dict(source_sha256=hashes,acados_options=options,
        assumptions=['static straight walls and radius .24m circle; ideal 720-beam scans',
                     'measured provisional box; start at rest; speed cap 3m/s',
                     'ground truth used for evaluation only; execution uses observed scan field',
                     '10ms plant checks; compute latency not applied to plant',
                     'single synthetic trial per case; not hardware realtime evidence']),indent=2))


if __name__=='__main__':
    main()
