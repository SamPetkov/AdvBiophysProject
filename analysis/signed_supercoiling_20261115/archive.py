"""Read-only reflection and cyclic-orbit audit of 128 fixed archived shapes."""
import argparse
import io
import json
import sqlite3

import numpy as np

from common import OUT, PRODUCTION, sha, write_csv, write_json
from localized_reference import observe as reference
from localized_domain import observe as fast

STEPS = (51000,184000,317000,450000)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--batch', type=int, required=True, choices=range(8))
    args = parser.parse_args()
    manifest = json.loads((PRODUCTION/'manifest.json').read_text())
    analysis = json.loads((PRODUCTION/'analysis.json').read_text())
    expected = {r['file']:r['database_sha256'] for r in analysis['native_inputs']}
    selected = sorted(manifest['chains'], key=lambda r:r['file'])[args.batch*4:(args.batch+1)*4]
    if len(selected)!=4:
        raise ValueError('Expected exactly four authenticated chains per batch')
    geometry_rows, orbit_rows, inputs, failures = [], [], [], []
    maxima = dict(energy=0., writhe=0., lengths=0., torque=0., cyclic_energy=0., cyclic_profile=0.)

    def gate(name, residual, tolerance, source, step):
        residual = float(residual)
        maxima[name] = max(maxima[name], residual)
        if not np.isfinite(residual) or residual>tolerance:
            failures.append(dict(check=name,residual=residual,tolerance=tolerance,source=source,step=step))

    for row in selected:
        path = PRODUCTION/row['file']
        original_hash = sha(path)
        if original_hash != expected[row['file']]:
            raise ValueError('Native production database hash differs from authenticated analysis')
        connection = sqlite3.connect(path.resolve().as_uri()+'?mode=ro&immutable=1', uri=True)
        try:
            metadata, payload = connection.execute('SELECT metadata,payload FROM genesis WHERE id=1').fetchone()
            config = json.loads(metadata)
            with np.load(io.BytesIO(payload), allow_pickle=False) as native:
                A, C, natural = [native[key].copy() for key in ('A','C','natural')]
            if not np.all(natural==0) or config['warmup']!=50000 or config['target']!=450000:
                raise ValueError('Unexpected archived target or observation schedule')
            link = config['actual_link']
            n = config['vertices']
            for step in STEPS:
                payload, digest = connection.execute('SELECT payload,digest FROM chunks WHERE end_step=?',(step,)).fetchone()
                with np.load(io.BytesIO(payload), allow_pickle=False) as native:
                    positions = np.flatnonzero(native['frame_steps']==step)
                    if len(positions)!=1:
                        raise ValueError('Declared archived checkpoint is missing or duplicated')
                    p = native['frames'][positions[0]].copy()
                reflected = p*np.array([1.,1.,-1.])
                partner = None if link is None else -link
                r0, rm = reference(p,A,C,natural,link), reference(reflected,A,C,natural,partner)
                f0, fm = fast(p,A,C,natural,link), fast(reflected,A,C,natural,partner)
                energy_error = max(abs(r0['scalars'][1]-rm['scalars'][1]),
                                   abs(f0['scalars'][1]-fm['scalars'][1]),
                                   np.max(abs(r0['scalars'][1:3]-f0['scalars'][1:3])),
                                   np.max(abs(rm['scalars'][1:3]-fm['scalars'][1:3])),
                                   abs(r0['twist_energy']-rm['twist_energy']))
                writhe_error = max(abs(r0['scalars'][0]+rm['scalars'][0]),
                                   abs(f0['scalars'][0]+fm['scalars'][0]),
                                   abs(r0['scalars'][0]-f0['scalars'][0]),abs(rm['scalars'][0]-fm['scalars'][0]))
                length_error = max(np.max(abs(r0['quarter_chords']-rm['quarter_chords'])),
                                   np.max(abs(r0['half_chords']-rm['half_chords'])),
                                   np.max(abs(r0['quarter_chords']-f0['quarter'])),
                                   abs(r0['scalars'][3]-rm['scalars'][3]),
                                   abs(r0['clearance']-rm['clearance']))
                torque_error = max(abs(r0['torque_over_kbt']+rm['torque_over_kbt']),
                                   abs(f0['torque_over_kbt']+fm['torque_over_kbt']),
                                   abs(r0['torque_over_kbt']-f0['torque_over_kbt']))
                for name,error,tol in [('energy',energy_error,1e-9),('writhe',writhe_error,1e-10),
                                       ('lengths',length_error,1e-10),('torque',torque_error,1e-9)]:
                    gate(name,error,tol,row['file'],step)

                edges = np.roll(p,-1,axis=0)-p
                lengths = np.linalg.norm(edges,axis=1)
                tangent = edges/lengths[:,None]
                cos = np.clip(np.sum(np.roll(tangent,1,axis=0)*tangent,axis=1),-1.,1.)
                local = (1.-cos)/(.5*(lengths+np.roll(lengths,1)))
                Abar = .5*(A+np.roll(A,1))
                bend = np.array([np.dot(Abar,np.roll(local,-k)) for k in range(n)])
                quarter = r0['quarter_chords']
                weights = np.exp(-(bend-bend.min()))
                weights /= weights.sum()
                accepted = np.exp(np.minimum(0.,bend[0]-bend))
                conditional_mean = float(weights@quarter)
                conditional_opposite = float(weights@np.roll(quarter,-n//2))
                cyclic_energy_error = 0.
                cyclic_profile_error = 0.
                for k in (0,1,n//4,n-1):
                    shifted = np.roll(p,-k,axis=0)
                    observed = fast(shifted,A,C,natural,link)
                    cyclic_energy_error = max(cyclic_energy_error,
                        abs(observed['scalars'][2]-bend[k]),
                        abs(observed['twist_energy']-f0['twist_energy']))
                    cyclic_profile_error = max(cyclic_profile_error,
                        float(np.max(abs(observed['quarter']-np.roll(quarter,-k)))),
                        abs(observed['scalars'][3]-f0['scalars'][3]),
                        abs(observed['scalars'][0]-f0['scalars'][0]))
                gate('cyclic_energy',cyclic_energy_error,1e-9,row['file'],step)
                gate('cyclic_profile',cyclic_profile_error,1e-10,row['file'],step)
                geometry_rows.append(dict(source=row['file'],vertices=n,condition=config['condition'],
                    step=step,xyz_sha256=__import__('hashlib').sha256(p.tobytes()).hexdigest(),chunk_digest=digest,
                    actual_link='relaxed' if link is None else link,
                    writhe=r0['scalars'][0],rg_L=r0['scalars'][3],
                    energy_reflection_error_kbt=energy_error,writhe_error_turns=writhe_error,
                    geometric_error_L=length_error,torque_error_over_kbt=torque_error,
                    cyclic_energy_error_kbt=cyclic_energy_error,cyclic_profile_error=cyclic_profile_error,
                    raw_patch_chord_L=quarter[0],weighted_orbit_patch_chord_L=conditional_mean,
                    unweighted_orbit_patch_chord_L=float(quarter.mean()),
                    raw_opposite_chord_L=quarter[n//2],weighted_orbit_opposite_chord_L=conditional_opposite,
                    conditional_orbit_variance_L2=float(weights@((quarter-conditional_mean)**2)),
                    orbit_weight_effective_count=float(1./(weights@weights)),
                    mean_uniform_shift_acceptance=float(accepted.mean()),
                    mean_nonzero_shift_acceptance=float(accepted[1:].mean()),
                    homogeneous_weight_deviation=float(np.max(abs(weights-1/n))) if config['condition'].startswith('bare') else '',
                    bending_span_kbt=float(np.ptp(bend))))
                for k in range(n):
                    orbit_rows.append(dict(source=row['file'],step=step,vertices=n,condition=config['condition'],
                        shift=k,bending_kbt=float(bend[k]),delta_bending_kbt=float(bend[k]-bend[0]),
                        conditional_weight=float(weights[k]),metropolis_acceptance=float(accepted[k]),
                        patch_chord_L=float(quarter[k]),opposite_chord_L=float(quarter[(n//2+k)%n])))
        finally:
            connection.close()
        after_hash = sha(path)
        if after_hash!=original_hash:
            raise ValueError('A read-only input changed during analysis')
        inputs.append(dict(file=row['file'],database_sha256=original_hash,
                           hash_unchanged=True,selected_steps=list(STEPS)))
    write_csv(OUT/f'archived_geometries_{args.batch:02d}.csv',geometry_rows)
    write_csv(OUT/f'cyclic_orbits_{args.batch:02d}.csv',orbit_rows)
    result = dict(batch=args.batch,status='passed' if not failures else 'failed_validation',
                  geometries=len(geometry_rows),orbit_rows=len(orbit_rows),inputs=inputs,
                  max_residuals=maxima,failures=failures,
                  manifest_sha256=sha(PRODUCTION/'manifest.json'),
                  original_analysis_sha256=sha(PRODUCTION/'analysis.json'),
                  scope='Deterministic archive identities; not independent samples or mixing performance.')
    write_json(OUT/f'archive_summary_{args.batch:02d}.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('inputs','scope')}))
    if failures:
        raise SystemExit(1)


if __name__=='__main__':
    main()
