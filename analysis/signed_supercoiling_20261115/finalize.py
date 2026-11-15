"""Package already-verified evidence; no new numerical model evaluations."""
from datetime import datetime, timezone
import json
from pathlib import Path

from common import HERE, OUT, REPO, sha, write_json


def main():
    verified=json.loads((OUT/'verification.json').read_text())
    if verified['status']!='passed':
        raise ValueError('Numerical verification must pass before packaging')
    for relative,expected in verified['artifact_snapshot'].items():
        if sha(HERE/relative)!=expected:
            raise ValueError('Verified artifact changed: '+relative)
    receipts=[json.loads(p.read_text()) for p in (OUT/'commands').glob('*.json')]
    wall=sum(r['wall_seconds'] for r in receipts)
    if wall>1200 or any(r['timed_out'] for r in receipts):
        raise ValueError('Approved command cap exceeded')
    native=[r for i in range(8) for r in json.loads((OUT/f'archive_summary_{i:02d}.json').read_text())['inputs']]
    records=['.gitattributes','README.md','CONTINUE_HERE.md','LATEST_RESULTS.md','MATH_AGENT_HANDOFF_20261112.md',
        'docs/NUMERICAL_MATH_BRIEF_20261115.md','docs/NUMERICAL_MATH_APPROVAL_20261115.md',
        'docs/NUMERICAL_MATH_RESULTS_20261115.md','docs/SIGNED_SUPERCOILING_DERIVATIONS_20261115.md']
    bundle={str(p.relative_to(REPO)).replace('\\','/'):sha(p) for p in HERE.rglob('*')
            if p.is_file() and '__pycache__' not in p.parts and p.name!='completion.json'}
    bundle.update({p:sha(REPO/p) for p in records})
    scientific=['two_phase.py','closed_domain.py','localized_domain.py','localized_reference.py',
                'fast_closed_domain.py','localized_recording.py']
    result=dict(status='completed_bounded_study',created_utc=datetime.now(timezone.utc).isoformat(),
        approval_commit='e26d2d6a3f982d3df4d57ce7062c797190861497',
        numerical_evaluations=verified['forward_and_objective_evaluations'],evaluation_cap=25000,
        numerical_commands=len(receipts),summed_command_wall_seconds=wall,aggregate_cap_seconds=1200,
        maximum_command_wall_seconds=max(r['wall_seconds'] for r in receipts),per_command_cap_seconds=120,
        retained_failed_commands=sum(r['exit_code']!=0 for r in receipts),
        archived_shapes=128,native_inputs=native,new_markov_chains=0,
        previous_production_interaction='inconclusive; original gates unchanged',
        scientific_sources={p:sha(REPO/'Supercoiling'/p) for p in scientific},
        bundle_sha256=bundle,
        scope='Completed approved mathematics/deterministic study; no new sampler or biological validation.')
    write_json(OUT/'completion.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('bundle_sha256','native_inputs','scientific_sources')}))


if __name__=='__main__':
    main()
