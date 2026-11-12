"""Cost a proposed fixed sampling study from the authenticated Stage 1 pilot.

This does not execute the proposed study. Tiny, warm-cache timings provide
planning estimates rather than guarantees about long-run sterics or storage.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def summarize(stage, output):
    if output.exists():
        raise FileExistsError('Choose a new cost output')
    record = json.loads((stage/'receipt.json').read_text())
    pilot = json.loads((stage/'pilot/receipt.json').read_text())
    audit = json.loads((stage/'verification.json').read_text())
    if (record['status'] != 'completed_stage1' or not audit['passed'] or
        sha(stage/'pilot/receipt.json') != record['pilot_receipt_sha256'] or
        sha(stage/'verification.json') != record['verification_sha256'] or
        audit['pilot_receipt_sha256'] != record['pilot_receipt_sha256']):
        raise ValueError('Stage 1 evidence differs')
    groups = []
    for n in [48, 96]:
        rows = [r for r in pilot['runs'] if r['vertices'] == n]
        if len(rows) != 4 or any(r['proposals_completed'] != 200 for r in rows):
            raise ValueError('Expected the frozen four-condition pilot at each mesh')
        measured = max((r['target_function_wall_seconds']-r['jit_and_zero_proposal_startup_seconds'])/200 for r in rows)
        maximum_block = 1000*math.floor((520-30)/(2.5*measured)/1000)
        if maximum_block < 1000:
            raise ValueError('No supported planning block')
        requested = 450000
        blocks = math.ceil(requested/maximum_block)
        if requested % blocks:
            raise ValueError('Use a separately reviewed fixed schedule')
        block = requested//blocks
        if block % 1000:
            raise ValueError('Planning blocks must align to the 1000-proposal checkpoint grid')
        projection = 30+2.5*measured*block
        if projection > 520:
            raise ValueError('Planning projection exceeds its gate')
        groups.append(dict(vertices=n, maximum_measured_post_jit_seconds_per_proposal=measured,
                           maximum_planning_block_multiple_of_1000=maximum_block,
                           proposed_warmup_per_chain=50000, proposed_retained_per_chain=400000,
                           proposed_total_per_chain=requested, independent_chains_per_condition=4,
                           conditions=4, proposed_blocks_per_condition=blocks,
                           proposed_proposals_per_chain_per_block=block,
                           conservative_projected_wall_seconds_per_block=projection,
                           hard_cap_seconds_per_block=600,
                           total_blocks_at_mesh=4*blocks,
                           nominal_post_jit_sampling_and_checkpoint_seconds=4*measured*requested,
                           conservative_total_projected_seconds=4*blocks*projection))
    total_blocks = sum(g['total_blocks_at_mesh'] for g in groups)
    result = dict(generated_utc=datetime.now(timezone.utc).isoformat(), status='proposed_not_executed',
                  summarizer_sha256=sha(Path(__file__)), stage_receipt_sha256=sha(stage/'receipt.json'),
                  pilot_receipt_sha256=record['pilot_receipt_sha256'], meshes=groups,
                  cost_rule='30 s block startup allowance + 2.5 * worst mesh-specific (target wall minus zero-proposal/JIT timer)/200 * per-chain block proposals; <=520 s planning gate, 600 s execution cap.',
                  proposed_independent_chains=32, proposed_total_local_proposals=14400000,
                  proposed_total_warmup_proposals=1600000, proposed_total_retained_proposals=12800000,
                  proposed_total_blocks=total_blocks, maximum_total_wall_seconds=600*total_blocks,
                  nominal_projected_seconds_including_startup=sum(g['nominal_post_jit_sampling_and_checkpoint_seconds'] for g in groups)+30*total_blocks,
                  conservative_total_projected_seconds=sum(g['conservative_total_projected_seconds'] for g in groups),
                  limitations=['Pilot has only 200 proposals/case and test-warmed Numba caches; extrapolation is uncertain.',
                               'Post-JIT timers include tiny-case reference/checkpoint costs but exclude worker imports and final process exit.',
                               'Production storage must be buffered/append-only, not quadratic rewriting every 50 proposals.',
                               'New recording/storage code needs source-frozen replay and bounded storage/timing checks before production.',
                               'Long-run geometry may increase sweep cost; a failed cap yields incomplete data, not a shortened equilibrium estimate.',
                               'No statistical adequacy, convergence or material effect is predicted from this timing estimate.',
                               'This proposed larger campaign requires user confirmation; Stage 1 approval does not launch it.'])
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')
    print(json.dumps(dict(status=result['status'], blocks=total_blocks,
                         nominal_hours=result['nominal_projected_seconds_including_startup']/3600,
                         conservative_hours=result['conservative_total_projected_seconds']/3600,
                         maximum_hours=result['maximum_total_wall_seconds']/3600), indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    summarize(args.input, args.output)
