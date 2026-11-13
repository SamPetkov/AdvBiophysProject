"""Fixed production schedule and gated contrasts; this module runs no sampler."""
import math

CONDITIONS = ('bare_fixed', 'patch_fixed', 'bare_relaxed', 'patch_relaxed')
COEFFICIENTS = {'delta_fixed': (-1, 1, 0, 0), 'delta_relaxed': (0, 0, -1, 1),
                'interaction': (-1, 1, 1, -1)}


def plan():
    blocks = []
    for n, increment in [(48, 150000), (96, 75000)]:
        for condition_index, condition in enumerate(CONDITIONS):
            seeds = [202611122000+1000*(n == 96)+100*condition_index+chain for chain in range(4)]
            for index, start in enumerate(range(0, 450000, increment)):
                end = start+increment
                warm = max(0, min(end, 50000)-start)
                blocks.append(dict(vertices=n, condition=condition, block_index=index,
                                   start=start, end=end, proposals_per_chain=increment,
                                   warmup_per_chain=warm, retained_per_chain=increment-warm,
                                   seeds=seeds, chain_indices=list(range(4)), max_workers=4,
                                   hard_cap_seconds=600))
    return dict(status='proposed_not_executed', blocks=blocks, block_count=len(blocks),
                chain_count=32, total_proposals=sum(4*b['proposals_per_chain'] for b in blocks),
                total_warmup_proposals=sum(4*b['warmup_per_chain'] for b in blocks),
                total_retained_proposals=sum(4*b['retained_per_chain'] for b in blocks),
                maximum_sum_block_caps_seconds=sum(b['hard_cap_seconds'] for b in blocks),
                record_stride=50, xyz_stride=1000,
                scope='Declarative plan only; no production runner or authorization token.')


def contrasts(diagnostics, group_pass):
    """One readout at one mesh. Inputs are independent-group diagnostics.

    group_pass must include all eight tracked scalar gates for that group;
    a convenient local point cannot override failed global diagnostics. The
    covariance assumption is independence of the four conditional numerical
    mean estimates, not biological replication or an assertion of stationarity.
    """
    if set(diagnostics) != set(CONDITIONS) or set(group_pass) != set(CONDITIONS):
        raise ValueError('All four named groups are required')
    if any(type(value) is not bool for value in group_pass.values()):
        raise ValueError('Group gates must be explicit booleans')
    result = {}
    for name, coefficients in COEFFICIENTS.items():
        used = [(condition, coefficient) for condition, coefficient in zip(CONDITIONS, coefficients) if coefficient]
        means, errors = [], []
        for condition, _ in used:
            row = diagnostics[condition]
            mean, error = row.get('mean'), row.get('mcse_mean')
            if mean is not None and not math.isfinite(mean):
                raise ValueError('Nonfinite mean must not enter a contrast')
            if error is not None and (not math.isfinite(error) or error < 0):
                raise ValueError('Invalid MCSE')
            means.append(mean)
            errors.append(error)
        estimate = None if any(m is None for m in means) else math.fsum(
            coefficient*mean for (_, coefficient), mean in zip(used, means))
        passed = bool(estimate is not None and all(group_pass[condition] and
                      diagnostics[condition].get('diagnostic_pass') is True for condition, _ in used) and
                      all(error is not None and error > 0 for error in errors))
        mcse = math.sqrt(math.fsum((coefficient*error)**2 for (_, coefficient), error in zip(used, errors))) if passed else None
        interval = [estimate-2*mcse, estimate+2*mcse] if passed else None
        result[name] = dict(estimate_L=estimate, diagnostic_pass=passed, mcse_L=mcse,
                            pointwise_two_mcse_interval_L=interval,
                            resolved_sign=('negative' if interval[1] < 0 else 'positive' if interval[0] > 0 else 'unresolved') if passed else 'inconclusive',
                            resolution_target_L=.005 if name == 'interaction' else None,
                            resolution_met=(2*mcse <= .005) if passed and name == 'interaction' else None,
                            contributing_groups=[condition for condition, _ in used],
                            uncertainty_scope='Conditional numerical MCSE with independent group mean errors; not biological uncertainty or a simultaneous band.')
    # A negative interaction alone cannot set this flag.
    result['fixed_compaction_resolved'] = result['delta_fixed']['resolved_sign'] == 'negative'
    return result
