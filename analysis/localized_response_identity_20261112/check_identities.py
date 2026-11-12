"""Small finite-ensemble sign/derivative fixtures, not polymer simulations."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss


def check():
    baseline = np.array([.2, .8, -.1, .4])
    distance = np.array([.08, .2, .12, .23])
    patch_score = np.array([.3, 1.2, .7, .9])
    twist_score = np.array([.5, .1, 2., 1.1])
    factor = 1.6626188030963334

    def moments(f, eta):
        logp = -baseline-(f-1)*patch_score-eta*twist_score
        weights = np.exp(logp-logp.max())
        weights /= weights.sum()
        d, v, q = [float(weights@x) for x in (distance, patch_score, twist_score)]
        return dict(distance=d, patch=v, variance=float(weights@(patch_score-v)**2),
                    covariance=float(weights@((distance-d)*(patch_score-v))),
                    cumulant=float(weights@((distance-d)*(patch_score-v)*(twist_score-q))))

    f, eta, h = 1.3, .6, 1e-4
    measured = moments(f, eta)
    derivative = (moments(f+h, eta)['distance']-moments(f-h, eta)['distance'])/(2*h)
    mixed = (moments(f+h, eta+h)['distance']-moments(f+h, eta-h)['distance']-
             moments(f-h, eta+h)['distance']+moments(f-h, eta-h)['distance'])/(4*h*h)
    patch_derivative = (moments(f+h, eta)['patch']-moments(f-h, eta)['patch'])/(2*h)
    interaction = ((moments(factor, 1)['distance']-moments(1, 1)['distance'])-
                   (moments(factor, 0)['distance']-moments(1, 0)['distance']))
    points, weights = leggauss(32)
    integral = sum(wf*we*moments(1+(factor-1)*(xf+1)/2, (xe+1)/2)['cumulant']
                   for xf, wf in zip(points, weights) for xe, we in zip(points, weights))*(factor-1)/4
    errors = dict(first_derivative=abs(derivative+measured['covariance']),
                  mixed_derivative=abs(mixed-measured['cumulant']),
                  patch_monotonicity_identity=abs(patch_derivative+measured['variance']),
                  double_integral=abs(interaction-integral))
    if any(error > 1e-8 for error in errors.values()):
        raise ArithmeticError('Finite-ensemble identity check failed')
    logistic = lambda value: 1/(1+np.exp(-value))
    delta_fixed = float(.1*(logistic(2+factor-1)-logistic(2)))
    delta_relaxed = float(.1*(logistic(factor-1)-logistic(0)))
    if not 0 < delta_fixed < delta_relaxed:
        raise ArithmeticError('The stated sign counterexample failed')
    return dict(generated_utc=datetime.now(timezone.utc).isoformat(), passed=True,
                purpose='finite_ensemble_algebra_fixture_not_rod_data', source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                inputs=dict(baseline=baseline.tolist(), distance_L=distance.tolist(), patch_score=patch_score.tolist(),
                            twist_score=twist_score.tolist(), factor=factor, f=f, eta=eta, difference_h=h,
                            quadrature_order_each_axis=32), finite_difference_errors=errors,
                mixed_cumulant=measured['cumulant'], interaction=interaction, integrated_cumulant=float(integral),
                two_state_counterexample=dict(distance_L=[.2, .1], patch_score=[1, 2], twist_score=[0, 2],
                                              bare_energy=[0, 0], equal_reference_weights=True,
                                              delta_fixed_L=delta_fixed, delta_relaxed_L=delta_relaxed,
                                              interaction_L=delta_fixed-delta_relaxed),
                limitations=['These finite states are not authenticated rod conformations or a GapR model.',
                             'The general response identities are conditional analytic derivations in the linked note.',
                             'Quadrature/differences are numerical checks, not proofs of those general identities.'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('Choose a fresh fixture output')
    result = check()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')
    print(json.dumps(dict(passed=result['passed'], errors=result['finite_difference_errors'])))
