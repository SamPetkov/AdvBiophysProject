"""Bounded, seeded CPU execution of the pinned authors' 3D force model.

Reduced steps per nominal source tick change the dynamics and burn-in. This
is an accelerated-schedule execution/sensitivity control, not calibrated time,
an equilibrium sample, a torsional chromosome model, or a paper reproduction.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import random
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PIN = 'dc4a0d00986ea15470a25f90b1d5ffd99da72902'
SOURCE_HASHES = {
    'forces.py': '169fdeb853c38608ec7cf22178b8a03c38e2d96c2371ad3fcbccc7ca5ce5d34b',
    'src/bacterial_species.py': 'faf289945260150407d9718cc630da022166a64efd3301205813bda4a87c16cb',
    'src/simulations_3D/replicating_smcs_edit_springs.py': '6e6128fd11a919c3ba56eff44e68ee9698b1ffa553ad7bf53d9ac8f13f7281a2',
}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    temp = path.with_suffix(path.suffix + '.partial')
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def authenticate_input(path, reference, lineage, generation):
    record = next(r for r in reference['inputs']
                  if r['lineage'] == lineage and r['generation'] == generation)
    if digest(path) != record['source_npz_sha256']:
        raise ValueError('Native NPZ differs from authenticated inheritance receipt')
    with np.load(path, allow_pickle=False) as z:
        arrays = {k: z[k].copy() for k in ['l_sites', 'r_sites', 'forks', 'ts']}
    for name, array in arrays.items():
        if hashlib.sha256(array.tobytes(order='C')).hexdigest() != record['array_sha256'][name]:
            raise ValueError('Native array hash mismatch: ' + name)
    if arrays['l_sites'].shape != (4800, 80) or arrays['r_sites'].shape != (4800, 80):
        raise ValueError('Expected original 1620-site, 80-slot source layout')
    if arrays['forks'].shape != (4800, 2) or arrays['ts'].shape != (4800,):
        raise ValueError('Unexpected native clock or fork shape')
    if not np.all(np.diff(arrays['ts']) > 0):
        raise ValueError('Native clock is not strictly increasing')
    return arrays, record


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-npz', type=Path, required=True)
    p.add_argument('--input-receipt', type=Path, required=True)
    p.add_argument('--lineage', type=int, required=True, choices=range(1, 5))
    p.add_argument('--generation', type=int, required=True, choices=[1, 21])
    p.add_argument('--seed', type=int, required=True)
    p.add_argument('--input-frames', type=int, default=62)
    p.add_argument('--steps-per-sample', type=int, default=20)
    p.add_argument('--save-every', type=int, default=5)
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--source', type=Path, default=Path(__file__).parent / 'upstream')
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    if not 3 <= a.input_frames <= 602 or not 10 <= a.steps_per_sample <= 3500:
        raise ValueError('Bounded workload exceeded')
    if not 1 <= a.save_every <= 60 or not 1 <= a.threads <= 4:
        raise ValueError('Invalid output stride or CPU allocation')
    if not 0 < a.seed < 2**31 - 10 or a.output.exists():
        raise ValueError('Require a positive seed and fresh output')
    source = a.source.resolve()
    for name, sha in SOURCE_HASHES.items():
        if digest(source / name) != sha:
            raise ValueError('Pinned source changed: ' + name)
    arrays, record = authenticate_input(a.input_npz, json.loads(a.input_receipt.read_text()),
                                        a.lineage, a.generation)
    a.output.mkdir(parents=True)
    inputs = a.output / 'inputs'
    inputs.mkdir()
    import h5py
    with h5py.File(inputs / 'simulation_0.h5', 'x') as f:
        for name, array in arrays.items():
            f[name] = array[:a.input_frames]
    input_times = arrays['ts'][:a.input_frames]

    import openmm
    from openmm import unit
    import polychrom
    spec = importlib.util.spec_from_file_location('polychrom.forces', source / 'forces.py')
    custom = importlib.util.module_from_spec(spec)
    sys.modules['polychrom.forces'] = custom
    spec.loader.exec_module(custom)
    polychrom.forces = custom
    sys.path.insert(0, str(source))
    from src.bacterial_species import c_crescentus
    import src.simulations_3D.replicating_smcs_edit_springs as upstream
    np.random.seed(a.seed)
    random.seed(a.seed)
    original_simulation = upstream.Simulation
    snapshots, clocks, lookup_clocks, forks, md_clocks, energies = [], [], [], [], [], []
    initial_positions = []
    started = time.perf_counter()
    receipt = dict(
        schema_version=1, status='running', generated_utc=datetime.now(timezone.utc).isoformat(),
        condition=f'generation_{a.generation:02d}', lineage=a.lineage, generation=a.generation,
        seed=a.seed, source_commit=PIN, source_sha256=SOURCE_HASHES,
        wrapper_sha256=digest(__file__), input_npz_sha256=digest(a.input_npz),
        input_reference_receipt_sha256=digest(a.input_receipt), native_input_record=record,
        input_frames=a.input_frames, steps_per_sample=a.steps_per_sample,
        source_default_steps_per_sample=3500, save_every=a.save_every,
        burnin_steps=500*a.steps_per_sample, planned_production_steps=(a.input_frames-2)*a.steps_per_sample,
        monomers_per_copy=1620, copies=2, kb_per_monomer=2.5, monomer_size_nm=50.,
        platform='CPU', cpu_threads=a.threads, deterministic_forces=True,
        polychrom_commit='11a870cac8a3b168a2e0e11995d2e899c3ceb657',
        initial_positions_scope='Source grow_cubic lattice before set_data offset and minimization',
        md_time_ps_scope='OpenMM engine time including burn-in; no biological conversion is asserted',
        source_parameters=dict(monomer_wig=.6, smc_bond_dist=1., smc_bond_wiggle=.5,
            mass=25., collision_rate_per_ps=.0075, trunc=5., F_z=10., num_tethers=2,
            factor_ahead=1., factor_behind=1., decay_l_ahead=0, decay_l_behind=0,
            error_tolerance=.001, dt_1D_min=1/60),
        packages={n: importlib.metadata.version(n) for n in ['openmm', 'polychrom', 'numpy', 'h5py']},
        instrumentation=['Explicit NumPy/Python, Langevin and velocity seeds; distributions unchanged',
                         'CPU thread count and deterministic force accumulation',
                         'Full precision context coordinates and per-frame atomic NPZ checkpoints',
                         'One-frame HDF5 flush; original force code and bond updater unmodified'],
        limitations=['Reduced steps per source tick change burn-in and dynamics; not calibrated biological time',
                     'No equilibrium, independent-frame or full Figure 5 claim',
                     'Source effective polymer permits crossings and has no explicit twist/writhe',
                     'Copy-0 distances are diagnostics, not the active-DNA/ensemble paper average',
                     'Same seed does not make different generation trajectories bitwise paired',
                     'Pinned source postdates deposited data; exact generating revision is unproven'])
    write_json(a.output / 'receipt.json', receipt)

    def save_frames():
        temporary = a.output / 'frames.partial.npz'
        np.savez_compressed(temporary, positions=np.asarray(snapshots),
            nominal_time_min=np.asarray(clocks), source_lookup_time_min=np.asarray(lookup_clocks),
            forks=np.asarray(forks), md_time_ps=np.asarray(md_clocks),
            energy_kbt_per_particle=np.asarray(energies), initial_positions=np.asarray(initial_positions))
        temporary.replace(a.output / 'frames.npz')
        receipt.update(saved_configurations=len(snapshots), wall_seconds=time.perf_counter()-started,
                       frames_npz_sha256=digest(a.output / 'frames.npz'))
        write_json(a.output / 'receipt.json', receipt)

    class SeededRecordedSimulation(original_simulation):
        def __init__(self, **kwargs):
            super().__init__(**kwargs)
            self.properties.update(Threads=str(a.threads), DeterministicForces='true')
            self.integrator.setRandomNumberSeed(a.seed+1)

        def set_data(self, data, *args, **kwargs):
            if not initial_positions:
                initial_positions.append(np.asarray(data, dtype=float).copy())
            return super().set_data(data, *args, **kwargs)

        def init_velocities(self, temperature='current'):
            if hasattr(self, 'velocities'):
                return super().init_velocities(temperature)
            if temperature == 'current':
                temperature = self.temperature
            self.context.setVelocitiesToTemperature(temperature, a.seed+2)

        def do_block(self, *args, **kwargs):
            result = super().do_block(*args, **kwargs)
            pos = np.asarray(self.state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
            if pos.shape != (3240, 3) or not np.all(np.isfinite(pos)):
                raise ValueError('Non-finite or malformed 3D frame')
            t = (2 + a.save_every * len(snapshots))/60
            lookup = max(0, int(np.searchsorted(input_times, t, side='left'))-1)
            observed_fork = np.asarray(result['fork'], dtype=int)
            if not np.array_equal(observed_fork, np.sort(arrays['forks'][lookup])):
                raise ValueError('Saved fork does not match source preceding-sample lookup')
            snapshots.append(pos.copy())
            clocks.append(t)
            lookup_clocks.append(float(input_times[lookup]))
            forks.append(observed_fork)
            md_clocks.append(float(self.state.getTime().value_in_unit(unit.picosecond)))
            energies.append([float(result['potentialEnergy']), float(result['kineticEnergy'])])
            save_frames()
            return result

    upstream.Simulation = SeededRecordedSimulation
    original_reporter = upstream.HDF5Reporter
    def incremental_reporter(*args, **kwargs):
        kwargs['max_data_length'] = 1
        return original_reporter(*args, **kwargs)
    upstream.HDF5Reporter = incremental_reporter
    bacterium = c_crescentus(1620, 50., 1200., 100., .5)
    try:
        upstream.run_simulation(str(inputs), bacterium, .6, a.steps_per_sample, 1., .5,
            str(a.output / 'hdf5'), a.save_every, GPU_choice=0, F_z=10., mass=25.,
            col_rate=.0075, trunc=5., top_monomer=0, num_tethers=2,
            decay_l_behind=0, factor_behind=1., decay_l_ahead=0, factor_ahead=1.,
            compression_t=5, dt_1D=1/60, platform='CPU')
        expected = len(range(0, a.input_frames-2, a.save_every))
        if len(snapshots) != expected:
            raise ValueError('Incomplete saved-frame schedule')
        receipt['status'] = 'completed_accelerated_schedule_execution_control'
        save_frames()
    except BaseException as exc:
        receipt.update(status='failed', error=f'{type(exc).__name__}: {exc}',
                       wall_seconds=time.perf_counter()-started)
        write_json(a.output / 'receipt.json', receipt)
        raise
    print(json.dumps({k: receipt[k] for k in ['status', 'lineage', 'generation',
           'saved_configurations', 'wall_seconds', 'frames_npz_sha256']}))


if __name__ == '__main__':
    main()
