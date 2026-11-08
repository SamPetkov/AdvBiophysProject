"""Exercise the old 1D pilot with an exact slice of deposited author data.

No h5py or network is needed: the small JSON fixture is an unresampled
slice of the real HDF5 acquired by author_baseline/acquire_zenodo_member.py.
The frozen slot path is an imposed input, not proof of an intact SMC motor.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

try:
    from .author_adapter import convert_arrays
    from .model import Parameters, simulate
except ImportError:
    from author_adapter import convert_arrays
    from model import Parameters, simulate


def run() -> dict:
    root=Path(__file__).resolve().parent
    file=root/"author_baseline/results/zenodo_adapter_fixture.json"
    digest=hashlib.sha256(file.read_bytes()).hexdigest()
    audit=json.loads((root/"author_baseline/results/zenodo_audit.json").read_text())
    if digest != audit["fixture"]["sha256"]:
        raise ValueError("Deposited fixture does not match acquisition audit")
    fixture=json.loads(file.read_text())
    arrays=fixture["arrays"]
    kwargs=dict(fixture["adapter_options"])
    kwargs["duration_min"]=1.0
    path=convert_arrays(*(np.asarray(arrays[k]) for k in
                          ("ts","l_sites","r_sites","forks")), **kwargs)
    p=Parameters(duration_min=1.,dt_min=.005,sample_every_min=.1,
                 smc_head_initial_kb=path.at(0),smc_head_speed_kb_min=0)
    out=simulate(p,head_path=path)
    return {
        "status":"real_deposited_slot_input_to_conditional_1D_pilot_not_3D",
        "source_record":"https://doi.org/10.5281/zenodo.15099820",
        "origin_hdf5_sha256":fixture["origin_hdf5_sha256"],
        "fixture_sha256":digest,
        "source_slot":fixture["selection"]["original_smc_slot"],
        "binding_episode_identity":fixture["binding_episode_identity"],
        "source_time_offset_min":kwargs["time_zero_min"],
        "max_ledger_error_turns":float(np.max(np.abs(out.ledger_error_turns))),
        "time_min":out.time_min.tolist(),
        "imposed_head_kb":out.smc_head_kb.tolist(),
        "stored_turn_equivalents":out.stored_turns.tolist(),
        "max_sigma":np.max(out.sigma,axis=1).tolist(),
    }


if __name__ == "__main__":
    result=run()
    path=Path(__file__).resolve().parent/"results/deposited_head_control.json"
    path.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({"file":str(path),"max_ledger_error_turns":result["max_ledger_error_turns"]}))
