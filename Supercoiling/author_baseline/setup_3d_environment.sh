#!/usr/bin/env bash
# Run from Linux/WSL. Installs only into a task-specific virtual environment.
# Requires Python 3.11/3.12 with venv, git, a compiler, and an NVIDIA driver
# compatible with CUDA 12. No system packages, billing or driver changes.
set -euo pipefail
task_repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
task_env_path="${ADVBIOPHYS_ENV:-${HOME}/.cache/advbiophys/venv}"
task_python="${ADVBIOPHYS_PYTHON:-python3}"
"${task_python}" -m venv "${task_env_path}"
"${task_env_path}/bin/python" -m pip install \
  'numpy==1.26.4' 'Cython==3.0.12' 'h5py==3.12.1' \
  'scipy==1.17.1' 'setuptools==84.2.1' 'openmm[cuda12]==8.6.1' \
  pandas matplotlib tqdm joblib numba
mkdir -p "${task_repo_root}/.cache"
task_poly="${task_repo_root}/.cache/polychrom"
if [[ ! -d "${task_poly}/.git" ]]; then
  git clone --no-checkout https://github.com/open2c/polychrom.git "${task_poly}"
fi
# Materialise only the pinned commit; refuse an existing changed checkout.
if [[ -n "$(git -C "${task_poly}" status --porcelain --untracked-files=no)" && -f "${task_poly}/setup.py" ]]; then
  echo 'Existing Polychrom checkout has tracked changes; inspect it.' >&2
  exit 1
fi
git -C "${task_poly}" checkout --detach 11a870cac8a3b168a2e0e11995d2e899c3ceb657
"${task_env_path}/bin/python" -m pip install --no-build-isolation "${task_poly}"
task_author="${task_repo_root}/.cache/loop-extrusion_with_replication"
if [[ ! -d "${task_author}/.git" ]]; then
  git clone --no-checkout https://github.com/PLSysGitHub/loop-extrusion_with_replication.git "${task_author}"
fi
git -C "${task_author}" cat-file -e dc4a0d00986ea15470a25f90b1d5ffd99da72902^{commit}
"${task_env_path}/bin/python" - <<'PY'
import openmm
print('OpenMM', openmm.__version__)
print('Available platforms:', [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())])
openmm.Platform.getPlatformByName('CUDA')
PY
echo "Environment ready at ${task_env_path}; no scientific simulation launched."
