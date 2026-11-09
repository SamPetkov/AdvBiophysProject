"""Deterministic exact-Git-blob deployment for the confirmed source experiment."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pack_existing

base = 'Supercoiling/author_baseline/'
pack_existing.FILES = [base + 'source_manifest.json', base + 'run.py',
                       'compute/procida/run_inheritance.py', 'compute/procida/inheritance.sbatch',
                       'compute/procida/test_inheritance.py', 'compute/procida/analyze_inheritance.py']
# Authenticate the manifest through git too, not a possibly edited working copy.
import json
import subprocess
revision = sys.argv[sys.argv.index('--revision') + 1] if '--revision' in sys.argv else 'HEAD'
manifest = json.loads(subprocess.check_output(
    ['git', 'show', revision + ':' + base + 'source_manifest.json'], cwd=pack_existing.ROOT))
pack_existing.FILES += [base + 'upstream/' + f['path'] for f in manifest['files']]

if __name__ == '__main__':
    pack_existing.main()
