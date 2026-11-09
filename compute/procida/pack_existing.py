"""Package exact committed files for the bounded Procida check, without secrets."""
from pathlib import Path
import argparse
import gzip
import hashlib
import io
import json
import subprocess
import tarfile

ROOT=Path(__file__).resolve().parents[2]
FILES=['Supercoiling/closed_domain.py','Supercoiling/test_closed_domain.py','Supercoiling/run_closed_domain.py',
       'compute/procida/existing_checks.sbatch','compute/procida/run_existing_checks.py']


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--revision',default='HEAD');p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise FileExistsError('Choose a new output path')
    commit=subprocess.check_output(['git','rev-parse',a.revision+'^{commit}'],cwd=ROOT,text=True).strip()
    payloads={name:subprocess.check_output(['git','cat-file','blob',commit+':'+name],cwd=ROOT) for name in FILES}
    manifest=dict(git_source_commit=commit,sha256={n:hashlib.sha256(data).hexdigest() for n,data in payloads.items()})
    payloads['deployment_manifest.json']=(json.dumps(manifest,indent=2)+'\n').encode()
    stream=io.BytesIO()
    with gzip.GzipFile(fileobj=stream,mode='wb',mtime=0) as zipped:
        with tarfile.open(fileobj=zipped,mode='w') as archive:
            for name,data in payloads.items():
                item=tarfile.TarInfo(name);item.size=len(data);item.mode=0o644;item.mtime=0
                archive.addfile(item,io.BytesIO(data))
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_bytes(stream.getvalue())
    print(json.dumps(dict(archive=str(a.output),sha256=hashlib.sha256(a.output.read_bytes()).hexdigest(),manifest=manifest),indent=2))

if __name__=='__main__':main()
