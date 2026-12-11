"""Acquire the complete deposited MaxEnt archive and verify its published MD5.

No extraction is performed. Large raw data stay in the ignored local cache.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import urllib.request

ROOT=Path(__file__).resolve().parents[1]

def main():
    url='https://zenodo.org/api/records/15099820'
    with urllib.request.urlopen(url,timeout=40) as r: metadata=json.load(r)
    entry=next(x for x in metadata['files'] if x['key']=='4D-MaxEnt_results.tar.gz')
    if entry['size']>400*1024**2: raise ValueError('Archive exceeds declared 400-MiB cap')
    dest=ROOT/'.cache/data'/entry['key']; dest.parent.mkdir(parents=True,exist_ok=True)
    if not dest.exists():
        partial=dest.with_suffix(dest.suffix+'.part')
        n=0
        with urllib.request.urlopen(entry['links']['self'],timeout=90) as r, partial.open('wb') as out:
            while chunk:=r.read(1024**2):
                n+=len(chunk)
                if n>entry['size']: raise ValueError('Download exceeded declared source size')
                out.write(chunk)
        if n!=entry['size']: raise ValueError('Incomplete archive')
        partial.rename(dest)
    hashes={n:hashlib.new(n) for n in ['md5','sha256']}
    with dest.open('rb') as f:
        while chunk:=f.read(1024**2):
            for h in hashes.values(): h.update(chunk)
    if 'md5:'+hashes['md5'].hexdigest()!=entry['checksum']: raise ValueError('Published MD5 mismatch')
    receipt=dict(retrieved_utc=datetime.now(timezone.utc).isoformat(),record_url=url,doi=metadata['doi'],revision=metadata['revision'],
                 license=metadata['metadata']['license'],file=entry,hashes={n:h.hexdigest() for n,h in hashes.items()},
                 published_md5_verified=True,raw_data_path='.cache/data/'+entry['key'])
    out=ROOT/'Reproduction/results/20261109/maxent_acquisition.json';out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(receipt,indent=2))

if __name__=='__main__':main()
