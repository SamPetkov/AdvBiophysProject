"""Bind predetermined endpoints/seeds before a fresh pilot; audit existing binds."""
import hashlib
import json
from common import OUT,PARENT,initial,sha,write
from run import generators


def main():
    path=OUT/'source_freeze.json';freeze=json.loads(path.read_text());inputs=[]
    for case in (0,1):
        for chain in range(4):
            p,a,c,natural,parent=initial(case,chain)
            inputs.append(dict(case=case,chain=chain,parent=parent,
                xyz_sha256=hashlib.sha256(p.tobytes()).hexdigest(),
                seeds={str(method):generators(case,method,chain)[0] for method in (0,1)}))
    if 'frozen_inputs' in freeze:
        assert freeze['frozen_inputs']==inputs
        assert freeze['parent_analysis_sha256']==sha(PARENT/'analysis.json')
        assert freeze['parent_manifest_sha256']==sha(PARENT/'manifest.json')
        print('Existing endpoint/seed binding verified without rewriting it.');return
    if (OUT/'chains').exists():raise ValueError('Inputs must be bound before the first pilot')
    freeze.update(frozen_inputs=inputs,parent_analysis_sha256=sha(PARENT/'analysis.json'),
        parent_manifest_sha256=sha(PARENT/'manifest.json'),
        input_binding_note='All eight endpoints and sixteen seed roots fixed before the first pilot batch.')
    write(path,freeze);print('Eight endpoints and sixteen seeds bound.')


if __name__=='__main__':main()
