"""Replay a hash-bound accepted trial without floating trial generation.

python replay-pinned-proposal.py thin SOURCE.py METADATA.json
python replay-pinned-proposal.py duffy SOURCE.py METADATA.json

Keep the NPZ files next to METADATA.json and each thin C++ companion next to
SOURCE.py. NumPy/SciPy and the documented compiler environment remain required.
"""
from pathlib import Path
import ast,hashlib,importlib.util,json,sys
import numpy as np

if not __debug__:
    raise RuntimeError('Assertion checking is required; do not run Python with -O.')
kind,source_name,meta_name=sys.argv[1:4]
# Optional portable output capture; no verifier arithmetic is changed.
if len(sys.argv)>4:
    import subprocess
    assert len(sys.argv)==6 and sys.argv[4]=='--kernel-output'
    capture=Path(sys.argv[5]);original_run=subprocess.run
    def capture_run(*args,**kwargs):
        result=original_run(*args,**kwargs)
        data=getattr(result,'stdout',None)
        if data and len(data.split())==39:
            try: values=list(map(int,data.split()))
            except ValueError: pass
            else:
                capture.parent.mkdir(parents=True,exist_ok=True)
                capture.write_text(' '.join(map(str,values))+'\n')
        return result
    subprocess.run=capture_run
source=Path(source_name).resolve();meta_path=Path(meta_name).resolve()
record=json.loads(meta_path.read_text());folder=meta_path.parent
assert record['program_returned_successfully']
assert hashlib.sha256(source.read_bytes()).hexdigest()==record['source_sha256']

def checked_archive(item):
    path=folder/Path(item['path']).name
    assert hashlib.sha256(path.read_bytes()).hexdigest()==item['sha256']
    return np.load(path,allow_pickle=False)

if kind=='thin':
    assert hashlib.sha256(source.with_suffix('.cpp').read_bytes()).hexdigest()==record['cpp_sha256']
    archive=folder/Path(record['archive']).name
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==record['archive_sha256']
    with np.load(archive,allow_pickle=False) as data:U=data['U'].copy()
    assert U.dtype==np.int64 and list(U.shape)==record['shape']
    spec=importlib.util.spec_from_file_location('pinned_thin',source)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    assert module.S==record['scale']
    module.proposal=lambda:U.copy()
    module.replay()
elif kind=='duffy':
    tree=ast.parse(source.read_text(),filename=str(source))
    starts=[i for i,node in enumerate(tree.body) if isinstance(node,ast.Assign)
            and any(isinstance(t,ast.Name) and t.id=='arr' for t in node.targets)]
    assert len(starts)==1;cut=starts[0]
    ns={'__name__':'pinned_duffy','__file__':str(source)}
    exec(compile(ast.Module(body=tree.body[:cut],type_ignores=[]),str(source),'exec'),ns)
    assert ns['S']==record['ball_scale'] and ns['n']==record['basis_count']
    scale=ns['S']//record['dyadic_denominator']
    def cols():
        assert len(record['archives'])==3
        for item in record['archives']:
            with checked_archive(item) as data:
                values=[]
                for key in ('p','q','a'):
                    assert list(data[key].shape)==item['shapes'][key]
                    nums=np.vectorize(int,otypes=[object])(data[key])
                    values.append(ns['Ball'](nums*scale))
                yield tuple(values)
    ns['cols']=cols
    exec(compile(ast.Module(body=tree.body[cut:],type_ignores=[]),str(source),'exec'),ns)
else:raise ValueError(kind)
