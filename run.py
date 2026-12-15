#!/usr/bin/env python3
"""Portable entry point. --validate never runs a spectral calculation."""
from pathlib import Path
import argparse, ast, hashlib, json, os, subprocess, sys
ROOT=Path(__file__).resolve().parent
CHECKS=json.loads((ROOT/'checks.json').read_text())
if not __debug__: raise SystemExit('Assertions are required; do not use python -O.')
parser=argparse.ArgumentParser(description=__doc__)
g=parser.add_mutually_exclusive_group(required=True)
g.add_argument('--list',action='store_true');g.add_argument('--validate',action='store_true')
g.add_argument('--scalar',action='store_true');g.add_argument('--all',action='store_true')
g.add_argument('--check',choices=[c['name'] for c in CHECKS])
parser.add_argument('--output',default='generated-output',help='directory for fresh logs, relative to this package')
a=parser.parse_args()
env=dict(os.environ);env.pop('PYTHONOPTIMIZE',None)
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[k]='1'
if a.list:
 for c in CHECKS: print(c['group']+': '+c['name']+(' [pinned integer proposal]' if c['pinned'] else ''))
 raise SystemExit(0)
if a.validate:
 count=0
 for line in (ROOT/'SHA256SUMS').read_text().splitlines():
  h,n=line.split('  ',1);p=ROOT/n
  assert p.is_file(),n
  assert hashlib.sha256(p.read_bytes()).hexdigest()==h,n
  count+=1
 for p in ROOT.rglob('*.py'):ast.parse(p.read_text(),filename=str(p.relative_to(ROOT)))
 import numpy as np
 for name in ['thin_arm_orientation','thin_arm_extended']:
  m=json.loads((ROOT/f'witnesses/{name}.json').read_text());src=ROOT/f'verification/{name}.py'
  assert hashlib.sha256(src.read_bytes()).hexdigest()==m['source_sha256']
  assert hashlib.sha256(src.with_suffix('.cpp').read_bytes()).hexdigest()==m['cpp_sha256']
  p=ROOT/'witnesses'/m['archive'];assert hashlib.sha256(p.read_bytes()).hexdigest()==m['archive_sha256']
  with np.load(p,allow_pickle=False) as z:
   assert z.files==['U'];assert z['U'].dtype==np.int64 and list(z['U'].shape)==m['shape']
 m=json.loads((ROOT/'witnesses/duffy_broad-rayleigh.json').read_text())
 assert hashlib.sha256((ROOT/'verification/triangle_duffy_broad.py').read_bytes()).hexdigest()==m['source_sha256']
 for item in m['archives']:
  p=ROOT/'witnesses'/item['path'];assert hashlib.sha256(p.read_bytes()).hexdigest()==item['sha256']
  with np.load(p,allow_pickle=False) as z:
   assert set(z.files)=={'p','q','a'}
   for k in z.files:assert z[k].dtype==np.int64 and list(z[k].shape)==item['shapes'][k]
 print(f'PASS: {count} file hashes, Python syntax, all five integer witnesses and hash-bound verifier sources.')
 raise SystemExit(0)
out=Path(a.output)
if not out.is_absolute():out=ROOT/out
out.mkdir(parents=True,exist_ok=True)
def run(label,args):
 print('Running '+label,flush=True)
 with (out/(label+'.log')).open('w') as log:
  subprocess.run([sys.executable,'-uB',*map(str,args)],cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
 print('PASS '+label,flush=True)
def scalar(fresh=False):
 for n in ['simpler_tall','tangent','opening_tall','largeropening-self-contained-check','replay-norming-factors','triangle_pointed_support','triangle_airy_log_cone']:
  run(n,[ROOT/f'scalar/{n}.py'])
 angular=out/'triangle_angular_030_replay_v3_optional.log' if fresh else ROOT/'reference-output'/'triangle_angular_030_replay_v3_optional.txt'
 run('close-links',[ROOT/'scalar/close-links.py',angular])
 for name,kind in [('thin_arm_orientation','first'),('thin_arm_extended','extended')]:
  kernel=(out if fresh else ROOT/'witnesses')/(name+'-kernel.txt')
  run(name+'-constants',[ROOT/'scalar/replay-check-thin-constants.py',kind,kernel])
if a.scalar:scalar();raise SystemExit(0)
for c in CHECKS:
 name=c['name']
 if a.check and name!=a.check:continue
 source=ROOT/c['source']
 if c['pinned']:
  kind='duffy' if name=='triangle_duffy_broad' else 'thin'
  m='duffy_broad-rayleigh' if kind=='duffy' else name
  args=[ROOT/'verification/replay-pinned-proposal.py',kind,source,ROOT/f'witnesses/{m}.json']
  if kind=='thin':args+=['--kernel-output',out/(name+'-kernel.txt')]
 else:args=[source]
 run(name,args)
 if name=='triangle_angular_030_replay_v3_optional':run('angular-output-comparison',[ROOT/'scalar/inner-angular-output-check.py',out/(name+'.log')])
 if name.startswith('thin_arm_'):
  run(name+'-constants',[ROOT/'scalar/replay-check-thin-constants.py','first' if name.endswith('orientation') else 'extended',out/(name+'-kernel.txt')])
if a.all:scalar(fresh=True)
