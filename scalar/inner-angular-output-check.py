"""Check the actual optional radius-.30 replay log against the needed tables.

Usage: python3 inner-angular-output-check.py /absolute/path/to/replay.log
This accepts interval output, not a PASS string or process status alone.
The source replay must separately be run with assertion checking enabled.
"""
from fractions import Fraction as F
from pathlib import Path
import ast,json,re,sys

def row(s): return tuple(F(x) for x in s.split())

caps={
 (7,'p'):row('.712 .759 .943 .865'),
 (7,'u'):row('.127 .137 .164 .149'),
 (7,'high'):row('.040'),
 (7,'M'):row('.066 .049 .120 .152'),
 (7,'F'):row('.0000101 .000031 .000164 .000113'),
 (7,'z'):row('.000062 .000185 .00069 .00061'),
 (7,'t'):row('.0313 .0348 .0507 .0427'),
 (7,'t0'):row('.02731 .02731 .02731'),
 (7,'trem'):row('.017 .0202 .0417'),
 (7,'k',1):row('.17080 .01838 .05534 .36042'),
 (7,'k',-1):row('.56711 .56923 .63617 .57041'),
 (7,'k',0):row('.00611 .01834 .05508 .01656'),
 (3,'p'):row('.274 .289 .342 .312'),
 (3,'u'):row('.067 .072 .083 .077'),
 (3,'high'):row('.030'),
 (3,'M'):row('.018 .0058 .0175 .041'),
 (3,'F'):row('.00000004 .00000006 .00000021 .00000041'),
 (3,'z'):row('.0000014 .0000038 .000016 .000014'),
 (3,'t'):row('.0091 .0101 .0141 .0119'),
 (3,'t0'):row('.00827 .00827 .00827'),
 (3,'trem'):row('.0046 .0056 .0113'),
 (3,'k'):row('.06835 .00447 .01344 .14167'),
}
ranges={
 'M':tuple(map(row,('-.2023 -.0458','-.5687 -.0490','.2244 .2633'))),
 'G':tuple(map(row,('.9357 1.0223','1.7613 2.0565','.1188 .1460'))),
 'd':tuple(map(row,('.7208 .7594','1.4396 1.5741','.0527 .0553'))),
}

def check(text):
    seen={}; scalars={}
    for line in text.splitlines():
        m=re.fullmatch(r'(3|7) (\w+)(?: (-?\d+))? (\[.*\])',line.strip())
        if m:
            E,label,sign,values=m.groups()
            key=(int(E),label) if sign is None else (int(E),label,int(sign))
            if key in caps:
                v=ast.literal_eval(values)
                if key in seen: raise ValueError(f'duplicate output row {key}')
                if len(v)!=4 or not all(isinstance(x,int) and x>=0 for x in v): raise ValueError(f'invalid norm row {key}')
                for j,cap in enumerate(caps[key]):
                    if F(v[j],10**9)>cap: raise ValueError(f'{key} jet {j} exceeds {cap}: {v[j]}/1e9')
                seen[key]=v
        m=re.fullmatch(r'(M|G|d) (\[.*\])',line.strip())
        if m:
            label,values=m.groups(); v=ast.literal_eval(values)
            if label in scalars: raise ValueError(f'duplicate scalar row {label}')
            if len(v)!=3: raise ValueError(f'invalid scalar row {label}')
            for j,((lo,hi),(cl,ch)) in enumerate(zip(v,ranges[label])):
                if not isinstance(lo,int) or not isinstance(hi,int) or lo>hi: raise ValueError(f'invalid scalar interval {label} {j}')
                if F(lo,10**7)<cl or F(hi,10**7)>ch: raise ValueError(f'{label} interval {j} outside table: {lo,hi}')
            scalars[label]=v
    missing=set(caps)-set(seen)
    missing_scalar=set(ranges)-set(scalars)
    if missing or missing_scalar: raise ValueError(f'missing rows: {sorted(missing)}; {sorted(missing_scalar)}')
    return {'status':'PASS','norm_rows':len(seen),'scalar_rows':len(scalars),
            'norm_components':sum(map(len,caps.values())),'scalar_intervals':9,
            'scope':'Every printed interval required by the full-disk optional addendum fits its stated table.'}

if __name__=='__main__':
    if len(sys.argv)!=2: raise SystemExit(__doc__)
    source=Path(sys.argv[1])
    result=check(source.read_text())
    result['source_log']=str(source.resolve())
    print(json.dumps(result,indent=2))
