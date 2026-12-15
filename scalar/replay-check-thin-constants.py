"""Compare every finite thin-wedge input to its prose table, using raw integers.

Usage: python this.py first|extended kernel.txt [first scalar factor, default 1.72]
The subsequent analytic eigenfunction/derivative transfer is a separate check.
"""
from fractions import Fraction as F
from pathlib import Path
import json,sys

kind,path=sys.argv[1:3]
data=list(map(int,Path(path).read_text().split()));assert len(data)==39
rows=[data[i:i+13] for i in range(0,39,13)]
checks=[]
if kind=='first':
    fields=[[2300,14200,1780,7500,139,21000,60000,200000],
            [1850,9400,3730,10800,112,35000,182000,345000],
            [1790,7200,6470,20700,110,58000,306000,913000]]
    labels=['Delta','Delta_dot','Delta_s','Delta_ss/128','Gamma','Y_dot','Y_s','Y_ss/128']
    scalar_labels=['g','g_dot','g_s','g_ss/128','mass_defect']
    scalar_bounds=[4000,50000,150000,30000000,200]
    factor=F(sys.argv[3]) if len(sys.argv)>3 else F('1.72')
    for i,row in enumerate(rows):
        for j,label in enumerate(labels):
            checks.append((i+1,label,F(3,2)*F(row[j],2**50)+F('1e-10'),F(fields[i][j],10**5)))
        for j,label in enumerate(scalar_labels):
            checks.append((i+1,label,factor*F(row[j+8],2**50),F(scalar_bounds[j],10**11)))
elif kind=='extended':
    indices=[0,1,2,4,5,6]
    labels=['Delta','Delta_dot','Delta_s','Gamma','Y_dot','Y_s']
    fields=[[1840,19800,5310,115,26000,140000],
            [1790,17300,4450,111,33000,237000],
            [1680,14900,5360,105,45000,327000]]
    scalar_labels=['mass_s','g','g_dot','g_s','mass_dot','mass_defect']
    scalar_bounds=[100000,10000,100000,400000,100000,1000]
    for i,row in enumerate(rows):
        assert row[3]==0
        for j,(index,label) in enumerate(zip(indices,labels)):
            checks.append((i+1,label,F('1.48')*F(row[index],2**50)+F('1e-10'),F(fields[i][j],10**5)))
        for j,label in enumerate(scalar_labels):
            checks.append((i+1,label,F('1.60')*F(row[j+7],2**50),F(scalar_bounds[j],10**11)))
else:raise ValueError(kind)
out={'kind':kind,'source':str(Path(path).resolve()),'count':len(checks),
     'all_strictly_pass':all(v<b for _,_,v,b in checks),
     'checks':[{'row':i,'input':n,'certified_upper':str(v),'required_upper':str(b),
                'diagnostic_upper':float(v),'pass':v<b} for i,n,v,b in checks]}
print(json.dumps(out,indent=2))
if not out['all_strictly_pass']:raise SystemExit(1)
