"""Check the additional scalar links and all angular rows.

Run with assertions: python3 scalar/close-links.py [ANGULAR_LOG]
No spectral compilation or floating point calculations. This consumes the
actual angular output, including all 78 norm entries and 9 intervals.
"""
from fractions import Fraction as F
from pathlib import Path
import importlib.util
import json
import hashlib
import sys

if not __debug__:
    raise SystemExit("Checks require an interpreter without -O")
N = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("angular", N / "inner-angular-output-check.py")
angular = importlib.util.module_from_spec(spec)
spec.loader.exec_module(angular)
logfile = Path(sys.argv[1]) if len(sys.argv)>1 else N.parent / "reference-output/triangle_angular_030_replay_v3_optional.txt"
s = logfile.read_text()
assert "units 10^-9" in s and "units 10^-7" in s
report = angular.check(s)
assert report['norm_components'] == 78 and report['scalar_intervals'] == 9
assert report['status'] == 'PASS'
report['log_sha256'] = hashlib.sha256(logfile.read_bytes()).hexdigest()
# Deliberate negative controls: missing row, duplicate row, exceeding a cap.
line = next(l for l in s.splitlines() if l.startswith("7 t0 ["))
for wrong in (s.replace(line,''),s+'\n'+line,s.replace(line,"7 t0 [27310001,0,0,0]")):
    try:
        angular.check(wrong)
    except ValueError:
        pass
    else:
        raise ArithmeticError("altered angular output was accepted")
# e_j=(3p/2)^(2/3), p> j*pi-1.78.
for j, bound in enumerate(map(F, ('1.60','3.57','5.08','6.39')),1):
    assert (F(3,2)*(j*F('3.14159')-F('1.78')))**2 > bound**3
# The two terms of the pointed appendix must be added.
x = F('0.2')
f = (F('.8')+x/10+F('8.08')*x**2+F('3.54')*x**3)/(4-x*x)
assert f == (1+F('3.54')*x*x)/(2-x)+(1-2*(F('1.1')+x)+(F('1.1')+x)*x)/(4-x*x)
assert f < F('.296')
# Broad sector from w=0 through 1.47; the dropped factor is positive.
u = F('1.47')
assert 2*729*u < 6453 and 729*u**2-6453*u+9680 > 0
assert 81200**2 < 4*44000*40000
# Fixed-apex coordinates.
for end,cap in [('.301','1.14'),('.334','1.20'),('.435','1.60')]:
    k = F(end)**3
    assert k>0 and k<1 and ((1+k)/(1-k))**2 < F(cap)
report.update(negative_controls=3, airy_bounds=4, pointed_cap_upper=str(f),
              broad_range="0 <= w <= 1.47", fixed_tip_ceilings=3)
print(json.dumps(report,indent=2))
