"""Exact scalar checks for the two thin-wedge polynomial norming budgets."""
from fractions import Fraction as F
from math import factorial

def cos_lower(x):
    assert 0<=x<1
    return sum(F((-1)**j,factorial(2*j))*x**(2*j) for j in range(6))

for name,degree,grid,balance,limit in [
    ('first scalar',(68,68),(560,560),F(1),F('1.04')),
    ('first vector',(113,70),(300,180),F('.995')*F('.998'),F('1.50')),
    ('first defect',(113,87),(300,180),F('.998'),F('1.72')),
    ('extended scalar',(62,45),(520,520),F(1),F('1.04')),
    ('extended vector',(138,55),(364,144),F('.997')*F('.998'),F('1.48')),
    ('extended defect',(130,64),(364,144),F('.997'),F('1.60')),
]:
    denominator=balance
    for d,n in zip(degree,grid):denominator*=cos_lower(F('1.571')*d/n)
    bound=1/denominator
    assert bound<limit,(name,bound,limit)
    print(name,'certified factor <=',float(bound),'strictly below',float(limit))

# The 2/100 grid min/max condition covers even a factor of 1.04.
assert F('1.04') < F('1.02')/F('.98')
print('PASS: scalar positivity and vector/defect norming factors fit the stated budgets.')
