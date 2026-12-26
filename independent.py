"""Independent checks by real-root isolation and direct log derivatives."""
import sympy as s
from flint import arb_series as S,arb as B,arb_mat,ctx
import json
from pathlib import Path
data=json.loads(Path("eleven.json").read_text())
z=s.Symbol("z")
f=sum(v/(z**j-1) for j,v in enumerate(data['weights'],6))
poly=s.Poly(s.cancel(f).as_numer_denom()[0],z)
isolated=poly.intervals(inf=1,eps=s.Rational(1,10**8))
if not (len(isolated)==11 and all(a>1 and b>a and n==1 for (a,b),n in isolated)):raise ArithmeticError(isolated)
print("reduced numerator degree",poly.degree(),"simple real roots above one",len(isolated))
for (lo,hi),n in isolated:print("  z in",lo,hi)

ctx.prec=960
ctx.cap=21
from math import factorial
tests=0
for t in ('0.125','1','4','5','6','6.25','6.5','7','9','18','40'):
    # F(log t + u) and direct signed Hankel determinant.
    q=1/((S([0,1]).exp()*B(t)).exp()-1)
    d=[factorial(k)*q[k] for k in range(19)]
    for n in range(1,11):
        A=arb_mat([[d[i+j] for j in range(n)] for i in range(n)])
        sign=-1 if n==10 and t in ('6','6.25','6.5') else 1
        if not A.det()*(-1)**(n*(n-1)//2)*sign>0:raise ArithmeticError((t,n))
        tests+=1
print(tests,"independent Wronskian signs agree")
