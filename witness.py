"""Exact rational verifications of strict alternating signs in eleven.json."""
import json
from pathlib import Path
from fractions import Fraction as F
from copy import deepcopy

def need(x):
    if not x:raise ArithmeticError("invalid witness or failed sign")

def value(w,m):
    z=F(m,1000)
    return sum(c/(z**j-1) for j,c in enumerate(w,6))

def check(data):
    need(type(data) is dict and set(data)=={'weights','points'})
    w=data['weights'];points=data['points']
    need(type(w) is list and len(w)==10 and type(points) is list and len(points)==12)
    need(all(type(c) is int and c for c in w+points))
    need(sum(c>0 for c in w)==5)
    prev=1000
    signs=[]
    for m in points:
        need(m>prev)
        v=value(w,m)
        need(v!=0)
        signs.append(1 if v>0 else -1)
        prev=m
    need(all(a*b<0 for a,b in zip(signs,signs[1:])))
    return signs

if __name__=='__main__':
    data=json.loads(Path("eleven.json").read_text())
    print("rational witness signs",check(data))
    bad=[{},None,[],dict(data,extra=True)]
    for key in data:
        for v in [True,0.5,[],None,"10"]:
            b=deepcopy(data)
            b[key][2]=v
            bad.append(b)
        bad.append(dict(data,**{key:data[key][1:]}))
    for i in range(10):
        b=deepcopy(data);b['weights'][i]+=100000
        bad.append(b)
    for i in range(1,12):
        b=deepcopy(data);b['points'][i]=b['points'][i-1]
        bad.append(b)
    for b in bad:
        try:check(b)
        except ArithmeticError:continue
        raise ArithmeticError("altered data accepted")
    print(len(bad),"altered records rejected")
