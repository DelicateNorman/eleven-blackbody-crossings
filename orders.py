"""Exact local Wronskians and an all-orders Taylor sign certificate through order ten."""
from flint import fmpz_mpoly_ctx,fmpz
from math import factorial,prod
from fractions import Fraction as F

def need(v):
    if not v:raise ArithmeticError("failed order certificate")

R=fmpz_mpoly_ctx.get(['x','y'])
x,y=R.gens()
def D(f):return x*(f.derivative(0)+y*f.derivative(1))
def polys():
    prev=f=R.constant(1)
    for n in range(1,11):
        factor=x**(n*(n-1)//2)*y**(n-1)
        P=f/factor
        need(factor*P==f)
        yield n,P
        if n==10:break
        u=D(f)
        right=(y-1)**2*(u*u-f*D(u))+n*n*x*y*(y-1-x)*f*f
        nxt=right/prev
        need(nxt*prev==right)
        prev,f=f,nxt

def series(n,g,M):
    coeff={(int(i),int(j)):c for (i,j),c in g.to_dict().items()}
    m=(n-1)**2
    top=coeff[0,m]
    need(top>0)
    # A[l] is l! times the Taylor coefficient, hence integral.
    A=[fmpz(0)]*(M+1)
    other=fmpz(0)
    for (i,j),a in coeff.items():
        need(i<M)
        if (i,j)!=(0,m):
            need(j<m and i*m<=(M+1)*(m-j))
            other+=abs(a)*prod(range(M-i+1,M+1))*fmpz(j)**(M-i)
        v=a*factorial(i)
        for l in range(i,M+1):
            A[l]+=v
            if j==0:break
            v=v*j*(l+1)//(l+1-i)
    need(other<top*fmpz(m)**M)
    blocks=[]
    for k,w in enumerate(A):
        if not w:continue
        sign=1 if w>0 else -1
        if not blocks or blocks[-1][1]!=sign:blocks.append((k,sign))
    return blocks

def at(g,t):
    # Exact rational enclosure of exp(t) by 90 terms plus a geometric tail.
    lo=sum(F(t**k,factorial(k)) for k in range(91))
    hi=lo+F(t**91,factorial(91))/(1-F(t,92))
    data={(int(i),int(j)):int(a) for (i,j),a in g.to_dict().items()}
    b=[0]*(1+max(j for i,j in data))
    for (i,j),a in data.items():b[j]+=a*t**i
    l=sum(a*(lo if a>0 else hi)**j for j,a in enumerate(b))
    u=sum(a*(hi if a>0 else lo)**j for j,a in enumerate(b))
    need(l*u>0 and l<=u)
    return 1 if l>0 else -1

if __name__=='__main__':
    M=[0,0,10,30,60,160,280,480,780,1150,1600]
    for n,g in polys():
        if n==1:
            need(g==1);continue
        blocks=series(n,g,M[n])
        v=n*n+(n-2)**2-1-n*(n-1)//2
        need(blocks==[(v,1)]+([(469,-1),(541,1)] if n==10 else []))
        print("order",n,"degree",g.degrees(),"cut",M[n],"sign blocks",blocks,flush=True)
        if n==10:
            signs=[at(g,t) for t in (5,6,7)]
            need(signs==[1,-1,1])
            print("order 10 at 5,6,7",signs)
