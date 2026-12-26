"""Exact polynomial Wronskians and a confluent sign test for nearby inverse temperatures."""
from flint import fmpz_poly as P,fmpz_mat

def need(v):
    if not v:raise ArithmeticError("failed finite determinant test")
z=P([0,1])
def lattice(betas):
    n=len(betas)
    A=[]
    for m in betas:
        den=z**m-1
        b=P([1])
        row=[]
        for j in range(n):
            row.append(b*den**(n-j-1))
            b=z*(b.derivative()*den-b*(j+1)*den.derivative())
        A.append(row)
    # Fraction-free elimination of the transposed cleared Wronskian.
    previous=P([1])
    for k in range(n-1):
        pivot=A[k][k]
        need(bool(pivot))
        for i in range(k+1,n):
            for j in range(k+1,n):
                p=A[i][j]*pivot-A[i][k]*A[k][j]
                q=p/previous
                need(q*previous==p)
                A[i][j]=q
        previous=pivot
    return A[-1][-1]

def variation(poly):
    data=[(i,1 if x>0 else -1) for i,x in enumerate(poly.coeffs()) if x]
    return [i for j,(i,v) in enumerate(data) if j==0 or data[j-1][1]!=v]

def jet(m):
    # Derivatives at beta=1 and frequency m log(10/9), clearing positive factors.
    A=10**m;B=9**m
    coeff=[0,1]
    out=[]
    for j in range(10):
        out.append((-m)**j*sum(c*B**k*A**(j+1-k) for k,c in enumerate(coeff))*(A-B)**(9-j))
        nxt=[0]*(len(coeff)+1)
        for k,c in enumerate(coeff):
            nxt[k]+=k*c;nxt[k+1]+=(j+1-k)*c
        coeff=nxt
    return out

if __name__=='__main__':
    for k,start in [(1,[118]),(6,[118,405,452])]:
        U=lattice(range(k,k+10))
        blocks=variation(U(z+1))
        need(blocks==start)
        print("integer inverse temperatures",k,"through",k+9,"degree",U.degree(),"blocks",blocks)
    rows=[jet(m) for m in range(56,65)]
    signs=[]
    for m in [1,20,90,150]:
        d=fmpz_mat(rows+[jet(m)]).det()
        signs.append(int(d>0)-int(d<0))
    need(signs==[1,-1,1,-1])
    print("centered confluent determinants",signs)
