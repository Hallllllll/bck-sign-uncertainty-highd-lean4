"""Explicit square perturbations of the degree-26 planar Laguerre witness."""
from fractions import Fraction as Q
from math import comb, gcd, lcm
from pathlib import Path
import json
import sys

from flint import fmpq, fmpq_poly
if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

def rat(x):
    x = Q(x)
    return fmpq(x.numerator,x.denominator)

def frac(x):
    return Q(int(x.p),int(x.q))

def laguerre(n, half=False):
    x = fmpq_poly([0, fmpq(1,2) if half else fmpq(1)])
    prev, curr = fmpq_poly(), fmpq_poly([1])
    for k in range(n):
        prev,curr = curr, ((2*k+1-x)*curr-k*prev)/(k+1)
    return curr

def sqweights(n):
    return [Q(comb(2*j,j)*comb(2*(n-j),n-j),4**n) for j in range(n+1)]

def integ(p):
    den = int(p.denom())
    return [int(c*den) for c in p],den

def translated(p,x):
    # Numerators of the full shifted polynomial, with a positive common denominator.
    return integ(p(fmpq_poly([rat(x),1])))[0]

def bounded(p,left,right):
    h,k=(right-left).as_integer_ratio()
    scale,low=1,0
    for a in reversed(translated(p,left)):
        scale*=k
        low=a*scale+h*min(0,low)
    return low>=0

def tail_partition(p, left):
    end = Q(4)
    while end <= left or min(translated(p,end))<0:
        end*=2
        if end>4096: raise ValueError('tail did not resolve')
    cuts=[]
    stack=[(left,end,0)]
    while stack:
        a,b,n=stack.pop()
        if bounded(p,a,b):
            cuts.append(b)
        elif n>=36 or p(rat(a)) < 0 or p(rat(b))<0:
            return None
        else:
            mid=(a+b)/2
            stack.extend([(mid,b,n+1),(a,mid,n+1)])
    return cuts

def sign(poly,x):
    v=poly(rat(x))
    return (v>0)-(v<0)

def main(path,out):
    old=json.loads(Path(path).read_text())
    weights=list(map(Q,old['weights']))
    weights[0] -= Q(999999,10**6)*sum(weights)
    lifted=sum((rat(a)*laguerre(2*n) for n,a in enumerate(weights)),fmpq_poly())
    b=Q('3.60')
    # Subtract the low mode with minimum squared value at the old crossing.
    lowmode=10
    low_square=laguerre(lowmode,True)**2
    low_weights=sqweights(lowmode)
    tests=[Q(i,10**j) for j in (1,2,3,4,5,6,7,8,9,10,11,12) for i in (8,4,2,1)]
    for step in tests:
        rem=lifted-rat(step)*low_square
        cuts=tail_partition(rem,b)
        if cuts is not None:
            break
    else:raise ArithmeticError('No verified remainder')
    print(f'lambda={step} low-cuts={len(cuts)} split={b}',flush=True)
    for m in (32,64,128,256):
        square_root = laguerre(m,True)
        high=rem+rat(step)*square_root**2
        assert high[0] == lifted[0] < 0
        ws=weights+[Q(0)]*(m+1-len(weights))
        for i,w in enumerate(sqweights(m)): ws[i]+=step*w
        for i,w in enumerate(low_weights): ws[i]-=step*w
        assert all(a==b for a,b in zip(sqweights(1),[Q(1,2),Q(1,2)]))
        grid=10**34
        left,right=3*grid,36*grid//10
        assert sign(high,Q(left,grid))<0<sign(high,Q(right,grid))
        while right-left>1:
            mid=(left+right)//2
            if sign(high,Q(mid,grid))<0:left=mid
            else:right=mid
        a,t=Q(left,grid),Q(right,grid)
        # Prove positivity in the short interval to the split and monotonicity in the isolator.
        assert high(rat(a))<0<high(rat(t))
        assert bounded(high,t,b) and bounded(high.derivative(),a,t)
        # Exact basis conversion on every coefficient using the three-term recurrence.
        expanded=fmpq_poly()
        x=fmpq_poly([0,1])
        prev,curr=fmpq_poly(),fmpq_poly([1])
        for k in range(2*m+1):
            if k%2==0: expanded+=rat(ws[k//2])*curr
            prev,curr=curr,((2*k+1-x)*curr-k*prev)/(k+1)
        assert expanded == high
        result=dict(dimension=2,degree=2*m,weights=list(map(str,ws)),bracket=[str(a),str(t)],
                    origin=str(frac(high[0])),lam=str(step),split=str(b),
                    remainder_cuts=list(map(str,cuts)),square_mode=m,subtract_mode=lowmode)
        Path(out,f'degree{2*m}.log').write_text(json.dumps(result)+'\n')
        print(f'degree={2*m} root_lo={a} root_hi={t} strictly_negative_at_zero positivity=certified',flush=True)
if __name__=='__main__':
    main(sys.argv[1],sys.argv[2])
