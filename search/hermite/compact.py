"""Compact rational Hermite candidates near a finite Laguerre extremizer.

Discovery rounds a verified Arb solve to rational Laguerre weights. Acceptance
rebuilds the polynomial and checks closed intervals using rational arithmetic.
At each old contact the imposed strictly positive slack protects the tail
against coefficient rounding. Sign checks can start at either endpoint.
"""
import argparse
import json
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
from flint import arb, arb_mat, ctx, fmpq, fmpq_poly

SEED = Q('3.1415926535897932384626433832795028841971693993751058209749445923078164')
CLASS = {3: Q(4953047123032886977768372940770127777,10**36),
         4: Q(5862620016201579740775469337287272149,10**36)}


def rat(x):
    x=Q(x)
    return fmpq(x.numerator,x.denominator)


def values(x, d, n):
    alpha=arb(d)/2-1
    f,g,df,dg=arb(0),arb(1),arb(0),arb(0)
    ps,ds=[g],[dg]
    for k in range(n):
        v=2*k+1+alpha-x
        f,g,df,dg=g,(v*g-(k+alpha)*f)/(k+1),dg,(v*dg-g-(k+alpha)*df)/(k+1)
        if k%2:ps.append(g);ds.append(dg)
    return ps,ds


def poly(d,ws):
    a=fmpq(d,2)-1
    x=fmpq_poly([0,1])
    p,L,prev=fmpq_poly(),fmpq_poly([1]),fmpq_poly()
    for k in range(2*len(ws)-1):
        if k%2==0:p+=ws[k//2]*L
        prev,L=L,((2*k+1+a-x)*L-(k+a)*prev)/(k+1)
    return p


def centered(p,a,width,orientation):
    coeff=p(fmpq_poly([rat(a),orientation]))
    bound=fmpq(0)
    w=rat(width)
    for c in reversed(list(coeff)):
        bound=c+w*min(0,bound)
    return bound>=0


def cover(p,start,centers):
    end=Q(2*max(ceil(centers[-1]),2*p.degree()))
    while min(p(fmpq_poly([rat(end),1])))<0:
        end*=2
        if end>10**10: raise ValueError('far ray exceeded search range')
    boundaries=[start]+centers+[end]
    stack=list(reversed([(a,b,0) for a,b in zip(boundaries,boundaries[1:])]))
    cuts=[]
    while stack:
        a,b,depth=stack.pop()
        if p(rat(a))<0 or p(rat(b))<0:raise ValueError(f'negative endpoint in [{float(a)}, {float(b)}]')
        if centered(p,a,b-a,1): cuts.append((b,'L'))
        elif centered(p,b,b-a,-1):cuts.append((b,'R'))
        else:
            if depth>48:raise ValueError('too many interval subdivisions')
            mid=(a+b)/2
            stack.extend([(mid,b,depth+1),(a,mid,depth+1)])
    return cuts


def construct(d,src,out,exp):
    contacts=[Q(round(2*SEED*Q(z)**2*10**36),10**36) for z in src.read_text().splitlines()[2:]]
    n=4*len(contacts)+4
    T=CLASS[d]-Q(1,10**exp)
    # Floor to a fine grid to make high-precision replay inexpensive.
    T=Q(T.numerator*10**45//T.denominator,10**45)
    delta=arb(rat(Q(1,10**(exp+5))))
    vt,dt=values(arb(rat(T)),d,n)
    rows=[values(arb(0),d,n)[0],vt,dt]
    rhs=[-delta,delta,arb(1)]
    for c in contacts:
        x=arb(rat(c))
        v,der=values(x,d,n)
        rows.extend((v,der));rhs.extend((delta*(x/2).exp(),arb(0)))
    sol=arb_mat(rows).solve(arb_mat([[v] for v in rhs]),algorithm='precond')
    grid=10**320
    ws=[]
    for j in range(len(rows)):
        w=(sol[j,0]*grid+fmpq(1,2)).floor().unique_fmpz()
        if w is None: raise ArithmeticError('rounding unresolved')
        ws.append(fmpq(w,grid))
    if ws[-1]<=0:raise ValueError('negative highest mode')
    p=poly(d,ws)
    if not (p[0]<0 and p(rat(T))>0):raise ValueError('origin or cutoff sign')
    # Exact simple-root isolator, adapted to the requested squared-radius margin.
    left=T-Q(1,10**exp); right=T
    if not p(rat(left))<0 or not centered(p.derivative(),left,right-left,1):
        raise ValueError('local derivative or negative left endpoint')
    scale=10**max(34,exp+10)
    lo=left.numerator*scale//left.denominator
    hi=ceil(right*scale)
    while hi-lo>1:
        mid=(lo+hi)//2
        if p(fmpq(mid,scale))<0:lo=mid
        else:hi=mid
    low,t=Q(lo,scale),Q(hi,scale)
    if not (p(rat(low))<0<p(rat(t)) and p(rat(T))>0):raise ValueError('lost strict root signs')
    # Try sample rejections before computing full rational interval cover.
    for a,b in zip([t]+contacts,contacts+[2*contacts[-1]]):
        for j in (1,2,3):
            if p(rat(a+(b-a)*j/4))<0:raise ValueError(f'negative off-contact sample at {float(a+(b-a)*j/4)}')
    cuts=cover(p,t,contacts)
    record=dict(dimension=d,degree=n,weights=list(map(str,ws)),bracket=list(map(str,(low,t))),
                origin=str(p[0]),centers=list(map(str,contacts)),cuts=[[str(x),direction] for x,direction in cuts])
    outfile=out/f'd{d}-p{exp}.log'
    outfile.write_text(json.dumps(record)+'\n')
    print(f'VERIFIED d={d} degree={n} exp={exp} lower={low} cutoff={t} cuts={len(cuts)} output={outfile.name}',flush=True)
    return True


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('d',type=int,choices=(3,4))
    parser.add_argument('contact_file',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('exponents',type=int,nargs='+')
    args=parser.parse_args()
    ctx.dps=850
    for exp in args.exponents:
        try:
            if construct(args.d,args.contact_file,args.out,exp): return
        except (ValueError,ArithmeticError) as err:
            print(f'rejected d={args.d} exp={exp} reason={err}',flush=True)
    raise SystemExit(3)


if __name__=='__main__':main()
