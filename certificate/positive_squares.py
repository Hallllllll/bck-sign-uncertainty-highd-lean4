"""Recover two rational squares and a positive-coefficient remainder on a ray.

Arb proposes coefficients. Exact rational polynomial arithmetic checks the
entire identity and every remainder coefficient before exporting anything.
The square construction is the product identity for a^2 + (v-a0)b^2.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import factorial, gcd, lcm
from pathlib import Path
import json
import sys
from flint import arb, arb_poly, ctx, fmpq, fmpq_poly

if hasattr(sys,'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)


def rat(x):
    x=Q(x)
    return fmpq(x.numerator,x.denominator)


def expansion(d,ws):
    alpha=fmpq(d,2)-1
    x=fmpq_poly([0,1])
    p,prev,L=fmpq_poly(),fmpq_poly(),fmpq_poly([1])
    for k in range(2*len(ws)-1):
        if k%2==0:p+=rat(ws[k//2])*L
        prev,L=L,((2*k+1+alpha-x)*L-(k+alpha)*prev)/(k+1)
    return p


def integral(p):
    den=int(p.denom())
    return [int(c*den) for c in p],den


def rounded(poly,den):
    return fmpq_poly([fmpq(((c*den).mid()+fmpq(1,2)).floor().unique_fmpz(),den) for c in poly])


def build(source,output,scale,precision,round_digits,slack_digits):
    ctx.dps=precision
    data=json.loads(source.read_text())
    d=data['dimension']
    ws=list(map(Q,data['weights']))
    P=expansion(d,ws)
    n=P.degree()
    t=Q(data['bracket'][1])
    a=rat(t/scale)
    var=fmpq_poly([0,1])
    base=P(scale*var)
    slack=fmpq(1,10**slack_digits)
    h=base-fmpq_poly([slack]*(n+1))
    if h(a)<=0 or h[n]<=0:
        raise ValueError('Choose smaller slack')
    A=arb_poly([1]); B=arb_poly()
    z=arb_poly([-arb(a),1])
    roots=h.complex_roots()
    count=0
    for root,mult in roots:
        if root.imag.is_zero():
            constant=arb(a)-root.real
            if not constant>0: raise ArithmeticError('A real zero of the slack polynomial enters the ray')
            C=arb_poly([constant.sqrt()]); E=arb_poly([1])
            count+=mult
        elif root.imag>0:
            x=root.real-arb(a); radius=(x*x+root.imag*root.imag).sqrt()
            C=z-arb_poly([radius])
            # Equivalent to sqrt(2*(radius-x)), avoiding near-real cancellation.
            e=(2*(radius-x)).sqrt() if x<0 else root.imag*(2/(radius+x)).sqrt()
            E=arb_poly([e]); count+=2*mult
        elif root.imag<0:continue
        else:raise ArithmeticError('unresolved imaginary part')
        for _ in range(mult):
            A,B=A*C-z*B*E,A*E+B*C
    if count!=n:raise ArithmeticError('incomplete root count')
    factor=arb(h[n]).sqrt()
    grid=10**round_digits
    ap=rounded(A*factor,grid)
    bp=rounded(B*factor,grid)
    residual=base-ap**2-(var-a)*bp**2
    if len(residual)!=n+1 or not all(c>=0 for c in residual):
        raise ArithmeticError('residual has negative coefficients; increase recovery precision')
    inv=fmpq_poly([0,fmpq(1,scale)])
    fulls=[integral(poly(inv)) for poly in (ap,bp,residual)]
    (hp,hD),(kp,kD),(rr,rD)=fulls
    weights=[w/(2**(2*i)*factorial(2*i)) for i,w in enumerate(ws)]
    top=lcm(*(w.denominator for w in weights))
    powers,den=integral(P*top)
    if den!=1:raise ArithmeticError('integer Laguerre expansion')
    weights=[int(w*top) for w in weights]
    scales=[Q(top,hD*hD),Q(top,scale*t.denominator*kD*kD),Q(top,rD)]
    left=lcm(*(s.denominator for s in scales))
    sh,sk,sr=(int(s*left) for s in scales)
    # Recheck the exact identity in the original t variable.
    if left*fmpq_poly(powers)!=(sh*fmpq_poly(hp)**2+sk*(t.denominator*var-t.numerator)*fmpq_poly(kp)**2+sr*fmpq_poly(rr)):
        raise ArithmeticError('integer identity mismatch')
    output.write_text(json.dumps(dict(dimension=d,degree=n,weights=weights,powers=powers,H=hp,K=kp,
        R=rr,A=t.numerator,D=t.denominator,left=left,sh=sh,sk=sk,sr=sr,bracket=data['bracket']),
        separators=(',',':'))+'\n')
    print(f'PASS d={d} degree={n}: two exact squares, {len(rr)} nonnegative residual coefficients.',flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--scale',type=int,default=1024)
    parser.add_argument('--precision',type=int,default=750)
    parser.add_argument('--round-digits',type=int,default=280)
    parser.add_argument('--slack-digits',type=int,default=75)
    args=parser.parse_args()
    build(args.source,args.output,args.scale,args.precision,args.round_digits,args.slack_digits)
