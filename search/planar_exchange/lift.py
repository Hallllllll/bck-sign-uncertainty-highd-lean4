"""Tighten a planar exchange solution at the origin and certify its last crossing.

Input coefficients use even ordinary Laguerre modes. The LP samples contacts in
u = pi*r^2, whereas all exact output polynomials and intervals use t = 2*u.
"""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

from flint import fmpq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'hermite'))
from compact import centered, cover, poly, rat


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('destination', type=Path)
    args = parser.parse_args()
    src = json.loads(args.source.read_text())
    weights = [Q(round(Q(w)*10**65), 10**65) for w in src['coeff_decimal']]
    if sum(weights) >= 0:
        raise ValueError('Expected a negative origin')
    weights[0] -= Q(999999,1000000) * sum(weights)
    p = poly(2, list(map(rat, weights)))
    grid = 10**34
    lo, hi = 3*grid, 36*grid//10
    if not p(fmpq(lo,grid)) < 0 < p(fmpq(hi,grid)):
        raise ValueError('Initial crossing bracket')
    while hi-lo > 1:
        mid = (lo+hi)//2
        if p(fmpq(mid,grid)) < 0: lo = mid
        else: hi = mid
    a, b = Q(lo,grid), Q(hi,grid)
    if not p(rat(a)) < 0 < p(rat(b)) or not centered(p.derivative(),a,b-a,1):
        raise ValueError('Strict endpoint signs and monotonicity')
    roots = sorted({Q(round(Q(c)*2*10**12),10**12) for c in src['contact_decimal'] if Q(c)*2 > b})
    cert = dict(dimension=2,degree=p.degree(),weights=list(map(str,weights)),
                bracket=list(map(str,(a,b))),origin=str(p[0]),centers=list(map(str,roots)))
    print(f'd={p.degree()} last-crossing candidate {a} < t < {b}',flush=True)
    cuts=cover(p,b,roots)
    cert['cuts']=[[str(x), how] for x,how in cuts]
    args.destination.write_text(json.dumps(cert)+'\n')
    print(f'PASS exact full-ray cover of {len(cuts)} intervals',flush=True)

if __name__=='__main__':
    main()
