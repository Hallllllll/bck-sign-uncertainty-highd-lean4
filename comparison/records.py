"""Emit the exact improvement margins for the three released rational bounds."""
import csv
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
PI_UP = Q('3.141592653589793238462643383279502884197169399375105820974945')
PI_LO = Q('3.141592653589793238462643383279502884197169399375105820974944')


def arctan_bracket(q):
    partial = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(60))
    return partial, partial + Q(1, 121*q**121)


def checked_pi():
    a, b = arctan_bracket(5)
    c, d = arctan_bracket(239)
    if not PI_LO < 16*a-4*d < 16*b-4*c < PI_UP:
        raise ArithmeticError('Machin identity enclosure failed')


def main():
    checked_pi()
    writer=csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    writer.writerow(('dimension','degree','last_root_lower_t','cutoff_t','squared_upper',
                     'published_radius','published_squared_minus_upper','old_witness_or_class_lower_t',
                     'guaranteed_gain_vs_actual_squared_radius','old_degree26_upper_minus_upper'))
    old=json.loads((ROOT/'data/witness.json').read_text())
    grid=old['root_grid']
    comparisons=[
        (2,'degree128-lp-lifted','0.756206237',Q(grid['lower'],grid['denominator'])),
        (3,'degree112-hermite','0.887864',Q(4953047123032886977768372940770127777,10**36)),
        (4,'degree144-hermite','0.965953',Q(5862620016201579740775469337287272149,10**36))]
    for dim,name,published,threshold in comparisons:
        data=json.loads((ROOT/'route_a/data'/f'd{dim}'/(name+'.json')).read_text())
        a,b=map(Q,data['bracket'])
        u=Q(data['upper'])
        public_gain=Q(published)**2-u
        actual_gain=threshold/(2*PI_UP)-u
        if not (Q(0)<b-a<=Q(1,10**20) and b/(2*PI_LO)<=u and min(actual_gain,public_gain)>0):
            raise ArithmeticError(f'Comparison failed in dimension {dim}')
        writer.writerow((dim,len(data['powers'])-1,a,b,u,published,public_gain,threshold,actual_gain,
                         Q('0.57162933910262291057')-u if dim==2 else ''))

if __name__=='__main__':
    main()
