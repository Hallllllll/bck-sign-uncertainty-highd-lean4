"""Prove lower thresholds for every even-Laguerre witness in two finite spans.

The deposited decimals only suggest quadrature nodes. Once those rational
nodes are chosen, the asserted obstruction is universal within its span.
Arb's verified interval solve encloses the true solution of the square
rational linear system and proves all its weights strictly positive.
"""
from fractions import Fraction
from pathlib import Path
from flint import arb, arb_mat, ctx, fmpq

ROOT = Path(__file__).resolve().parents[1]
# This rational seed for the nodes need not satisfy any inequality involving pi.
SEED = Fraction('3.1415926535897932384626433832795028841971693993751058209749445923078164')


def even_modes(t, dimension, degree):
    alpha = arb(dimension) / 2 - 1
    prev, curr = arb(0), arb(1)
    even = [curr]
    for n in range(degree):
        prev, curr = curr, ((2*n + 1 + alpha - t)*curr - (n + alpha)*prev)/(n + 1)
        if n % 2:
            even.append(curr)
    return even


def certify(dimension, name):
    radii = (ROOT / 'baseline' / name).read_text().splitlines()[1:]
    grid = 10**36
    nodes = []
    for literal in radii:
        center = round(2 * SEED * Fraction(literal)**2 * grid)
        nodes.extend([Fraction(center-1, grid), Fraction(center+1, grid)])
    if sorted(set(nodes)) != nodes or nodes[0] <= 0:
        raise ArithmeticError('Quadrature nodes must be distinct, positive and ordered')
    degree = 2 * (len(nodes)-1)
    columns = [even_modes(arb(fmpq(x.numerator,x.denominator)),dimension,degree) for x in nodes]
    matrix = arb_mat([list(row) for row in zip(*columns)])
    rhs = arb_mat([[y] for y in even_modes(arb(0),dimension,degree)])
    weights = matrix.solve(rhs, algorithm="precond")
    if not all(weights[i,0] > 0 for i in range(len(nodes))):
        raise ArithmeticError('Weights failed strict interval positivity')
    smallest = min((weights[i,0] for i in range(len(nodes))),key=lambda x:float(x.mid()))
    print(f'd={dimension} degree={degree} modes={len(nodes)} smallest certified node={nodes[0]}')
    print(f'  all quadrature weights strictly positive; smallest weight enclosure {smallest.str(22)}')
    print(f'  minimum forced zero multiplicity {1+2*(len(nodes)-1)} exceeds degree {degree}')
    next_values = [even_modes(arb(fmpq(x.numerator, x.denominator)), dimension, degree+2)[-1]
                   for x in nodes]
    residual = even_modes(arb(0), dimension, degree+2)[-1] - sum(
        (weights[i,0] * v for i,v in enumerate(next_values)), arb(0))
    if not (residual > 0 or residual < 0):
        raise ArithmeticError('Next even moment sign unresolved')
    print(f'  extra even mode {degree+2}: value at zero minus quadrature = {residual.str(24)}')
    if residual > 0:
        print(f'  same lower threshold also excludes degree {degree+2} with positive leading coefficient')



if __name__ == '__main__':
    ctx.dps = 1000
    certify(3,'cg-d3-radii.txt')
    certify(4,'cg-d4-k35-radii.txt')
