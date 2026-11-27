"""Check a lower bound for the last crossing of every degree-22 d=2 plus witness.

If P is nonnegative on [3593/1000, infinity) and P(0) <= 0, the positive
quadrature identity P(0) = sum_j w_j P(x_j) forces twelve distinct zeros.
At least eleven are interior zeros of an everywhere nonnegative differentiable
function there, hence double. The total multiplicity is at least 23.
"""
from fractions import Fraction
import json
from pathlib import Path


def laguerre(n, x):
    current, previous = Fraction(1), Fraction(0)
    for k in range(n):
        previous, current = current, ((2 * k + 1 - x) * current - k * previous) / (k + 1)
    return current


def check():
    data = json.loads(Path(__file__).with_name('degree22.json').read_text())
    nodes = list(map(Fraction, data['nodes']))
    weights = list(map(Fraction, data['weights']))
    if len(nodes) != len(weights) or len(nodes) != len(set(nodes)) or len(nodes) != 12:
        raise ValueError('Expected twelve distinct nodes and corresponding weights')
    if min(nodes) != Fraction(3593, 1000) or min(weights) <= 0:
        raise ValueError('Node or weight sign check failed')
    for n in range(0, 23, 2):
        moment = sum(w * laguerre(n, x) for x, w in zip(nodes, weights))
        if moment != laguerre(n, Fraction(0)):
            raise ValueError(f'Incorrect moment in Laguerre mode {n}')
    print('d=2, all 12 even Laguerre moments through 22 exact, weights positive')
    print('Every nonzero admissible degree-at-most-22 witness has last crossing t > 3593/1000')


if __name__ == '__main__':
    check()
