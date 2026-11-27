"""Arb certificates for CG prescriptions using the full deposited radius decimals."""
from fractions import Fraction
from math import comb

from flint import arb, arb_mat, ctx, fmpq

from verify import HERE, polynomial, variations


def ball(q):
    q = Fraction(q)
    return arb(fmpq(q.numerator, q.denominator))


def laguerre_at(t, alpha, degree):
    """Value and argument derivative via the Laguerre recurrence."""
    previous, value = arb(0), arb(1)
    prev_derivative, derivative = arb(0), arb(0)
    values, derivatives = [value], [derivative]
    for n in range(degree):
        factor = 2*n + 1 + alpha - t
        previous, value = value, (factor*value - (n+alpha)*previous)/(n+1)
        prev_derivative, derivative = (
            derivative, (factor*derivative - previous - (n+alpha)*prev_derivative)/(n+1)
        )
        if n % 2:
            values.append(value)
            derivatives.append(derivative)
    return values, derivatives


def deflate(poly, root):
    # Remainder vanishes identically by Hermite interpolation (or P(0)=0).
    next_coeff = arb(0)
    result = []
    for coeff in reversed(poly[1:]):
        next_coeff = coeff + root*next_coeff
        result.append(next_coeff)
    return result[::-1]


def evaluate(poly, x):
    value = arb(0)
    for coeff in reversed(poly):
        value = value*x + coeff
    return value


def sign(value):
    if value > 0:
        return 1
    if value < 0:
        return -1
    if value.is_zero():
        return 0
    raise ArithmeticError("Unresolved interval sign")


def descartes_bound(coeffs, depth=0):
    changes = variations(map(sign, coeffs))
    if changes <= 1:
        return changes
    if depth == 80:
        raise ArithmeticError("Subdivision did not isolate signs")
    row = list(coeffs)
    left, right = [], []
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(a+b)/2 for a, b in zip(row, row[1:])]
    if sign(left[-1]) == 0:
        raise ArithmeticError("Exact root at a subdivision endpoint")
    return descartes_bound(left, depth+1) + descartes_bound(right[::-1], depth+1)


def verify(dimension, name):
    header, crossing, *contacts = (HERE / name).read_text().splitlines()
    degree = 4*len(contacts) + 2
    alpha = ball(Fraction(dimension, 2)-1)
    nodes = [2*arb.pi()*ball(radius)**2 for radius in contacts]
    rows = [laguerre_at(arb(0), alpha, degree)[0]]
    for node in nodes:
        rows.extend(laguerre_at(node, alpha, degree))
    # A successful verified Arb solve certifies nonsingularity of the interval
    # matrix. Fix the top Laguerre weight to exactly +1.
    solution = arb_mat([row[:-1] for row in rows]).solve(arb_mat([[-row[-1]] for row in rows]))
    weights = [solution[i, 0] for i in range(len(rows))] + [arb(1)]
    basis = [[ball(c) for c in polynomial(dimension, n)] for n in range(0, degree+1, 2)]
    full = [sum((weight*p[j] for weight, p in zip(weights, basis) if len(p) > j), arb(0))
            for j in range(degree+1)]
    if not full[-1] > 0:
        raise ArithmeticError("Unresolved leading sign")
    reduced = deflate(full, arb(0))
    for node in nodes:
        reduced = deflate(deflate(reduced, node), node)

    radius = Fraction(crossing)
    scale = 10**70
    center = radius*scale
    floor = center.numerator // center.denominator
    rlo, rhi = Fraction(floor-1, scale), Fraction(floor+2, scale)
    lo, hi = [2*arb.pi()*ball(r)**2 for r in (rlo, rhi)]
    if not (0 < lo and all(hi < node for node in nodes)
            and evaluate(reduced, lo) < 0 and evaluate(reduced, hi) > 0):
        raise ArithmeticError("Strict crossing endpoints did not verify")
    top = len(reduced)-1
    # t = lo + y/(1-y). Positive denominator maps (lo,+infinity) to (0,1).
    bernstein = [
        sum((reduced[j]*comb(j, i)*lo**(j-i) for j in range(i, top+1)), arb(0))/comb(top, i)
        for i in range(top+1)
    ]
    count = descartes_bound(bernstein)
    if count != 1:
        raise ArithmeticError(f"Expected exactly one root, bound is {count}")
    print(f"{header} degree={degree}, root count={count}")
    print(f"  r lower={floor-1}/{scale}, upper={floor+2}/{scale}")
    print(f"  t lower ball={lo.str(75)}, upper ball={hi.str(75)}")


if __name__ == "__main__":
    ctx.dps = 500
    verify(3, "cg-d3-radii.txt")
    verify(4, "cg-d4-radii.txt")
    for k in (33, 34, 35):
        verify(4, f"cg-d4-k{k}-radii.txt")
