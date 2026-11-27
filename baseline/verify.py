"""Exact verification of even-Laguerre witnesses. Python standard library only."""
import json
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import comb, gcd, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
PI = Q('3.14159265358979323846264338327950288419716939937510')


def polynomial(d, n):
    # Coefficients of L_n^(d/2-1)(t), ascending in t.
    coeff = [Q((-1)**n)]
    for j in range(n, 0, -1):
        coeff.append(-coeff[-1] * j * (Q(d, 2) + j - 1) / (n - j + 1))
    from math import factorial
    return [c / factorial(n) for c in reversed(coeff)]


def evaluate(coeff, x):
    result = 0
    for c in reversed(coeff):
        result = result * x + c
    return result


def primitive(coeff):
    den = lcm(*(Q(c).denominator for c in coeff))
    integers = [int(c * den) for c in coeff]
    divisor = gcd(*integers)
    return [c // divisor for c in integers] if divisor else []


def solve(rows):
    # Fraction-free Bareiss elimination, followed by rational back substitution.
    try:
        from flint import fmpz_mat
    except ImportError:
        pass
    else:
        matrix = fmpz_mat([row[:-1] for row in rows])
        rhs = fmpz_mat([[-row[-1]] for row in rows])
        result = matrix.solve(rhs)
        return [Q(int(result[i, 0].numerator), int(result[i, 0].denominator)) for i in range(len(rows))] + [Q(1)]
    previous = 1
    size = len(rows)
    for i in range(size):
        pivot_index = next(j for j in range(i, size) if rows[j][i])
        rows[i], rows[pivot_index] = rows[pivot_index], rows[i]
        pivot = rows[i][i]
        for j in range(i + 1, size):
            for k in range(i + 1, size + 1):
                value, remainder = divmod(pivot * rows[j][k] - rows[j][i] * rows[i][k], previous)
                if remainder:
                    raise ArithmeticError('Nonexact Bareiss division')
                rows[j][k] = value
            rows[j][i] = 0
        previous = pivot
    result = [Q(0)] * size + [Q(1)]
    for i in reversed(range(size)):
        result[i] = -sum(rows[i][j] * result[j] for j in range(i + 1, size + 1)) / rows[i][i]
    return result


def deflate(coeff, root):
    a, b = root.numerator, root.denominator
    # Exact division by b*t-a over Z by Gauss's lemma.
    reduced = [0] * (len(coeff) - 1)
    lead = 0
    for j in reversed(range(len(reduced))):
        lead, rem = divmod(coeff[j + 1] + a * lead, b)
        if rem:
            raise ArithmeticError('Noninteger deflation')
        reduced[j] = lead
    if coeff[0] + a * reduced[0]:
        raise ArithmeticError('Nonzero deflation remainder')
    return reduced


def integer_value(coeff, x):
    a, b = x.numerator, x.denominator
    value, scale = 0, 1
    for c in reversed(coeff):
        value = a * value + scale * c
        scale *= b
    return value


def derivative(coeff):
    return [j*c for j, c in enumerate(coeff) if j]


def variations(values):
    signs = [v > 0 for v in values if v]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def descartes_bound(coeff, depth=0):
    """Upper bound on roots with multiplicity on an open Bernstein interval."""
    changes = variations(coeff)
    if changes < 2:
        return changes
    if depth >= 80:
        raise ArithmeticError('Bernstein subdivision depth exceeded')
    degree = len(coeff) - 1
    left, right = [], []
    for level in range(degree + 1):
        left.append(coeff[0] << (degree - level))
        right.append(coeff[-1] << (degree - level))
        coeff = [a + b for a, b in zip(coeff, coeff[1:])]
    if left[-1] == 0:
        raise ArithmeticError('Root at a subdivision point')
    return descartes_bound(left, depth + 1) + descartes_bound(right[::-1], depth + 1)


def certify(d, nodes, guess):
    degree = 4 * len(nodes) + 2
    basis = [polynomial(d, n) for n in range(0, degree + 1, 2)]
    rows = [primitive([p[0] for p in basis])]
    for node in nodes:
        rows.append(primitive([evaluate(p, node) for p in basis]))
        rows.append(primitive([evaluate(derivative(p), node) for p in basis]))
    coeff = solve(rows)
    integer_coeff = primitive(coeff)
    basis_den = lcm(*(c.denominator for p in basis for c in p))
    integer_basis = [[int(c * basis_den) for c in p] for p in basis]
    full = [sum(c * p[j] for c, p in zip(integer_coeff, integer_basis) if len(p) > j)
            for j in range(degree + 1)]
    divisor = gcd(*full)
    full = [c // divisor for c in full]
    if full[0] or full[-1] <= 0:
        raise ArithmeticError('Wrong origin or leading sign')
    reduced = full
    for node in nodes:
        reduced = deflate(deflate(reduced, node), node)
    reduced = deflate(reduced, Q(0))
    lower, upper = guess - Q(1, 10**16), guess + Q(1, 10**16)
    if not (0 < lower < upper < min(nodes) and integer_value(reduced, lower) < 0 < integer_value(reduced, upper)):
        raise ArithmeticError('Crossing bracket failed')
    a, b = lower.numerator, lower.denominator
    top = len(reduced) - 1
    # t = lower + y/(1-y). Multiply by (1-y)^top to map the ray
    # to 0<y<1 in Bernstein form, clearing positive denominators.
    denominators = [comb(top, i) for i in range(top + 1)]
    common = lcm(*denominators)
    bernstein = [
        (common // denominators[i]) * b**i *
        sum(reduced[j] * comb(j, i) * a**(j-i) * b**(top-j)
            for j in range(i, len(reduced)))
        for i in range(top + 1)
    ]
    counts = descartes_bound(bernstein)
    if counts != 1:
        raise ArithmeticError(f'Expected one root, Descartes upper bound is {counts}')
    for _ in range(30):
        mid = (lower + upper) / 2
        if integer_value(reduced, mid) < 0:
            lower = mid
        else:
            upper = mid
    with localcontext() as ctx:
        ctx.prec = 40
        dec = lambda x: Decimal(x.numerator) / Decimal(x.denominator)
        print(f'd={d} degree={degree}, root count proof={counts}')
        for x, rounding, pi_edge in ((lower, -1, PI + Q(1, 10**50)), (upper, 1, PI)):
            scale = 10**24
            exact_r2 = x / (2 * pi_edge)
            scaled_r2 = exact_r2 * scale
            r2_bound = -rounding * ((-rounding * scaled_r2.numerator) // scaled_r2.denominator)
            from math import isqrt
            scaled_square = exact_r2 * scale**2
            r_bound = isqrt(scaled_square.numerator // scaled_square.denominator)
            if rounding == 1:
                r_bound += 1
            scaled_t = x * scale
            t_bound = -rounding * ((-rounding * scaled_t.numerator) // scaled_t.denominator)
            print(f'  t={dec(Q(t_bound, scale)):.24f}; r²={dec(Q(r2_bound, scale)):.24f}; '
                  f'r={dec(Q(r_bound, scale)):.24f}')


def cg(d, k=None):
    suffix = f'-k{k}' if k else ''
    _, radius, *contacts = (HERE / f'cg-d{d}{suffix}-radii.txt').read_text().splitlines()
    grid = 10**12
    nodes = [Q(round(2 * PI * Q(r)**2 * grid), grid) for r in contacts]
    certify(d, nodes, Q(round(2 * PI * Q(radius)**2 * 10**26), 10**26))


if __name__ == '__main__':
    replay = json.loads((HERE / 'neuralcert-d2-replay.json').read_text())
    certify(2, [2 * Q(t) for t in replay['taus']], 2 * Q(replay['u0']))
    cg(3)
    cg(4)
    for k in (33, 34, 35):
        cg(4, k)
