"""Exact Route A certificate replay using generalized Laguerre and Descartes."""
import argparse
import json
import sys
from fractions import Fraction as Q
from math import comb, factorial, lcm, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from baseline.verify import deflate, descartes_bound, integer_value, polynomial, primitive

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def atan_bounds(n):
    total = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(60))
    return total, total + Q(1, 121*n**121)


def pi_bounds():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    return 16*a - 4*d, 16*b - 4*c


def comparison(dimension, pi_lower, pi_upper):
    if dimension == 2:
        frozen = json.loads((ROOT / "data/witness.json").read_text())
        grid = frozen["root_grid"]
        left = Q(grid["lower"], grid["denominator"])
        return left, left / (2*pi_upper), Q("0.756206237")**2
    k = {3: 27, 4: 35}[dimension]
    rows = (ROOT / "baseline/deposited-roots.txt").read_text().splitlines()
    index = next(i for i, row in enumerate(rows)
                 if row.startswith(f"s = 1, d = {dimension}, k = {k}:"))
    r = Q(rows[index+1].split("lower=")[1].split(",")[0])
    span_lower = Q({
        3: 4953047123032886977768372940770127777,
        4: 5862620016201579740775469337287272149,
    }[dimension], 10**36)
    return min(2*pi_lower*r*r, span_lower), min(r*r, span_lower/(2*pi_upper)), Q({3: "0.887864", 4: "0.965953"}[dimension])**2


def expansion(dimension, weights):
    modes = [polynomial(dimension, 2*i) for i in range(len(weights))]
    mode_scale = 2**(2*len(weights)-2)*factorial(2*len(weights)-2)
    weight_scale = lcm(*(w.denominator for w in weights))
    integers = [int(w*weight_scale) for w in weights]
    scaled_modes = [[int(c*mode_scale) for c in p] for p in modes]
    return [Q(sum(w*p[j] for w, p in zip(integers, scaled_modes) if j < len(p)),
              mode_scale*weight_scale) for j in range(len(modes[-1]))]


def integer_shift(poly, cutoff):
    a, b = cutoff.numerator, cutoff.denominator
    # Horner shift computes b^degree P(cutoff + y).
    shifted = [poly[-1]]
    scale = 1
    for c in reversed(poly[:-1]):
        scale *= b
        shifted = [a*shifted[0] + c*scale] + [
            a*v + b*u for u, v in zip(shifted, shifted[1:])
        ] + [b*shifted[-1]]
    return shifted


def bernstein_ray(poly, cutoff):
    """Integer Bernstein coordinates up to a common positive scale."""
    degree = len(poly)-1
    shifted = integer_shift(poly, cutoff)
    divisors = [comb(degree, j) for j in range(degree+1)]
    common = lcm(*divisors)
    return primitive([Q(c*(common//divisor)) for c, divisor in zip(shifted, divisors)])


def split(coeff):
    degree = len(coeff)-1
    left, right = [], []
    for level in range(degree+1):
        left.append(coeff[0] << (degree-level))
        right.append(coeff[-1] << (degree-level))
        coeff = [a+b for a, b in zip(coeff, coeff[1:])]
    return left, right[::-1]


def positivity_partition(coeff):
    """Return dyadic leaf addresses in the compactified ray, in order."""
    pending = [("", coeff)]
    leaves = []
    while pending:
        path, values = pending.pop()
        if min(values) >= 0:
            leaves.append(path)
            continue
        require(len(path) < 160 and values[0] >= 0 and values[-1] >= 0,
                "Could not certify ray positivity")
        first, second = split(values)
        pending.extend(((path+"1", second), (path+"0", first)))
    return leaves


def interval_lower(shifted, width):
    """Exact lower Horner bound, using a point-independent positive scale."""
    a, b = width.numerator, width.denominator
    scale, lower = 1, 0
    for c in reversed(shifted):
        scale *= b
        lower = c*scale + a*min(0, lower)
    return lower

def interval_positive(shifted, width):
    return interval_lower(shifted, width) >= 0


def interval_cuts(poly, cutoff):
    """Finite rational interval cuts followed by a nonnegative shifted ray."""
    if min(integer_shift(poly, cutoff)) >= 0:
        return []
    end = Q(2)
    for _ in range(160):
        if end > cutoff and min(integer_shift(poly, end)) >= 0:
            break
        end *= 2
    else:
        raise ValueError("Could not find a positive shifted tail")
    cuts = []
    pending = [(cutoff, end, 0)]
    while pending:
        left, right, depth = pending.pop()
        if interval_positive(integer_shift(poly, left), right-left):
            cuts.append(right)
            continue
        require(depth < 160, "Could not certify interval positivity")
        middle = (left+right)/2
        pending.extend(((middle, right, depth+1), (left, middle, depth+1)))
    return cuts


def squared_coefficients(poly):
    den = lcm(*(c.denominator for c in poly))
    integers = [c.numerator*(den//c.denominator) for c in poly]
    squared = [0]*(2*len(poly)-1)
    for i, a in enumerate(integers):
        squared[2*i] += a*a
        for j in range(i+1, len(poly)):
            squared[i+j] += 2*a*integers[j]
    return [Q(c, den*den) for c in squared]


def square_root(mode):
    return [c/2**i for i, c in enumerate(polynomial(2, mode))]


def verify_square(data, powers, left, right, reduced):
    square = data["square_tail"]
    mode = square["mode"]
    lam, stop = Q(square["lambda"]), Q(square["split"])
    require(data["dimension"] == 2 and not data["contacts"] and
            type(mode) is int and mode > 0 and 2*mode+1 == len(powers) and
            lam > 0 and right < stop, "Invalid square-tail construction")
    root = list(map(Q, square["square_root"]))
    remainder = list(map(Q, square["remainder"]))
    require(root == square_root(mode) and bool(remainder) and
            remainder[-1] != 0 and len(remainder) <= len(powers),
            "Invalid square-tail polynomials")
    high = squared_coefficients(root)
    require(powers == [lam*c+(remainder[j] if j < len(remainder) else 0)
                       for j, c in enumerate(high)], "Square-tail identity mismatch")
    derivative = [i*c for i, c in enumerate(reduced) if i]
    require(interval_lower(integer_shift(derivative, left), right-left) > 0,
            "Strict local derivative bound failed")
    require(interval_positive(integer_shift(reduced, right), stop-right),
            "Short interval positivity failed")
    low = primitive(remainder)
    for cut in map(Q, square["remainder_cuts"]):
        require(stop < cut and interval_positive(integer_shift(low, stop), cut-stop),
                "Remainder interval positivity failed")
        stop = cut
    require(min(integer_shift(low, stop)) >= 0, "Remainder infinite tail failed")


def oriented_endpoints(ray, right):
    denominator = int(ray["denominator"])
    begin = int(ray["cutoff_numerator"])
    require(denominator > 0 and Q(begin, denominator) == right,
            "Oriented cutoff mismatch")
    point = right
    for numerator, reverse in ray["cuts"]:
        cut = Q(int(numerator), denominator)
        require(type(reverse) is bool and cut > point, "Invalid oriented cut")
        yield point, cut, reverse
        point = cut


def verify_oriented(ray, poly, left, right):
    derivative = [i*c for i, c in enumerate(poly) if i]
    require(interval_lower(integer_shift(derivative, left), right-left) > 0,
            "Strict derivative bound failed")
    end = right
    for begin, end, reverse in oriented_endpoints(ray, right):
        shifted = integer_shift(poly, end if reverse else begin)
        if reverse:
            shifted[1::2] = [-c for c in shifted[1::2]]
        require(interval_positive(shifted, end-begin), "Oriented Horner interval failed")
    require(min(integer_shift(poly, end)) >= 0, "Shifted infinite ray failed")


def verify(data, record=False):
    require(data["schema"] == "route_a_v1", "Unknown schema")
    d = data["dimension"]
    require(type(d) is int and d in (2, 3, 4), "Unsupported dimension")
    weights = list(map(Q, data["weights"]))
    require(len(weights) >= 2 and weights[-1] > 0, "Invalid Laguerre weights")
    powers = list(map(Q, data["powers"]))
    require(powers == expansion(d, weights) and powers[0] <= 0, "Invalid expansion or origin")
    quotient = list(map(Q, data["quotient"]))
    contacts = list(map(Q, data["contacts"]))
    require(not record or powers[0] < 0, "A record requires strictly negative origin")
    left, right = map(Q, data["bracket"])
    require(0 < left < right and right-left <= Q(1, 10**32), "Invalid root bracket")
    require(contacts == sorted(set(contacts)) and all(c < left or c > right for c in contacts),
            "Invalid forced contacts")
    reduced = primitive(powers)
    for c in contacts:
        reduced = deflate(deflate(reduced, c), c)
    scale = powers[-1] / reduced[-1]
    require(quotient == [scale*c for c in reduced], "Invalid monic-factor quotient")
    require(integer_value(reduced, left) < 0 < integer_value(reduced, right),
            "Wrong crossing signs")
    if "square_tail" in data:
        verify_square(data, powers, left, right, reduced)
    elif "oriented_ray" in data:
        verify_oriented(data["oriented_ray"], reduced, left, right)
    else:
        require(descartes_bound(bernstein_ray(reduced, left)) == 1, "Final crossing not isolated")
        require(data["tail_leaves"] == positivity_partition(bernstein_ray(reduced, right)),
                "Invalid ray positivity certificate")

    integers = data["integer_data"]
    witness_scale = int(integers["witness_scale"])
    lhs = int(integers["factor_identity_lhs"])
    rhs = int(integers["factor_identity_rhs"])
    integer_quotient = list(map(int, integers["factored_quotient"]))
    factors = [tuple(map(int, f)) for f in integers["square_factors"]]
    require(witness_scale > 0 and lhs > 0 and rhs > 0 and
            [Q(int(w)*2**(2*i)*factorial(2*i), witness_scale)
             for i, w in enumerate(integers["weights"])] == weights and
            [Q(int(c), witness_scale) for c in integers["powers"]] == powers and
            factors == [(c.numerator, c.denominator) for c in contacts] and
            primitive(list(map(Q, integer_quotient))) == primitive(quotient) and
            lhs*witness_scale*powers[-1] == rhs*integer_quotient[-1]*
            prod(b*b for _, b in factors),
            "Integer proof data do not encode this witness")
    if "lean_ray" in data:
        lean = data["lean_ray"]
        d_grid = int(lean["denominator"])
        point = Q(int(lean["cutoff_numerator"]), d_grid)
        require(d_grid > 0 and point == right, "Invalid Lean cutoff")
        for endpoint in map(int, lean["cut_numerators"]):
            cut = Q(endpoint, d_grid)
            require(point < cut and interval_positive(integer_shift(reduced, point), cut-point),
                    "Invalid Lean interval cut")
            point = cut
        require(min(integer_shift(reduced, point)) >= 0, "Invalid Lean final ray")
    pi_lower, pi_upper = pi_bounds()
    pi_floor = Q(data["pi_lower"])
    upper = Q(data["upper"])
    require(0 < pi_floor <= pi_lower and right <= 2*pi_floor*upper,
            "Invalid squared upper bound")
    if record:
        old_t, old_square, public_square = comparison(d, pi_lower, pi_upper)
        require(right < old_t and upper < min(old_square, public_square),
                "Candidate misses the strict record comparison")
    return len(powers)-1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.loads(args.certificate.read_text())
    method = "Descartes"
    if "square_tail" in data:
        method = "square-tail Horner"
    elif "oriented_ray" in data:
        method = "oriented Horner"
    print(f"PASS {method} d={data['dimension']} degree={verify(data, args.record)}")


if __name__ == "__main__":
    main()
