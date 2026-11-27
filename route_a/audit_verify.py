"""Independent exact Route A replay using recurrence and derivative positivity."""
import argparse
import json
import sys
from fractions import Fraction as Q
from math import comb, factorial, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from audit_verify import at, changes, primitive, sturm

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def expansion(dimension, weights):
    # Recurrence in the integral normalization B_n = 2^n n! L_n.
    scaled = []
    mode_scale = 1
    for i, w in enumerate(weights):
        if i:
            mode_scale *= 4*(2*i)*(2*i-1)
        scaled.append(w/mode_scale)
    common = lcm(*(w.denominator for w in scaled))
    integers = [int(w*common) for w in scaled]
    previous, current = [], [1]
    result = [0]*(2*len(weights)-1)
    for n in range(len(result)):
        if n % 2 == 0:
            for j, value in enumerate(current):
                result[j] += integers[n//2]*value
        if n == len(result)-1:
            break
        following = [0]*(len(current)+1)
        for j, value in enumerate(current):
            following[j] += (4*n+dimension)*value
            following[j+1] -= 2*value
        for j, value in enumerate(previous):
            following[j] -= 2*n*(2*n+dimension-2)*value
        previous, current = current, following
    return [Q(c, common) for c in result]


def multiply(poly, a, b):
    return [-a*poly[0], *[b*c-a*d for c, d in zip(poly, poly[1:])], b*poly[-1]]


def shifted_convolution(poly, point, int_poly):
    """Exact binomial Taylor shift via integer factorial convolution."""
    n = len(poly)-1
    a, b = point.numerator, point.denominator
    facts = [factorial(i) for i in range(n+1)]
    b_powers = [b**i for i in range(n+1)]
    first = int_poly([poly[j]*facts[j]*b_powers[n-j] for j in range(n,-1,-1)])
    second = int_poly([facts[n]//facts[k]*a**k for k in range(n+1)])
    product = first*second
    result = []
    for i in range(n+1):
        coefficient, remainder = divmod(int(product[n-i]),facts[n]*facts[i])
        check(remainder == 0, "Nonexact Taylor convolution division")
        result.append(coefficient*b_powers[i])
    return result


def shifted_integer(poly, point):
    n = len(poly)-1
    if n >= 96:
        try:
            from flint import fmpz_poly
        except ImportError:
            pass
        else:
            return shifted_convolution(poly, point, fmpz_poly)
    a, b = point.numerator, point.denominator
    lo = [a**j for j in range(n+1)]
    hi = [b**j for j in range(n+1)]
    return [hi[i]*sum(poly[j]*comb(j, i)*lo[j-i]*hi[n-j]
                      for j in range(i, n+1)) for i in range(n+1)]


def verify_partition(root, leaves):
    """Verify direct midpoint Bernstein formulas, traversing a complete tree."""
    check(isinstance(leaves, list) and all(isinstance(p, str) for p in leaves),
          "Invalid positivity addresses")
    found = set(leaves)
    check(len(found) == len(leaves), "Duplicate positivity address")
    prefix = {path[:i] for path in found for i in range(len(path))}
    check(not (prefix & found), "Overlapping positivity addresses")
    n = len(root)-1
    triangle = [[comb(j, i) for i in range(j+1)] for j in range(n+1)]
    pending = [("", root)]
    while pending:
        path, values = pending.pop()
        if path in found:
            check(min(values) >= 0, "Negative Bernstein coefficient")
            found.remove(path)
            continue
        check(path in prefix, "Incomplete positivity partition")
        first = [sum(weight*value for weight, value in zip(row, values)) << (n-j)
                 for j, row in enumerate(triangle)]
        second = [sum(weight*value for weight, value in zip(row, values[::-1])) << (n-j)
                  for j, row in enumerate(triangle)]
        pending.extend(((path+"0", first), (path+"1", second[::-1])))
    check(not found, "Invalid positivity addresses")


def atan(x, count):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(count))


def bounds():
    x, y = Q(1, 5), Q(1, 239)
    return 16*atan(x, 62)-4*atan(y, 63), 16*atan(x, 63)-4*atan(y, 62)


def finite_bernstein(poly, left, right):
    """Bernstein coefficient signs from exact power conversion on [left,right]."""
    coeff = shifted_integer(poly, left)
    degree = len(poly)-1
    a, b = (right-left).as_integer_ratio()
    den = lcm(*(comb(degree, i) for i in range(degree+1)))
    vals = [c*a**i*b**(degree-i)*(den//comb(degree, i)) for i, c in enumerate(coeff)]
    # The values at index j are sum_{i<=j} binom(j,i) vals[i].
    # In-place Pascal passes compute the binomial transform.
    out = vals[:]
    for start in range(1, degree+1):
        for j in range(degree, start-1, -1):
            out[j] += out[j-1]
    return out


def audit_square(data, powers, right, reduced):
    square = data["square_tail"]
    mode = square["mode"]
    lam, stop = Q(square["lambda"]), Q(square["split"])
    check(data["dimension"] == 2 and not data["contacts"] and
          type(mode) is int and mode > 0 and mode % 2 == 0 and
          len(powers) == 2*mode+1 and lam > 0 and right < stop, "Invalid square-tail data")
    root = list(map(Q, square["square_root"]))
    basis = expansion(2, [Q(0)]*(mode//2)+[Q(1)])
    check(root == [c/(1 << i) for i, c in enumerate(basis)], "Square polynomial mismatch")
    remainder = list(map(Q, square["remainder"]))
    check(bool(remainder) and remainder[-1] != 0 and len(remainder) <= len(powers),
          "Invalid remainder")
    root_int = primitive(root)
    multiplier = lam*(root[0]/root_int[0])**2
    difference = [p-(remainder[i] if i < len(remainder) else 0) for i, p in enumerate(powers)]
    for i, coefficient in enumerate(difference):
        convolution = sum(root_int[j]*root_int[i-j]
                          for j in range(max(0,i-mode), min(i,mode)+1))
        check(coefficient == multiplier*convolution, "Additive-square identity mismatch")
    check(min(finite_bernstein(reduced, right, stop)) >= 0, "Short interval positivity failed")
    low = primitive(remainder)
    for cut in map(Q, square["remainder_cuts"]):
        check(stop < cut and min(finite_bernstein(low, stop, cut)) >= 0,
              "Remainder Bernstein interval failed")
        stop = cut
    check(min(shifted_integer(low, stop)) >= 0, "Remainder shifted ray failed")


def audit_oriented(ray, poly, right):
    denominator = int(ray["denominator"])
    check(denominator > 0 and int(ray["cutoff_numerator"]) == right*denominator,
          "Oriented cutoff mismatch")
    start = right
    for endpoint, reverse in ray["cuts"]:
        end = Q(int(endpoint), denominator)
        check(type(reverse) is bool and start < end, "Invalid oriented partition")
        interval = (end, start) if reverse else (start, end)
        check(min(finite_bernstein(poly, *interval)) >= 0, "Oriented Bernstein interval failed")
        start = end
    check(min(shifted_integer(poly, start)) >= 0, "Infinite ray failed")


def audit(data, record=False):
    check(data["schema"] == "route_a_v1", "Unknown schema")
    d = data["dimension"]
    check(type(d) is int and d in (2, 3, 4), "Unsupported dimension")
    weights = list(map(Q, data["weights"]))
    check(len(weights) >= 2 and weights[-1] > 0, "Invalid Laguerre weights")
    powers = list(map(Q, data["powers"]))
    check(powers == expansion(d, weights) and powers[0] <= 0, "Invalid expansion or origin")
    check(not record or powers[0] < 0, "A record requires strictly negative origin")
    left, right = map(Q, data["bracket"])
    check(0 < left < right and right-left <= Q(1, 10**32), "Invalid root bracket")
    quotient = list(map(Q, data["quotient"]))
    check(bool(quotient) and quotient[-1] > 0, "Invalid quotient")
    contacts = list(map(Q, data["contacts"]))
    check(contacts == sorted(set(contacts)) and all(c < left or c > right for c in contacts),
          "Invalid forced contacts")
    reduced = primitive(quotient)
    product = reduced
    for contact in contacts:
        a, b = contact.numerator, contact.denominator
        product = multiply(multiply(product, a, b), a, b)
    check(primitive(list(map(Q, product))) == primitive(powers) and
          powers[-1] == quotient[-1], "Factorization mismatch")
    check(at(reduced, left) < 0 < at(reduced, right), "Wrong crossing signs")

    n = len(reduced)-1
    if "square_tail" in data:
        audit_square(data, powers, right, reduced)
    elif "oriented_ray" in data:
        audit_oriented(data["oriented_ray"], reduced, right)
    else:
        coords = [Q(c, comb(n, j)) for j, c in enumerate(shifted_integer(reduced, right))]
        verify_partition(primitive(coords), data["tail_leaves"])
    # Positivity from the certified right endpoint handles the infinite ray.
    # Prove the crossing is unique and simple inside its narrow bracket.
    derivative = [i*c for i, c in enumerate(reduced) if i]
    check(bool(derivative), "Missing derivative")
    if "square_tail" in data or "oriented_ray" in data:
        check(min(finite_bernstein(derivative, left, right)) > 0,
              "Strict derivative Bernstein bound failed")
    else:
        width = right-left
        bound = Q(0)
        for c in reversed(shifted_integer(derivative, left)):
            bound = c + min(0, bound)*width
        if bound <= 0:
            chain = list(sturm(quotient))
            left_signs = [at(p, left) for p in chain]
            right_signs = [at(p, right) for p in chain]
            check(changes(left_signs)-changes(right_signs) == 1, "Crossing count mismatch")
            gcd_chain = list(sturm(list(map(Q, chain[-1]))))
            check(changes(at(p, left) for p in gcd_chain) ==
                  changes(at(p, right) for p in gcd_chain), "Multiple crossing")

    integers = data["integer_data"]
    scale = int(integers["witness_scale"])
    scaled_weights = []
    mode_scale = 1
    for i, w in enumerate(integers["weights"]):
        if i:
            mode_scale *= 4*(2*i)*(2*i-1)
        scaled_weights.append(int(w)*mode_scale)
    integer_powers = list(map(int, integers["powers"]))
    integer_quotient = list(map(int, integers["factored_quotient"]))
    factors = [tuple(map(int, f)) for f in integers["square_factors"]]
    lhs = int(integers["factor_identity_lhs"])
    rhs = int(integers["factor_identity_rhs"])
    check(scale > 0 and lhs > 0 and rhs > 0 and scaled_weights == [scale*w for w in weights] and
          integer_powers == [scale*c for c in powers] and
          factors == [(c.numerator, c.denominator) for c in contacts],
          "Integer proof data mismatch")
    check(bool(integer_quotient) and primitive(list(map(Q, integer_quotient))) == reduced,
          "Integer quotient mismatch")
    factored = [rhs*c for c in integer_quotient]
    for a, b in factors:
        factored = multiply(multiply(factored, a, b), a, b)
    check(factored == [lhs*c for c in integer_powers], "Integer factor identity mismatch")
    if "lean_ray" in data:
        lean = data["lean_ray"]
        denominator = int(lean["denominator"])
        start = int(lean["cutoff_numerator"])
        check(denominator > 0 and start == right*denominator, "Lean cutoff mismatch")
        for stop in map(int, lean["cut_numerators"]):
            check(start < stop, "Nonascending Lean cuts")
            # Convert the independently shifted coefficients to Lean's integer
            # coordinate Y = D*t-A. A common positive scale preserves the check.
            shift = shifted_integer(reduced, Q(start, denominator))
            transformed = [c*denominator**(len(shift)-1-i) for i, c in enumerate(shift)]
            lower = 0
            for c in reversed(transformed):
                lower = c+(stop-start)*min(0, lower)
            check(lower >= 0, "Lean interval lower bound failed")
            start = stop
        check(min(shifted_integer(reduced, Q(start, denominator))) >= 0,
              "Lean shifted ray failed")
    pi_lower, pi_upper = bounds()
    floor, upper = Q(data["pi_lower"]), Q(data["upper"])
    check(0 < floor <= pi_lower and upper*2*floor >= right, "Invalid squared upper bound")
    if record:
        if d == 2:
            frozen = json.loads((ROOT / "data/witness.json").read_text())["root_grid"]
            t = Q(frozen["lower"], frozen["denominator"])
            limit = t/(2*pi_upper)
        else:
            k = 27 if d == 3 else 35
            lines = (ROOT / "baseline/deposited-roots.txt").read_text().splitlines()
            heading = f"s = 1, d = {d}, k = {k}:"
            row = next(lines[i+1] for i, line in enumerate(lines) if line.startswith(heading))
            limit = Q(row.partition("lower=")[2].partition(",")[0])**2
            universal = Q({
                3: "4.953047123032886977768372940770127777",
                4: "5.862620016201579740775469337287272149",
            }[d])
            t = min(universal, 2*pi_lower*limit)
            limit = min(limit, universal/(2*pi_upper))
        public = Q({2: "0.756206237", 3: "0.887864", 4: "0.965953"}[d])**2
        check(right < t and upper < min(limit, public), "Strict record comparison failed")
    return n + 2*len(contacts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.loads(args.certificate.read_text())
    print(f"PASS independent d={data['dimension']} degree={audit(data, args.record)}")


if __name__ == "__main__":
    main()
