"""Generate proposed winner metadata using exact Bernstein/Descartes arithmetic."""
import argparse
import json
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, comb, factorial, floor

GRID = 10**24
PI_FLOOR = Q("3.14159265358979323846")
TARGET = Q("3.593")


def shift(poly, left):
    top = len(poly) - 1
    return [sum(poly[j] * comb(j, i) * left**(j-i)
                for j in range(i, top + 1)) for i in range(top + 1)]


def value(poly, x):
    y = 0
    for c in reversed(poly):
        y = y*x+c
    return y


def variations(values):
    signs = [x > 0 for x in values if x]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def subdivisions(coeff):
    column = list(coeff)
    left, right = [], []
    while column:
        left.append(column[0])
        right.append(column[-1])
        column = [(a+b)/2 for a, b in zip(column, column[1:])]
    return left, right[::-1]


def ray_count(poly, left):
    shifted = shift(poly, left)
    top = len(poly)-1
    # t = left + y/(1-y) in the Bernstein basis on (0,1).
    pending = [([c/comb(top, i) for i, c in enumerate(shifted)], 0)]
    count = 0
    while pending:
        coeff, depth = pending.pop()
        changes = variations(coeff)
        if changes <= 1:
            count += changes
            if count > 1:
                raise ValueError("Descartes certificate does not give a unique simple root")
            continue
        if depth == 160:
            raise ValueError("Descartes subdivision did not separate the roots")
        first, second = subdivisions(coeff)
        if not first[-1]:
            raise ValueError("Exact root on a Descartes split")
        pending.extend(((first, depth+1), (second, depth+1)))
    return count


def expansion(weights):
    return [sum(weights[m] * Q((-1)**j * comb(2*m, j), factorial(j))
                for m in range((j+1)//2, len(weights)))
            for j in range(2*len(weights)-1)]


def positivity_cuts(poly, cutoff):
    end = max(2, 2*cutoff)
    while min(shift(poly, end)) < 0:
        end *= 2
    pending = [(cutoff, end, 0)]
    cuts = []
    while pending:
        a, b, depth = pending.pop()
        bound = 0
        for c in reversed(shift(poly, a)):
            bound = c + min(0, bound)*(b-a)
        if bound >= 0:
            cuts.append(b)
        else:
            if depth == 160:
                raise ValueError("Could not certify the positivity partition")
            mid = (a+b)/2
            pending.extend(((mid, b, depth+1), (a, mid, depth+1)))
    return cuts


def prepare(weights, lower, upper):
    poly = expansion(weights)
    if not poly or not poly[0] < 0 < poly[-1]:
        raise ValueError("Expected a negative origin and positive leading coefficient")
    if not 0 < lower < upper or not value(poly, lower) < 0 < value(poly, upper):
        raise ValueError("Expected a positive bracket with negative/positive endpoint signs")
    if ray_count(poly, lower) != 1:
        raise ValueError("Could not certify one simple root on the ray")
    lo, hi = floor(lower*GRID), ceil(upper*GRID)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if value(poly, Q(mid, GRID)) < 0:
            lo = mid
        else:
            hi = mid
    if value(poly, Q(hi, GRID)) == 0:
        hi += 1
    left, cutoff = Q(lo, GRID), Q(hi, GRID)
    if not value(poly, left) < 0 < value(poly, cutoff):
        raise ValueError("Rounded bracket lost its crossing signs")
    if left < lower and ray_count(poly, left) != 1:
        raise ValueError("Rounded bracket does not enclose exactly one final crossing")
    if cutoff >= TARGET:
        raise ValueError("Cutoff misses the comparison target")
    cuts = positivity_cuts(poly, cutoff)
    upper = Q(ceil(10**20 * cutoff / (2*PI_FLOOR)), 10**20)
    return dict(dimension=2, weights=list(map(str, weights)), powers=list(map(str, poly)),
                root_grid=dict(denominator=GRID, lower=lo, upper=hi),
                cutoff=str(cutoff), upper=str(upper), cuts=list(map(str, cuts)))


def from_search_record(source):
    raw = json.loads(source)
    denominator = int(raw["coefficient_denominator"])
    numerators = raw["coefficient_numerators"]
    weights = [Q(int(n), denominator) for n in numerators]
    if raw["dimension"] != 2 or raw["degree"] != 2*(len(weights)-1):
        raise ValueError("Search record dimension or degree does not match its weights")
    origin = raw["p_zero"]
    if sum(weights) != Q(int(origin["num"]), int(origin["den"])):
        raise ValueError("Search record origin does not match its weights")
    bracket = raw["rightmost_crossing_interval"]
    left, right = (2 * Q(int(bracket[k]["num"]), int(bracket[k]["den"]))
                   for k in ("left", "right"))
    record = prepare(weights, left, right)
    record["source"] = dict(file="data/search-winner.log",
                            sha256=sha256(source).hexdigest(),
                            basis_denominator=str(denominator), basis_numerators=numerators)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=argparse.FileType("rb"))
    parser.add_argument("--search-log", action="store_true",
                        help="Use the search record and convert its bracket from u to t")
    parser.add_argument("--lower", type=Q, help="Negative-side rational t endpoint")
    parser.add_argument("--upper", type=Q, help="Positive-side rational t endpoint")
    args = parser.parse_args()
    source = args.candidate.read()
    if args.search_log:
        if args.lower is not None or args.upper is not None:
            parser.error("The search log supplies both endpoints")
        record = from_search_record(source)
    else:
        if args.lower is None or args.upper is None:
            parser.error("Provide --lower and --upper with a weights file")
        weights = list(map(Q, json.loads(source)["weights"]))
        record = prepare(weights, args.lower, args.upper)
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
