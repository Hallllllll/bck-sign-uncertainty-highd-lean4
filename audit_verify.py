"""Independently audit final root, scaling, bound and Lean positivity data."""
import argparse
import json
from fractions import Fraction
from math import comb, gcd, lcm


def from_weights(weights):
    # Ordinary Laguerre recurrence L_(n+1) = ((2n+1-t)L_n-nL_(n-1))/(n+1).
    below, mode = [], [Fraction(1)]
    total = [Fraction(0)] * (2*len(weights)-1)
    for n in range(len(total)):
        if n % 2 == 0:
            for i, c in enumerate(mode):
                total[i] += c*weights[n//2]
        following = [Fraction(0)] * (len(mode)+1)
        for i, c in enumerate(mode):
            following[i] += (2*n+1)*c
            following[i+1] -= c
        for i, c in enumerate(below):
            following[i] -= n*c
        below, mode = mode, [c/(n+1) for c in following]
    return total


def primitive(poly):
    scale = lcm(*(c.denominator for c in poly))
    values = [int(c*scale) for c in poly]
    content = gcd(*values)
    return [c//content for c in values] if content else []


def sturm(poly):
    first = primitive(poly)
    second = [i*c for i, c in enumerate(first) if i]
    yield first
    while second:
        yield second
        remainder = first[:]
        while len(remainder) >= len(second):
            offset = len(remainder)-len(second)
            top = remainder[-1]
            pivot = second[-1]
            remainder = [c*abs(pivot) for c in remainder]
            for i, c in enumerate(second):
                remainder[offset+i] -= c*top*(1 if pivot > 0 else -1)
            while remainder and remainder[-1] == 0:
                remainder.pop()
            content = gcd(*remainder)
            if content:
                remainder = [c//content for c in remainder]
        first, second = second, [-c for c in remainder]


def at(poly, x):
    n = len(poly)-1
    return sum(c*x.numerator**i*x.denominator**(n-i) for i,c in enumerate(poly))


def changes(signs):
    filtered = [s for s in signs if s]
    return sum(a*b < 0 for a,b in zip(filtered, filtered[1:]))


def shift(poly, x):
    return [sum(c*comb(j, i)*x**(j-i)
                for j,c in enumerate(poly) if j >= i)
            for i in range(len(poly))]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit(data):
    q = Fraction
    require(data["dimension"] == 2, "Wrong dimension")
    weights = list(map(q, data["weights"]))
    powers = list(map(q, data["powers"]))
    require(bool(weights) and powers == from_weights(weights), "Laguerre scaling mismatch")
    require(powers[0] < 0 < powers[-1], "Invalid origin or tail sign")
    grid = data["root_grid"]
    denominator = grid["denominator"]
    lower = q(grid["lower"], denominator)
    cutoff = q(grid["upper"], denominator)
    require(denominator == 10**24 and 1 <= grid["upper"]-grid["lower"] <= 2,
            "Expected a bracket of at most two grid units at 24 places")
    require(0 < lower < cutoff < q("3.593") and cutoff == q(data["cutoff"]), "Invalid cutoff")
    chain = list(sturm(powers))
    require(at(chain[0], lower) < 0 < at(chain[0], cutoff), "Incorrect crossing signs")
    left = changes([at(p, lower) for p in chain])
    right = changes([at(p, cutoff) for p in chain])
    infinity = changes([p[-1] for p in chain])
    require((left-right, right-infinity) == (1, 0), "Sturm root counts failed")
    require(len(chain[-1]) == 1 or changes([at(p, lower) for p in sturm(chain[-1])])
            == changes([at(p, cutoff) for p in sturm(chain[-1])]), "Crossing is multiple")
    last = cutoff
    for endpoint in map(q, data["cuts"]):
        require(endpoint > last, "Cuts are not strictly ascending")
        bound = 0
        for coeff in reversed(shift(powers, last)):
            bound = coeff + min(0, bound)*(endpoint-last)
        require(bound >= 0, "A finite positivity interval failed")
        last = endpoint
    require(min(shift(powers, last)) >= 0, "Final tail failed")
    scaled = 10**20 * cutoff / (2*q("3.14159265358979323846"))
    upper = q(data["upper"])*10**20
    require(upper.denominator == 1 and upper-1 < scaled <= upper, "Incorrect squared upper bound")
    return left, right, infinity


def lean_data(data):
    """Render only after the independent audit has accepted the complete record."""
    def rational(text):
        q = Fraction(text)
        return f"({q.numerator} / {q.denominator})"

    lines = ["import Mathlib.Algebra.Algebra.Rat", "", "namespace HighD.Data", ""]
    for name in ("weights", "powers", "cuts"):
        entries = ",\n  ".join(map(rational, data[name]))
        lines.extend((f"def {name} : List ℚ := [", f"  {entries}]", ""))
    for name in ("cutoff", "upper"):
        lines.extend((f"def {name} : ℚ := {rational(data[name])}", ""))
    return "\n".join(lines + ["end HighD.Data", ""])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness", type=argparse.FileType())
    parser.add_argument("--lean", action="store_true", help="Print audited Data.lean to stdout")
    args = parser.parse_args()
    data = json.load(args.witness)
    counts = audit(data)
    if args.lean:
        print(lean_data(data), end="")
    else:
        print("PASS, Sturm variations at lower, cutoff, infinity =", counts)


if __name__ == "__main__":
    main()
