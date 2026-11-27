"""Export exact witness JSON and integer data for the Route A proof interface.

Input uses dimension, rational string weights in even Laguerre order,
bracket [left, right] and optional contacts, all in t = 2*pi*r^2.
The legacy degree-26 witness format is accepted for regression replay.
Output coefficient lists are ascending. integer_data scales the entire
witness by one positive rational so expansion in 2^n*n!*L_n has integer
weights. The integer quotient uses square factors (b*t-a)^2 and a
positive integer scale on each side of the resulting factor identity.
A tail leaf path gives dyadic halves of y in t = cutoff + y/(1-y).
"""
import argparse
import json
import sys
from fractions import Fraction as Q
from math import ceil, factorial, floor, lcm, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from route_a.audit_verify import audit
from route_a.verify import (bernstein_ray, comparison, deflate, expansion,
                            integer_value, interval_cuts, pi_bounds, positivity_partition,
                            primitive, require, square_root, squared_coefficients, verify)


def bracket_root(poly, left, right, digits):
    require(0 < left < right and integer_value(poly, left) < 0 < integer_value(poly, right),
            "Seed bracket needs strict negative and positive signs")
    grid = 10**digits
    # Integer-grid bisection avoids carrying the seed's original denominators.
    lower, upper = floor(left*grid), ceil(right*grid)
    require(integer_value(poly, Q(lower, grid)) < 0 < integer_value(poly, Q(upper, grid)),
            "Outward grid rounding lost strict signs; increase --digits")
    while upper-lower > 1:
        mid = (lower+upper)//2
        value = integer_value(poly, Q(mid, grid))
        if value == 0:
            lower, upper = mid-1, mid+1
            break
        if value < 0:
            lower = mid
        else:
            upper = mid
    return Q(lower, grid), Q(upper, grid)


def squared_bound(dimension, right, digits, pi_digits, record):
    pi_lower, pi_upper = pi_bounds()
    if record:
        old_t, old_square, public_square = comparison(dimension, pi_lower, pi_upper)
        require(right < old_t, "Bracket misses record threshold")
        threshold = min(old_square, public_square)
    grid = 10**digits
    for precision in pi_digits:
        pi_grid = 10**precision
        pi_floor = Q(floor(pi_lower*pi_grid), pi_grid)
        upper = Q(ceil(grid*right/(2*pi_floor)), grid)
        if not record or upper < threshold:
            return pi_floor, upper
    raise ValueError("Squared bound misses comparison; refine bracket/U or increase π precision")


def normalize(source):
    if source.get("schema") != "exact_search_self_check_v1":
        return source
    require(source["passed"] is True, "Search-side check did not pass")
    dimension = source["dimension"]
    require(source["coordinates"]["u"] == "pi*|x|^2", "Unknown search coordinate")
    numerators = source["coefficient_numerators"]
    require(source["degree"] == 2*(len(numerators)-1) and
            source["laguerre_indices"] == list(range(0, source["degree"]+1, 2)),
            "Unexpected Laguerre indices")
    denominator = int(source["coefficient_denominator"])
    require(denominator > 0, "Invalid weight denominator")
    interval = source["rightmost_crossing_interval"]
    return {
        "dimension": dimension,
        "weights": [str(Q(int(n), denominator)) for n in numerators],
        "bracket": [str(2*Q(int(interval[k]["num"]), int(interval[k]["den"])))
                    for k in ("left", "right")],
    }


def prepare(source, digits, pi_digits, record, lean_cuts=True):
    dimension = source["dimension"]
    require(type(dimension) is int and dimension in (2, 3, 4), "Unsupported dimension")
    weights = list(map(Q, source["weights"]))
    require(len(weights) >= 2 and weights[-1] > 0, "Invalid Laguerre weights")
    powers = expansion(dimension, weights)
    require(powers[0] < 0 if record else powers[0] <= 0, "Invalid origin")
    contacts = sorted(map(Q, source.get("contacts", [])))
    require(len(set(contacts)) == len(contacts), "Duplicate forced contact")
    reduced = primitive(powers)
    for contact in contacts:
        reduced = deflate(deflate(reduced, contact), contact)
    scale = powers[-1]/reduced[-1]
    quotient = [scale*c for c in reduced]
    if "bracket" in source:
        seed = list(map(Q, source["bracket"]))
    else:
        grid = source["root_grid"]
        seed = [Q(grid[key], grid["denominator"]) for key in ("lower", "upper")]
    oriented = "cuts" in source and "centers" in source
    if oriented:
        left, right = seed
    else:
        left, right = bracket_root(reduced, *seed, digits)
    require(all(c < left or c > right for c in contacts), "A contact lies inside the crossing bracket")
    pi_floor, upper = squared_bound(dimension, right, digits, pi_digits, record)

    integral_weights = [w / (2**(2*i)*factorial(2*i)) for i, w in enumerate(weights)]
    witness_scale = lcm(*(w.denominator for w in integral_weights))
    integer_weights = [int(w*witness_scale) for w in integral_weights]
    integers = [c*witness_scale for c in powers]
    require(all(c.denominator == 1 for c in integers), "Integral expansion failed")
    # Lean uses integer linear factors and a rational relation between the
    # independently normalized witness and quotient. Export that relation.
    factor_lead = prod(c.denominator**2 for c in contacts)
    identity = integers[-1] / (reduced[-1]*factor_lead)
    require(identity > 0, "Invalid factorization scale")
    data = {
        "schema": "route_a_v1",
        "dimension": dimension,
        "weights": list(map(str, weights)),
        "powers": list(map(str, powers)),
        "contacts": list(map(str, contacts)),
        "quotient": list(map(str, quotient)),
        "bracket": [str(left), str(right)],
        "pi_lower": str(pi_floor),
        "upper": str(upper),
        "integer_data": {
            "witness_scale": str(witness_scale),
            "weights": list(map(str, integer_weights)),
            "powers": [str(int(c)) for c in integers],
            "factored_quotient": list(map(str, reduced)),
            "square_factors": [[str(c.numerator), str(c.denominator)] for c in contacts],
            "factor_identity_lhs": str(identity.denominator),
            "factor_identity_rhs": str(identity.numerator),
        },
    }
    if "square_mode" in source:
        mode = source["square_mode"]
        root = square_root(mode)
        lam = Q(source["lam"])
        remainder = [p-lam*c for p,c in zip(powers, squared_coefficients(root))]
        while remainder and not remainder[-1]:
            remainder.pop()
        data["square_tail"] = {
            "mode": mode,
            "lambda": str(lam),
            "split": str(Q(source["split"])),
            "square_root": list(map(str, root)),
            "remainder": list(map(str, remainder)),
            "remainder_cuts": [str(Q(c)) for c in source["remainder_cuts"]],
        }
    elif oriented:
        cuts = [(Q(endpoint), orientation) for endpoint, orientation in source["cuts"]]
        require(all(orientation in ("L", "R") for _, orientation in cuts),
                "Invalid input cut orientation")
        grid = lcm(right.denominator, *(endpoint.denominator for endpoint, _ in cuts))
        data["oriented_ray"] = {
            "denominator": str(grid),
            "cutoff_numerator": str(int(right*grid)),
            "cuts": [[str(int(endpoint*grid)), orientation == "R"]
                     for endpoint, orientation in cuts],
        }
    else:
        data["tail_leaves"] = positivity_partition(bernstein_ray(reduced, right))
    if lean_cuts and "square_tail" not in data and not oriented:
        cuts = interval_cuts(reduced, right)
        grid = lcm(right.denominator, *(c.denominator for c in cuts))
        data["lean_ray"] = {
            "denominator": str(grid),
            "cutoff_numerator": str(int(right*grid)),
            "cut_numerators": [str(int(c*grid)) for c in cuts],
        }
    verify(data, record)
    audit(data, record)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--digits", type=int, default=34)
    parser.add_argument("--pi-digits", type=int, choices=range(20, 61), metavar="20..60")
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--no-lean-cuts", action="store_true",
                        help="Verify the mathematical witness without generating Lean interval cuts")
    args = parser.parse_args()
    require(33 <= args.digits <= 65, "Use 33–65 digits")
    source = normalize(json.loads(args.candidate.read_text()))
    if args.pi_digits:
        pi_digits = [args.pi_digits]
    else:
        pi_digits = [20, 60] if "centers" in source else [20, 32, 40, 50, 60]
    data = prepare(source, args.digits, pi_digits, args.record, not args.no_lean_cuts)
    with args.output.open("x") as output:
        json.dump(data, output, indent=2)
        output.write("\n")
    print(f"PASS export d={data['dimension']} degree={len(data['powers'])-1}")


if __name__ == "__main__":
    main()
