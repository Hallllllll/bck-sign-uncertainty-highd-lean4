"""Emit data-only Lean definitions from a Route A record certificate."""
import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from route_a.audit_verify import audit
from route_a.verify import verify


def list_literal(items, item_text):
    return "[\n  " + ",\n  ".join(map(item_text, items)) + "\n]" if items else "[]"


def integer(value):
    return str(int(value))


def rational(value):
    q = Fraction(value)
    return f"({q.numerator} : ℚ) / {q.denominator}"


def render(data):
    dimension = data["dimension"]
    name = f"HighD.RouteDataD{dimension}"
    int_data = data["integer_data"]
    entries = [
        ("weights", "List ℤ", list_literal(int_data["weights"], integer)),
        ("powers", "List ℤ", list_literal(int_data["powers"], integer)),
    ]
    compact = dimension in (3, 4) or "oriented_ray" in data
    if compact:
        cutoff = Fraction(data["bracket"][1])
        entries += [("A", "ℤ", str(cutoff.numerator)),
                    ("D", "ℤ", str(cutoff.denominator))]
    else:
        ray = data.get("lean_ray")
        if ray is None:
            raise ValueError("Use the square_tail data for a split proof")
        entries += [
            ("quotient", "List ℤ", list_literal(int_data["factored_quotient"], integer)),
            ("contacts", "List (ℤ × ℤ)", list_literal(
                int_data["square_factors"], lambda pair: f"({integer(pair[0])}, {integer(pair[1])})")),
            ("factorLeft", "ℤ", integer(int_data["factor_identity_lhs"])),
            ("factorRight", "ℤ", integer(int_data["factor_identity_rhs"])),
            ("D", "ℤ", integer(ray["denominator"])),
            ("A", "ℤ", integer(ray["cutoff_numerator"])),
            ("cuts", "List ℤ", list_literal(ray["cut_numerators"], integer)),
        ]
    entries += [("upper", "ℚ", rational(data["upper"])),
                ("piLower", "ℚ", rational(data["pi_lower"]))]
    if not compact:
        entries[-2:] = reversed(entries[-2:])
    lines = [f"def {field} : {type_} := {value}" for field, type_, value in entries]
    return "\n\n".join(["import Mathlib.Data.Rat.Defs", f"namespace {name}", *lines,
                        f"end {name}"]) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = json.loads(args.certificate.read_text())
    verify(data, record=True)
    audit(data, record=True)
    if args.output.name != f"RouteDataD{data['dimension']}.lean":
        raise ValueError("Lean data filename must match the witness dimension")
    contents = render(data)
    with args.output.open("x") as output:
        output.write(contents)


if __name__ == "__main__":
    main()
