#!/usr/bin/env python3
"""Emit a Lean proof module for existing rational data, to standard output.

Pass the data module and the fully qualified Lean names of three definitions:
--coefficients is a List ℚ in ascending monomial order (retain interior zeros),
--cutoff is the rational left endpoint, and --cuts is the List ℚ of successive
right endpoints. The final ray begins at the last cut, or at the cutoff if the
list is empty. The module can be generated independently of data-file layout.
"""

import argparse
import re
from textwrap import dedent


def lean_name(text: str) -> str:
    """Accept ordinary qualified Lean identifiers, including Unicode letters."""
    if not re.fullmatch(r"(?:[^\W\d]\w*'*)(?:\.[^\W\d]\w*'*)*", text):
        raise argparse.ArgumentTypeError(f"expected a qualified Lean name, got {text!r}")
    return text


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-module", required=True, type=lean_name)
    parser.add_argument("--coefficients", required=True, type=lean_name)
    parser.add_argument("--cutoff", required=True, type=lean_name)
    parser.add_argument("--cuts", required=True, type=lean_name)
    args = parser.parse_args()
    cs = f"_root_.{args.coefficients}"
    a = f"_root_.{args.cutoff}"
    cuts = f"_root_.{args.cuts}"
    print(dedent(f"""\
        import HighD.Positivity
        import {args.data_module}

        namespace HighD.WitnessPositivity
        open HighD.Positivity

        set_option maxRecDepth 8192 in
        set_option maxHeartbeats 8000000 in
        theorem ray_certificate : rayCheck {cs} {a} {cuts} = true := by
          decide +kernel

        theorem ray_nonneg {{x : ℝ}} (hx : ({a} : ℝ) ≤ x) :
            0 ≤ (poly {cs}).eval₂ (algebraMap ℚ ℝ) x :=
          rayCheck_sound ray_certificate hx

        theorem origin_certificate : originCheck {cs} = true := by
          decide +kernel

        theorem origin_neg : (poly {cs}).eval₂ (algebraMap ℚ ℝ) 0 < 0 :=
          originCheck_sound origin_certificate

        end HighD.WitnessPositivity"""))


if __name__ == "__main__":
    main()
