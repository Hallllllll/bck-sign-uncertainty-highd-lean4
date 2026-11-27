#!/usr/bin/env python3
"""Fast exact FLINT/Bernstein certification for high-degree d=2 candidates."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import deque
from fractions import Fraction
from pathlib import Path

from flint import ctx, fmpq, fmpq_poly

from flint_certify_highd import (
    approximate_roots,
    coefficient_weights,
    decimal_text,
    even_laguerre_monomial,
    record,
    rational,
)


def split_bernstein(values: list[fmpq]) -> tuple[list[fmpq], list[fmpq]]:
    triangle = [values]
    for _ in range(1, len(values)):
        previous = triangle[-1]
        triangle.append(
            [
                (previous[index] + previous[index + 1]) / 2
                for index in range(len(previous) - 1)
            ]
        )
    left = [triangle[level][0] for level in range(len(values))]
    right = [
        triangle[-1 - level][level] for level in range(len(values))
    ]
    return left, right


def certify_ray(
    polynomial: fmpq_poly,
    cutoff: fmpq,
    max_depth: int,
    max_intervals: int,
) -> dict:
    y = fmpq_poly([0, 1])
    shifted = fmpq_poly(0)
    for coefficient in reversed(polynomial.coeffs()):
        shifted = shifted * (y + cutoff) + coefficient

    shifted_coefficients = shifted.coeffs()
    degree = len(shifted_coefficients) - 1
    initial = [
        shifted_coefficients[degree - index]
        / math.comb(degree, index)
        for index in range(degree + 1)
    ]

    samples = {
        "cutoff": shifted(0),
        "cutoff_plus_half": shifted(fmpq(1, 2)),
        "cutoff_plus_one": shifted(1),
    }
    for sample_name, sample_value in samples.items():
        if sample_value <= 0:
            raise RuntimeError(
                "exact rational sample reject "
                f"at {sample_name}: value={sample_value}"
            )

    queue = deque([(initial, 0)])
    leaves = 0
    deepest = 0
    processed = 0
    minimum_coefficient = min(initial)
    while queue:
        values, depth = queue.popleft()
        processed += 1
        deepest = max(deepest, depth)
        if all(value > 0 for value in values):
            leaves += 1
            minimum_coefficient = min(
                minimum_coefficient, min(values)
            )
            continue
        if all(value < 0 for value in values):
            raise RuntimeError("Bernstein interval is strictly negative")
        if depth >= max_depth or processed >= max_intervals:
            raise RuntimeError(
                "Bernstein subdivision limit "
                f"depth={depth} processed={processed} leaves={leaves}"
            )
        left, right = split_bernstein(values)
        queue.append((left, depth + 1))
        queue.append((right, depth + 1))
    return {
        "method": "exact_Bernstein_subdivision_after_ray_compactification",
        "positive_leaves": leaves,
        "maximum_depth": deepest,
        "processed_intervals": processed,
        "exact_samples": {
            name: record(value) for name, value in samples.items()
        },
        "minimum_leaf_bernstein_coefficient": record(
            minimum_coefficient
        ),
    }


def regression_reject_negative_endpoint() -> None:
    polynomial = fmpq_poly([1, fmpq(-21, 10), 1])
    if polynomial(1) != fmpq(-1, 10):
        raise RuntimeError("regression polynomial endpoint mismatch")
    try:
        certify_ray(polynomial, fmpq(0), 20, 1000)
    except RuntimeError as error:
        if "sample reject" not in str(error) and "negative" not in str(
            error
        ):
            raise
    else:
        raise RuntimeError("regression polynomial was incorrectly accepted")
    print("BERNSTEIN_REGRESSION_OK q(1)=-1/10 rejected")


def isolate_crossing_without_sturm(
    polynomial: fmpq_poly,
    roots: list[dict],
    cutoff: fmpq,
    target_width: Fraction,
) -> tuple[fmpq, fmpq, dict]:
    cutoff_float = float(Fraction(int(cutoff.p), int(cutoff.q)))
    real_candidates = sorted(
        (
            root
            for root in roots
            if root["imaginary_contains_zero"]
            and 0 < root["real_mid"] < cutoff_float
        ),
        key=lambda root: root["real_mid"],
    )
    if not real_candidates:
        raise RuntimeError("no real root candidate below cutoff")
    final_root = real_candidates[-1]
    center = Fraction(final_root["real_mid"])
    span = Fraction(1, 10**12)
    left_fraction = center - span
    right_fraction = center + span
    for _ in range(240):
        left = rational(left_fraction)
        right = rational(right_fraction)
        left_value = polynomial(left)
        right_value = polynomial(right)
        if left_value < 0 < right_value:
            break
        if left_value >= 0:
            left_fraction -= span
        if right_value <= 0:
            right_fraction += span
        span *= 2
    else:
        raise RuntimeError("could not build exact crossing bracket")

    target = rational(target_width)
    iterations = 0
    while right - left > target:
        middle = (left + right) / 2
        value = polynomial(middle)
        if value < 0:
            left = middle
        elif value > 0:
            right = middle
        else:
            raise RuntimeError("bisection landed on an exact root")
        iterations += 1
        if iterations > 512:
            raise RuntimeError("exact root bisection did not converge")

    right_float = float(Fraction(int(right.p), int(right.q)))
    roots_between = [
        root
        for root in real_candidates
        if root["imaginary_contains_zero"]
        and right_float < root["real_mid"] < cutoff_float
    ]
    if roots_between:
        raise RuntimeError("real roots remain after isolated crossing")

    derivative_gcd = polynomial.gcd(polynomial.derivative())
    return left, right, {
        "bisection_iterations": iterations,
        "final_root_enclosure": final_root["real_enclosure"],
        "imaginary_root_enclosure": final_root[
            "imaginary_enclosure"
        ],
        "roots_after_crossing_before_cutoff": 0,
        "derivative_gcd_degree": derivative_gcd.degree(),
        "simple": derivative_gcd.degree() == 0,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate")
    parser.add_argument("--out")
    parser.add_argument("--min-digits", type=int, default=80)
    parser.add_argument("--max-digits", type=int, default=120)
    parser.add_argument("--precision", type=int, default=512)
    parser.add_argument("--root-decimals", type=int, default=30)
    parser.add_argument("--max-depth", type=int, default=100)
    parser.add_argument("--max-intervals", type=int, default=1000000)
    parser.add_argument("--tail-only", action="store_true")
    parser.add_argument("--regression", action="store_true")
    args = parser.parse_args()

    if args.regression:
        regression_reject_negative_endpoint()
        return 0
    if not args.candidate:
        parser.error("--candidate is required outside regression mode")
    if not args.out:
        parser.error("--out is required outside regression mode")

    candidate_path = Path(args.candidate)
    candidate_bytes = candidate_path.read_bytes()
    candidate = json.loads(candidate_bytes)
    cutoff = rational(
        Fraction(candidate["target_t_cutoff_decimal"]) / 2
    )
    target_width = Fraction(1, 10**args.root_decimals)

    attempts = []
    for digits in range(args.min_digits, args.max_digits + 1):
        weights, numerators, denominator = coefficient_weights(
            candidate, digits
        )
        degree = int(candidate["degree"])
        polynomial = even_laguerre_monomial(weights, degree)
        p_zero = polynomial(0)
        p_cutoff = polynomial(cutoff)
        leading = polynomial.leading_coefficient()
        attempt = {
            "digits": digits,
            "p_zero": record(p_zero),
            "p_cutoff": record(p_cutoff),
            "leading": record(leading),
        }
        if not (p_zero < 0 and p_cutoff > 0 and leading > 0):
            attempt["failure"] = "sign_condition"
            attempts.append(attempt)
            continue

        print(f"stage=signs_ok digits={digits}", flush=True)
        tail_certificate = certify_ray(
            polynomial,
            cutoff,
            args.max_depth,
            args.max_intervals,
        )
        print(
            "stage=tail_ok "
            f"leaves={tail_certificate['positive_leaves']} "
            f"depth={tail_certificate['maximum_depth']}",
            flush=True,
        )
        if args.tail_only:
            result = {
                "schema": "flint_bernstein_tail_candidate_v1",
                "claim_scope": (
                    "exact rational Bernstein ray proof at the stated "
                    "cutoff; root isolation intentionally omitted"
                ),
                "source_sha256": hashlib.sha256(
                    candidate_bytes
                ).hexdigest(),
                "dimension": 2,
                "degree": degree,
                "coefficient_denominator": str(denominator),
                "coefficient_numerators": [
                    str(value) for value in numerators
                ],
                "polynomial": {
                    "coefficient_basis": "u^k",
                    "coefficients_ascending": [
                        record(value) for value in polynomial.coeffs()
                    ],
                },
                "p_zero": record(p_zero),
                "p_cutoff": record(p_cutoff),
                "leading_coefficient": record(leading),
                "cutoff_u": record(cutoff),
                "cutoff_t": record(2 * cutoff),
                "tail_interval": {
                    "left": record(cutoff),
                    "right": "infinity",
                    "certificate": tail_certificate,
                },
                "rightmost_crossing_interval": None,
                "passed": True,
            }
            Path(args.out).write_text(json.dumps(result, indent=2) + "\n")
            print(
                "FLINT_BERNSTEIN_TAIL_OK "
                f"degree={degree} digits={digits}",
                flush=True,
            )
            return 0
        roots = approximate_roots(polynomial, args.precision)
        root_left, root_right, root_certificate = (
            isolate_crossing_without_sturm(
                polynomial,
                roots,
                cutoff,
                target_width,
            )
        )
        result = {
            "schema": "flint_bernstein_exact_candidate_v1",
            "claim_scope": (
                "exact rational Bernstein ray proof plus rigorous Arb root "
                "enclosures and exact sign bisection"
            ),
            "source_sha256": hashlib.sha256(
                candidate_bytes
            ).hexdigest(),
            "dimension": 2,
            "degree": degree,
            "coefficient_denominator": str(denominator),
            "coefficient_numerators": [str(value) for value in numerators],
            "polynomial": {
                "coefficient_basis": "u^k",
                "coefficients_ascending": [
                    record(value) for value in polynomial.coeffs()
                ],
            },
            "p_zero": record(p_zero),
            "p_cutoff": record(p_cutoff),
            "leading_coefficient": record(leading),
            "cutoff_u": record(cutoff),
            "cutoff_t": record(2 * cutoff),
            "tail_interval": {
                "left": record(cutoff),
                "right": "infinity",
                "certificate": tail_certificate,
            },
            "rightmost_crossing_interval": {
                "left": record(root_left),
                "right": record(root_right),
                "left_value": record(polynomial(root_left)),
                "right_value": record(polynomial(root_right)),
                "left_decimal_t": decimal_text(2 * root_left),
                "right_decimal_t": decimal_text(2 * root_right),
                "width_decimal": decimal_text(
                    root_right - root_left, 40
                ),
                "certificate": root_certificate,
            },
            "approximate_roots": roots,
            "passed": True,
        }
        Path(args.out).write_text(json.dumps(result, indent=2) + "\n")
        print(
            "FLINT_BERNSTEIN_EXACT_OK "
            f"degree={degree} digits={digits} "
            f"root_width<1e-{args.root_decimals}"
        )
        return 0

    failure = {
        "schema": "flint_bernstein_exact_failure_v1",
        "source_sha256": hashlib.sha256(candidate_bytes).hexdigest(),
        "attempts": attempts,
        "passed": False,
    }
    Path(args.out).write_text(json.dumps(failure, indent=2) + "\n")
    print("FLINT_BERNSTEIN_EXACT_FAIL")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
