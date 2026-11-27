#!/usr/bin/env python3
"""Exact rational certification of a d=2 even-Laguerre candidate."""

from __future__ import annotations

import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from flint import ctx, fmpq, fmpq_poly


def rational(value: Fraction) -> fmpq:
    return fmpq(value.numerator, value.denominator)


def record(value: fmpq) -> dict[str, str]:
    return {"num": str(value.p), "den": str(value.q)}


def coefficient_weights(
    candidate: dict, denominator_digits: int
) -> tuple[list[fmpq], list[int], int]:
    denominator = 10**denominator_digits
    numerators = [
        round(Fraction(value) * denominator)
        for value in candidate["coeff_decimal"]
    ]
    return (
        [fmpq(value, denominator) for value in numerators],
        numerators,
        denominator,
    )


def even_laguerre_monomial(
    weights: list[fmpq], degree: int
) -> fmpq_poly:
    if (degree // 2) + 1 != len(weights):
        raise ValueError("weight count does not match degree")
    if degree == 0:
        return fmpq_poly(weights[0])

    x = fmpq_poly([0, 1])
    previous = fmpq_poly(1)
    current = 1 - 2 * x
    polynomial = weights[0] * previous
    for n in range(1, degree):
        following = (
            ((1 - 2 * x + 2 * n) * current - n * previous) / (n + 1)
        )
        previous, current = current, following
        if (n + 1) % 2 == 0:
            polynomial += weights[(n + 1) // 2] * current
    return polynomial


def sturm_sequence(polynomial: fmpq_poly) -> list[fmpq_poly]:
    if polynomial.degree() <= 0:
        return [polynomial]
    sequence = [polynomial, polynomial.derivative()]
    while sequence[-1] != 0:
        _, remainder = divmod(sequence[-2], sequence[-1])
        if remainder == 0:
            break
        sequence.append(-remainder)
    return sequence


def sign(value: fmpq) -> int:
    return (value > 0) - (value < 0)


def variations_at(sequence: list[fmpq_poly], point: fmpq) -> int:
    signs = [
        sign(polynomial(point))
        for polynomial in sequence
        if polynomial(point) != 0
    ]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def variations_at_infinity(sequence: list[fmpq_poly]) -> int:
    signs = [sign(polynomial.leading_coefficient()) for polynomial in sequence]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def root_count(
    sequence: list[fmpq_poly], left: fmpq, right: fmpq
) -> int:
    return variations_at(sequence, left) - variations_at(sequence, right)


def positive_root_count(
    polynomial: fmpq_poly,
) -> int:
    sequence = sturm_sequence(polynomial)
    return variations_at(sequence, fmpq(0)) - variations_at_infinity(
        sequence
    )


def cauchy_bound(polynomial: fmpq_poly) -> fmpq:
    leading = polynomial.leading_coefficient()
    coefficients = polynomial.coeffs()
    maximum = max(
        abs(value / leading) for value in coefficients[:-1]
    )
    return maximum.ceil() + 1


def decimal_text(value: fmpq, digits: int = 70) -> str:
    scale = 10**digits
    scaled = Fraction(int(value.p), int(value.q)) * scale
    integer = scaled.numerator // scaled.denominator
    sign_text = "-" if integer < 0 else ""
    integer = abs(integer)
    whole, fractional = divmod(integer, scale)
    return f"{sign_text}{whole}.{fractional:0{digits}d}"


def approximate_roots(polynomial: fmpq_poly, precision: int) -> list[dict]:
    ctx.prec = precision
    result = []
    for root, multiplicity in polynomial.complex_roots():
        real_mid = float(root.real.mid())
        imaginary_contains_zero = root.imag.contains(0)
        result.append(
            {
                "real_mid": real_mid,
                "real_enclosure": str(root.real),
                "imaginary_enclosure": str(root.imag),
                "imaginary_contains_zero": imaginary_contains_zero,
                "multiplicity": multiplicity,
            }
        )
    return result


def isolate_final_crossing(
    polynomial: fmpq_poly,
    roots: list[dict],
    cutoff: fmpq,
    target_width: Fraction,
) -> tuple[fmpq, fmpq, dict]:
    cutoff_float = float(Fraction(int(cutoff.p), int(cutoff.q)))
    real_candidates = sorted(
        root["real_mid"]
        for root in roots
        if root["imaginary_contains_zero"]
        and 0 < root["real_mid"] < cutoff_float
    )
    if not real_candidates:
        raise RuntimeError("no real root candidate below cutoff")

    center = Fraction(real_candidates[-1])
    span = Fraction(1, 10**12)
    left_fraction = center - span
    right_fraction = center + span
    for _ in range(200):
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
        raise RuntimeError("could not build exact negative-positive bracket")

    sturm = sturm_sequence(polynomial)
    if root_count(sturm, left, right) != 1:
        raise RuntimeError("initial crossing bracket does not contain one root")
    if root_count(sturm, right, cutoff) != 0:
        raise RuntimeError("additional roots lie after isolated crossing")

    derivative_gcd = polynomial.gcd(polynomial.derivative())
    if derivative_gcd.degree() > 0:
        derivative_sturm = sturm_sequence(derivative_gcd)
        if root_count(derivative_sturm, left, right) != 0:
            raise RuntimeError("isolated crossing is not simple")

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
    if root_count(sturm, left, right) != 1:
        raise RuntimeError("final bracket does not contain exactly one root")

    return left, right, {
        "bisection_iterations": iterations,
        "initial_sturm_root_count": 1,
        "final_sturm_root_count": 1,
        "roots_after_crossing_before_cutoff": 0,
        "simple": True,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--min-digits", type=int, default=18)
    parser.add_argument("--max-digits", type=int, default=36)
    parser.add_argument("--precision", type=int, default=384)
    parser.add_argument("--root-decimals", type=int, default=26)
    args = parser.parse_args()

    candidate_path = Path(args.candidate)
    candidate_bytes = candidate_path.read_bytes()
    candidate = json.loads(candidate_bytes)
    if candidate.get("dimension") != 2:
        raise RuntimeError("this verifier is dimension-2 only")
    cutoff_text = candidate.get("target_t_cutoff_decimal")
    if cutoff_text is None:
        raise RuntimeError("candidate lacks exact target-t decimal")
    cutoff = rational(Fraction(cutoff_text) / 2)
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

        root_bound = fmpq(cauchy_bound(polynomial))
        sturm = sturm_sequence(polynomial)
        tail_roots = root_count(sturm, cutoff, root_bound)
        attempt["root_bound"] = record(root_bound)
        attempt["tail_root_count"] = tail_roots
        if tail_roots != 0:
            attempt["failure"] = "tail_root_count"
            attempts.append(attempt)
            continue

        roots = approximate_roots(polynomial, args.precision)
        root_left, root_right, root_certificate = isolate_final_crossing(
            polynomial,
            roots,
            cutoff,
            target_width,
        )
        root_left_value = polynomial(root_left)
        root_right_value = polynomial(root_right)
        result = {
            "schema": "flint_exact_sturm_candidate_v1",
            "claim_scope": (
                "exact rational sign and Sturm certificate for a d=2 "
                "even-Laguerre self-dual candidate"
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
            "cauchy_root_bound": record(root_bound),
            "tail_interval": {
                "left": record(cutoff),
                "right": record(root_bound),
                "sturm_root_count": 0,
            },
            "rightmost_crossing_interval": {
                "left": record(root_left),
                "right": record(root_right),
                "left_value": record(root_left_value),
                "right_value": record(root_right_value),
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
            "FLINT_EXACT_STURM_OK "
            f"degree={degree} digits={digits} "
            f"root_width<1e-{args.root_decimals}"
        )
        return 0

    failure = {
        "schema": "flint_exact_sturm_failure_v1",
        "source_sha256": hashlib.sha256(
            candidate_bytes
        ).hexdigest(),
        "attempts": attempts,
        "passed": False,
    }
    Path(args.out).write_text(json.dumps(failure, indent=2) + "\n")
    print("FLINT_EXACT_STURM_FAIL")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
