#!/usr/bin/env python3
"""Re-solve the LP active contact system in multiprecision."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import mpmath as mp


def laguerre_table(u: mp.mpf, alpha: mp.mpf, degree: int) -> list[mp.mpf]:
    x = 2 * u
    values = [mp.mpf(1)]
    if degree == 0:
        return values
    values.append(alpha + 1 - x)
    for k in range(1, degree):
        values.append(
            (
                (2 * k + 1 + alpha - x) * values[k]
                - (k + alpha) * values[k - 1]
            )
            / (k + 1)
        )
    return values


def even_basis(
    u: mp.mpf, alpha: mp.mpf, degree: int
) -> list[mp.mpf]:
    values = laguerre_table(u, alpha, degree)
    return [values[2 * j] for j in range(degree // 2 + 1)]


def normalized(values: list[mp.mpf]) -> tuple[list[mp.mpf], mp.mpf]:
    scale = max(abs(value) for value in values)
    return [value / scale for value in values], scale


def independent_rows(
    rows: list[tuple[list[mp.mpf], mp.mpf, str]],
    dimension: int,
) -> list[tuple[list[mp.mpf], mp.mpf, str]]:
    selected = []
    echelon: list[tuple[int, list[mp.mpf]]] = []
    tolerance = mp.mpf("1e-70")
    for row, rhs, label in rows:
        reduced = list(row)
        reduced_rhs = rhs
        for pivot, basis_row, basis_rhs in echelon:
            factor = reduced[pivot] / basis_row[pivot]
            reduced = [
                reduced[index] - factor * basis_row[index]
                for index in range(dimension)
            ]
            reduced_rhs -= factor * basis_rhs
        pivot = max(
            range(dimension), key=lambda index: abs(reduced[index])
        )
        if abs(reduced[pivot]) <= tolerance:
            continue
        inverse = 1 / reduced[pivot]
        reduced = [value * inverse for value in reduced]
        reduced_rhs *= inverse
        echelon.append((pivot, reduced, reduced_rhs))
        selected.append((row, rhs, label))
        if len(selected) == dimension:
            return selected
    raise RuntimeError(
        f"active system has rank {len(selected)} below {dimension}"
    )


def residual(
    row: list[mp.mpf], rhs: mp.mpf, solution: list[mp.mpf]
) -> mp.mpf:
    return abs(mp.fdot(row, solution) - rhs)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--digits", type=int, default=110)
    args = parser.parse_args()

    mp.mp.dps = args.digits
    candidate = json.loads(Path(args.candidate).read_text())
    degree = int(candidate["degree"])
    dimension = degree // 2 + 2
    alpha = mp.mpf(candidate["alpha"])
    u0 = mp.mpf(candidate["basis_u_cutoff_decimal"])
    zero_margin = mp.mpf(candidate.get("zero_margin_decimal", "1e-9"))
    top_floor = mp.mpf(candidate.get("top_floor_decimal", "0"))
    normalization = candidate.get("normalization", "tail_integral")
    if normalization != "point_u0_plus_half":
        raise RuntimeError("refinement currently needs point normalization")

    rows: list[tuple[list[mp.mpf], mp.mpf, str]] = []
    point_values, point_scale = normalized(
        even_basis(u0 + mp.mpf("0.5"), alpha, degree)
    )
    rows.append((point_values + [mp.mpf(0)], 1 / point_scale, "normalization"))

    active = candidate.get("active_constraints", {})
    if active.get("origin"):
        values, scale = normalized(even_basis(mp.mpf(0), alpha, degree))
        rows.append(
            (
                [-value for value in values] + [mp.mpf(-1)],
                zero_margin,
                "origin",
            )
        )
    if active.get("top_bound"):
        row = [mp.mpf(0)] * dimension
        row[degree // 2] = 1
        rows.append((row, top_floor, "top_bound"))
    if active.get("margin_bound"):
        row = [mp.mpf(0)] * dimension
        row[-1] = 1
        rows.append((row, mp.mpf(1), "margin_bound"))

    for index, cut_text in enumerate(
        candidate.get("active_cuts_decimal", [])
    ):
        values, scale = normalized(
            even_basis(mp.mpf(cut_text), alpha, degree)
        )
        rows.append(
            (values + [mp.mpf(-1)], mp.mpf(0), f"active_cut_{index}")
        )

    selected = independent_rows(rows, dimension)
    matrix = mp.matrix([item[0] for item in selected])
    right_hand_side = mp.matrix([item[1] for item in selected])
    solution = mp.lu_solve(matrix, right_hand_side)

    maximum_residual = max(
        residual(row, rhs, solution)
        for row, rhs, _ in selected
    )
    all_active_residual = max(
        residual(row, rhs, solution) for row, rhs, _ in rows
    )
    coefficients = list(solution[:-1])
    margin = solution[-1]

    p_zero = mp.fdot(coefficients, even_basis(0, alpha, degree))
    p_cutoff = mp.fdot(coefficients, even_basis(u0, alpha, degree))
    top = coefficients[-1]
    print(f"rank={len(selected)} selected_residual={mp.nstr(maximum_residual, 8)}")
    print(f"active_residual={mp.nstr(all_active_residual, 8)}")
    print(f"p0={mp.nstr(p_zero, 40)}")
    print(f"pcut={mp.nstr(p_cutoff, 40)}")
    print(f"top={mp.nstr(top, 40)}")
    print(f"margin={mp.nstr(margin, 40)}")
    if not (
        p_zero < 0
        and p_cutoff > 0
        and top >= 0
        and margin >= mp.mpf("-1e-60")
    ):
        raise RuntimeError("refined contact solution has invalid signs")
    if maximum_residual > mp.mpf("1e-65"):
        raise RuntimeError("selected active equations are inconsistent")
    if all_active_residual > mp.mpf("1e-2"):
        raise RuntimeError("refined solution misses an active equation")

    refined = dict(candidate)
    refined["coeff_decimal"] = [
        mp.nstr(value, args.digits - 5) for value in coefficients
    ]
    refined["contact_refinement"] = {
        "method": "multiprecision_square_active_contact_system",
        "digits": args.digits,
        "selected_labels": [label for _, _, label in selected],
        "rank": len(selected),
        "maximum_selected_residual": mp.nstr(maximum_residual, 20),
        "maximum_active_residual": mp.nstr(all_active_residual, 20),
        "p_zero": mp.nstr(p_zero, 80),
        "p_cutoff": mp.nstr(p_cutoff, 80),
        "top_coefficient": mp.nstr(top, 80),
        "margin": mp.nstr(margin, 80),
    }
    Path(args.out).write_text(json.dumps(refined, indent=2) + "\n")
    print("CONTACT_REFINEMENT_OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
