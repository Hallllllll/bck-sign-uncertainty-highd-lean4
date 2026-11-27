#!/usr/bin/env python3
"""Independent cross-family adversarial audit for the d=2 sign-uncertainty proof.

Verifies from scratch (zero code shared with verify.py, audit_verify.py, or
comparison/degree22.py):
  1. Cross-file exact rational consistency across search-winner.log, witness.json,
     HighD/Data.lean, HighD/Main.lean, and HighD/WitnessPositivity.lean.
  2. Even generalized Laguerre basis expansion (d=2, alpha=0) via both closed-form
     coefficients and the raising operator matching HighD/FourierBasic.lean.
  3. Strict negative origin, positive leading coefficient, square-free polynomial
     check via exact rational GCD, Sturm root isolation across (-inf, +inf), and
     derivative positivity certification on the crossing bracket.
  4. Exact simulation of Lean's HighD/Positivity.lean rayCheck and originCheck.
  5. Rigorous rational pi-bracket verification of record_upper and comparison
     against both the degree-22 threshold 3593/1000 and the printed 0.756206237 bound.
  6. Exact 12-node rational quadrature check for all even Laguerre modes through 22.
  7. Mathematical prediction of both negative-build mutations.
  8. Automated scan of all Lean files for forbidden proof shortcuts.
  9. Automated scan of the workspace for credential, hostname, IP, and local-path leaks
     (reports category, relative path, and line number without printing matched secrets).
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import re
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as F

getcontext().prec = 60


def parse_lean_rat_list(text: str, name: str) -> list[F]:
    match = re.search(rf"def\s+{re.escape(name)}\s*:\s*List\s+ℚ\s*:=\s*\[(.*?)\]", text, re.S)
    if not match:
        raise AssertionError(f"Missing Lean list definition {name}")
    body = match.group(1)
    pairs = re.findall(r"\(\s*(-?\d+)\s*/\s*(\d+)\s*\)", body)
    if not pairs:
        raise AssertionError(f"No rationals parsed for {name}")
    leftover = re.sub(r"[\s,]", "", re.sub(r"\(\s*-?\d+\s*/\s*\d+\s*\)", "", body))
    if leftover:
        raise AssertionError(f"Unexpected tokens in {name}: {leftover!r}")
    return [F(int(num), int(den)) for num, den in pairs]


def parse_lean_rat_scalar(text: str, name: str) -> F:
    match = re.search(
        rf"def\s+{re.escape(name)}\s*:\s*ℚ\s*:=\s*\(\s*(-?\d+)\s*/\s*(\d+)\s*\)", text
    )
    if not match:
        raise AssertionError(f"Missing Lean scalar definition {name}")
    return F(int(match.group(1)), int(match.group(2)))


def poly_trim(coeffs: list[F]) -> list[F]:
    out = list(coeffs)
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_add(left: list[F], right: list[F]) -> list[F]:
    size = max(len(left), len(right))
    out = [F(0)] * size
    for idx, val in enumerate(left):
        out[idx] += val
    for idx, val in enumerate(right):
        out[idx] += val
    return poly_trim(out)


def poly_sub(left: list[F], right: list[F]) -> list[F]:
    return poly_add(left, [-val for val in right])


def poly_scale(factor: F, coeffs: list[F]) -> list[F]:
    return poly_trim([factor * val for val in coeffs])


def poly_mul_x(coeffs: list[F]) -> list[F]:
    return poly_trim([F(0)] + list(coeffs))


def poly_deriv(coeffs: list[F]) -> list[F]:
    return poly_trim([F(idx) * coeffs[idx] for idx in range(1, len(coeffs))])


def poly_eval(coeffs: list[F], point: F) -> F:
    acc = F(0)
    for coeff in reversed(coeffs):
        acc = acc * point + coeff
    return acc


def poly_divmod(dividend: list[F], divisor: list[F]) -> tuple[list[F], list[F]]:
    num = poly_trim(dividend)
    den = poly_trim(divisor)
    if not den:
        raise ZeroDivisionError("Polynomial division by zero")
    if len(num) < len(den):
        return [], num
    quot = [F(0)] * (len(num) - len(den) + 1)
    rem = list(num)
    lead = den[-1]
    while len(rem) >= len(den):
        shift = len(rem) - len(den)
        factor = rem[-1] / lead
        quot[shift] = factor
        for idx, coeff in enumerate(den):
            rem[shift + idx] -= factor * coeff
        rem = poly_trim(rem)
    return poly_trim(quot), rem


def poly_gcd(first: list[F], second: list[F]) -> list[F]:
    cur_a, cur_b = poly_trim(first), poly_trim(second)
    while cur_b:
        _, rem = poly_divmod(cur_a, cur_b)
        cur_a, cur_b = cur_b, rem
    if cur_a:
        cur_a = poly_scale(F(1) / cur_a[-1], cur_a)
    return cur_a


def sturm_chain(coeffs: list[F]) -> list[list[F]]:
    first = poly_trim(coeffs)
    second = poly_deriv(first)
    chain = [first]
    while second:
        chain.append(second)
        _, rem = poly_divmod(first, second)
        first, second = second, [-val for val in rem]
    return chain


def sign_changes(values: list[F]) -> int:
    nonzero = [1 if val > 0 else -1 for val in values if val != 0]
    return sum(1 for left, right in zip(nonzero, nonzero[1:]) if left != right)


def sturm_at(chain: list[list[F]], point: F) -> int:
    return sign_changes([poly_eval(item, point) for item in chain])


def sturm_pos_inf(chain: list[list[F]]) -> int:
    return sign_changes([item[-1] for item in chain])


def sturm_neg_inf(chain: list[list[F]]) -> int:
    return sign_changes([item[-1] * ((-1) ** (len(item) - 1)) for item in chain])


def laguerre_closed_form(order: int) -> list[F]:
    return [F((-1) ** idx * math.comb(order, idx), math.factorial(idx)) for idx in range(order + 1)]


def laguerre_raising(dim: int, order: int) -> list[F]:
    cur = [F(1)]
    for deg in range(order):
        const_term = poly_scale(F(deg) + F(dim, 2), cur)
        x_term = poly_mul_x(cur)
        xd_term = poly_mul_x(poly_deriv(cur))
        cur = poly_scale(F(1, deg + 1), poly_add(poly_sub(const_term, x_term), xd_term))
    return cur


def lean_shift_step(origin: F, head: F, tail: list[F]) -> list[F]:
    if not tail:
        return [head]
    return [head + origin * tail[0]] + lean_shift_step(origin, tail[0], tail[1:])


def lean_shift(origin: F, coeffs: list[F]) -> list[F]:
    if not coeffs:
        return []
    return lean_shift_step(origin, coeffs[0], lean_shift(origin, coeffs[1:]))


def lean_lower(width: F, coeffs: list[F]) -> F:
    if not coeffs:
        return F(0)
    tail_bound = lean_lower(width, coeffs[1:])
    return coeffs[0] + min(F(0), tail_bound) * width


def lean_ray_check(coeffs: list[F], start: F, cuts: list[F]) -> tuple[bool, list[dict]]:
    report = []
    cur = start
    for idx, endpoint in enumerate(cuts):
        shifted = lean_shift(cur, coeffs)
        bound = lean_lower(endpoint - cur, shifted)
        passed = (cur < endpoint) and (bound >= 0)
        report.append({"idx": idx, "a": cur, "b": endpoint, "lower": bound, "ok": passed})
        if not passed:
            return False, report
        cur = endpoint
    final_shifted = lean_shift(cur, coeffs)
    passed = all(coeff >= 0 for coeff in final_shifted)
    report.append({"idx": "tail", "a": cur, "min_coeff": min(final_shifted), "ok": passed})
    return passed, report


def scan_shortcuts(root: pathlib.Path) -> tuple[list[tuple[str, str, int, str]], list[tuple[str, str, int, str]]]:
    forbidden_patterns = [
        ("sorry", r"\bsorry\b"),
        ("admit", r"\badmit\b"),
        ("axiom", r"(?m)^\s*(?:private\s+)?axiom\b"),
        ("native_decide", r"\bnative_decide\b"),
        ("ofReduceBool", r"\bofReduceBool\b"),
        ("trustCompiler", r"\btrustCompiler\b"),
        ("unsafe", r"\bunsafe\b"),
        ("implemented_by", r"\bimplemented_by\b"),
        ("extern", r"\bextern\b"),
        ("csimp", r"\bcsimp\b"),
        ("partial", r"\bpartial\b"),
        ("opaque", r"\bopaque\b"),
        ("debug_option", r"set_option\s+debug\."),
    ]
    informational_patterns = [
        ("decide_kernel", r"\bdecide\s*\+\s*kernel\b"),
        ("print_axioms", r"#print\s+axioms"),
        ("set_option", r"\bset_option\b"),
    ]
    forbidden_hits: list[tuple[str, str, int, str]] = []
    info_hits: list[tuple[str, str, int, str]] = []
    for lean_file in sorted(root.rglob("*.lean")):
        if ".lake" in lean_file.parts:
            continue
        rel = lean_file.relative_to(root).as_posix()
        text = lean_file.read_text(encoding="utf-8", errors="replace")
        lines = text.splitlines()
        for label, pattern in forbidden_patterns:
            for match in re.finditer(pattern, text):
                line_no = text.count("\n", 0, match.start()) + 1
                forbidden_hits.append((label, rel, line_no, lines[line_no - 1].strip()))
        for label, pattern in informational_patterns:
            for match in re.finditer(pattern, text):
                line_no = text.count("\n", 0, match.start()) + 1
                info_hits.append((label, rel, line_no, lines[line_no - 1].strip()))
    return forbidden_hits, info_hits


def scan_leaks(root: pathlib.Path) -> list[tuple[str, str, int]]:
    slash = "/"
    abs_prefix = r"(?<![\w./-])" + slash
    patterns = [
        ("workstation_home_path", abs_prefix + "Users" + slash + r"[^\s'\"`<>]+"),
        ("linux_home_path", abs_prefix + "home" + slash + r"[A-Za-z0-9._-]+"),
        ("root_path", abs_prefix + "root" + slash + r"[^\s'\"`<>]+"),
        ("var_tmp_path", abs_prefix + "var" + slash + "tmp" + slash + r"[^\s'\"`<>]+"),
        ("tmp_socket", abs_prefix + "tmp" + slash + "bck" + r"hd[^\s'\"`]*"),
        (
            "private_ipv4",
            r"\b(?:10\.\d{1,3}\.\d{1,3}\.\d{1,3}|172\.(?:1[6-9]|2\d|3[01])\.\d{1,3}\.\d{1,3}|"
            + "192"
            + r"\."
            + "168"
            + r"\.\d{1,3}\.\d{1,3})\b",
        ),
        ("ssh_target", r"\b[a-zA-Z0-9._-]+@(?:\d{1,3}\.){3}\d{1,3}\b"),
        ("privkey_header", r"BEGIN [A-Z ]*PRIVATE KEY"),
        ("token_or_secret", r"(?i)(?:api[_-]?key\s*[:=]|password\s*[:=]|passwd\s*[:=]|bearer\s+[A-Za-z0-9._-]{12,}|ghp_[A-Za-z0-9]{20,}|sk-[A-Za-z0-9]{20,})"),
    ]
    findings: list[tuple[str, str, int]] = []
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        if ".lake" in path.parts or "__pycache__" in path.parts:
            continue
        # Avoid self-matching regex literals in audit.py itself
        if path.resolve() == pathlib.Path(__file__).resolve():
            continue
        raw = path.read_bytes()
        if b"\x00" in raw:
            continue
        text = raw.decode("utf-8", errors="replace")
        rel = path.relative_to(root).as_posix()
        for label, pattern in patterns:
            for match in re.finditer(pattern, text):
                line_no = text.count("\n", 0, match.start()) + 1
                findings.append((label, rel, line_no))
    return findings


def run_audit(root: pathlib.Path, strict_leaks: bool = False) -> int:
    print(f"Auditing workspace: {root.name}")

    # 1. Cross-file consistency
    data_lean = (root / "lean_proof/HighD/Data.lean").read_text(encoding="utf-8")
    main_lean = (root / "lean_proof/HighD/Main.lean").read_text(encoding="utf-8")
    root_lean = (root / "lean_proof/HighD.lean").read_text(encoding="utf-8")
    lakefile = (root / "lean_proof/lakefile.toml").read_text(encoding="utf-8")
    witness_json = json.loads((root / "data/witness.json").read_text(encoding="utf-8"))
    search_log = json.loads((root / "data/search-winner.log").read_text(encoding="utf-8"))

    assert 'defaultTargets = ["HighD"]' in lakefile, "lakefile.toml defaultTargets does not include HighD"
    assert "import HighD.Main" in root_lean, "HighD.lean does not import HighD.Main"

    lean_weights = parse_lean_rat_list(data_lean, "weights")
    lean_powers = parse_lean_rat_list(data_lean, "powers")
    lean_cuts = parse_lean_rat_list(data_lean, "cuts")
    lean_cutoff = parse_lean_rat_scalar(data_lean, "cutoff")
    lean_upper = parse_lean_rat_scalar(data_lean, "upper")

    json_weights = [F(item) for item in witness_json["weights"]]
    json_powers = [F(item) for item in witness_json["powers"]]
    json_cuts = [F(item) for item in witness_json["cuts"]]
    json_cutoff = F(witness_json["cutoff"])
    json_upper = F(witness_json["upper"])

    den = int(search_log["coefficient_denominator"])
    log_weights = [F(int(num), den) for num in search_log["coefficient_numerators"]]

    assert lean_weights == json_weights == log_weights
    assert lean_powers == json_powers
    assert lean_cuts == json_cuts
    assert lean_cutoff == json_cutoff
    assert lean_upper == json_upper
    assert (len(lean_weights), len(lean_powers), len(lean_cuts)) == (14, 27, 39)

    match_up = re.search(
        r"theorem\s+record_upper\s*:\s*Aplus\s+2\s*\^\s*2\s*≤\s*\((\d+)\s*/\s*(\d+)\s*:\s*ℝ\)",
        main_lean,
    )
    assert match_up and F(int(match_up.group(1)), int(match_up.group(2))) == lean_upper
    match_cmp = re.search(
        r"theorem\s+below_comparison_threshold\s*:\s*\((\d+)\s*/\s*(\d+)\s*:\s*ℝ\)\s*<\s*\((\d+)/(\d+)\)\s*/\s*\(2\s*\*\s*Real\.pi\)",
        main_lean,
    )
    assert match_cmp
    assert F(int(match_cmp.group(1)), int(match_cmp.group(2))) == lean_upper
    assert F(int(match_cmp.group(3)), int(match_cmp.group(4))) == F(3593, 1000)
    print("[PASS] 1. Cross-file exact data and root-module traversal consistency")

    # 2. Laguerre expansion
    rebuilt_closed: list[F] = []
    rebuilt_raising: list[F] = []
    for idx, weight in enumerate(lean_weights):
        closed = laguerre_closed_form(2 * idx)
        raised = laguerre_raising(2, 2 * idx)
        assert closed == raised
        rebuilt_closed = poly_add(rebuilt_closed, poly_scale(weight, closed))
        rebuilt_raising = poly_add(rebuilt_raising, poly_scale(weight, raised))
    assert rebuilt_closed == lean_powers == rebuilt_raising
    assert sum(lean_weights) == lean_powers[0] < 0 < lean_powers[-1]
    print(f"[PASS] 2. Laguerre expansion (degree 26), P(0) = {lean_powers[0]} < 0, lead > 0")

    # 3. Root isolation, square-free GCD, Sturm chain, derivative positivity
    grid = witness_json["root_grid"]
    assert grid["denominator"] == 10**24
    t_lo = F(grid["lower"], grid["denominator"])
    t_hi = F(grid["upper"], grid["denominator"])
    assert t_lo == F(3591653064602377735945107, 10**24)
    assert t_hi == lean_cutoff == F(3591653064602377735945108, 10**24)
    assert poly_eval(lean_powers, t_lo) < 0 < poly_eval(lean_powers, t_hi)
    assert poly_gcd(lean_powers, poly_deriv(lean_powers)) == [F(1)]
    chain = sturm_chain(lean_powers)
    v_ninf = sturm_neg_inf(chain)
    v_zero = sturm_at(chain, F(0))
    v_lo = sturm_at(chain, t_lo)
    v_hi = sturm_at(chain, t_hi)
    v_pinf = sturm_pos_inf(chain)
    assert (v_lo - v_hi, v_hi - v_pinf) == (1, 0)
    deriv_lb = lean_lower(t_hi - t_lo, lean_shift(t_lo, poly_deriv(lean_powers)))
    assert deriv_lb > 0
    print(
        f"[PASS] 3. Square-free; Sturm (-inf,0,t_lo,t_hi,+inf)=({v_ninf},{v_zero},{v_lo},{v_hi},{v_pinf}); "
        f"P' > {float(deriv_lb):.4f} on [t_lo,t_hi]"
    )

    # 4. Exact simulation of Lean Positivity.lean
    ok_ray, ray_report = lean_ray_check(lean_powers, lean_cutoff, lean_cuts)
    assert ok_ray
    min_bounded = min(ray_report[:-1], key=lambda item: item["lower"])
    print(
        f"[PASS] 4. Lean rayCheck simulation passed (39 intervals + tail); "
        f"tightest lower={float(min_bounded['lower']):.6e} at interval {min_bounded['idx']}"
    )

    # 5. Rational pi and upper bound checks
    pi_lo = F("3.14159265358979323846")
    pi_hi = F("3.14159265358979323847")
    assert lean_cutoff <= lean_upper * 2 * pi_lo
    assert lean_upper * 2 * pi_hi < F(3593, 1000)
    nc_sq = F("0.756206237") ** 2
    assert lean_upper < F(3593, 1000) / (2 * pi_hi) < nc_sq
    print(
        f"[PASS] 5. Bound check: cutoff/(2*pi_lo) <= {lean_upper} < (3593/1000)/(2*pi_hi) < 0.756206237^2"
    )

    # 6. Degree-22 quadrature comparison
    deg22 = json.loads((root / "comparison/degree22.json").read_text(encoding="utf-8"))
    nodes = [F(item) for item in deg22["nodes"]]
    qweights = [F(item) for item in deg22["weights"]]
    assert len(nodes) == 12 and len(qweights) == 12
    assert len(set(nodes)) == 12 and sorted(nodes) == nodes
    assert nodes[0] == F(3593, 1000) and all(val > 0 for val in qweights)
    for idx in range(12):
        mode = laguerre_closed_form(2 * idx)
        assert sum(w * poly_eval(mode, x) for x, w in zip(nodes, qweights)) == F(1)
    print("[PASS] 6. Exact 12-node positive rational quadrature matches L_0..L_22 at 0")

    # 7. Negative-build predictions
    neg1_weights = list(lean_weights)
    neg1_weights[-1] = -neg1_weights[-1]
    neg1_poly: list[F] = []
    for idx, weight in enumerate(neg1_weights):
        neg1_poly = poly_add(neg1_poly, poly_scale(weight, laguerre_closed_form(2 * idx)))
    assert neg1_poly != lean_powers
    ok_neg2, rep_neg2 = lean_ray_check(lean_powers, t_lo, lean_cuts)
    assert not ok_neg2 and rep_neg2[0]["lower"] < 0
    print(
        f"[PASS] 7. Negative mutations verified: Neg #1 breaks power_coordinates; "
        f"Neg #2 fails rayCheck at interval 0 (lower={float(rep_neg2[0]['lower']):.6e})"
    )

    # 8. Forbidden proof shortcut scan
    forbidden_hits, info_hits = scan_shortcuts(root)
    if forbidden_hits:
        print("[FAIL] 8. Forbidden proof shortcuts detected:")
        for label, rel, line_no, line in forbidden_hits:
            print(f"  [{label}] {rel}:{line_no}: {line}")
        return 1
    print(f"[PASS] 8. Forbidden shortcut scan clean (0 forbidden hits; {len(info_hits)} benign decide+kernel/set_option/#print axioms entries)")
    for label, rel, line_no, line in info_hits:
        print(f"  [info:{label}] {rel}:{line_no}: {line}")

    # 9. Credential / hostname / path leak scan (never prints matched secret text)
    leaks = scan_leaks(root)
    if leaks:
        print(f"[WARN] 9. Leak/path scan flagged {len(leaks)} finding(s) (category, file, line only):")
        for label, rel, line_no in leaks:
            print(f"  [{label}] {rel}:{line_no}")
        if strict_leaks:
            return 1
    else:
        print("[PASS] 9. Credential, IP, and local-path leak scan clean (0 findings)")

    return 0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parent.parent,
        help="Path to the research_workspace_bck_highd root directory",
    )
    parser.add_argument(
        "--strict-leaks",
        action="store_true",
        help="Exit nonzero if any path/host/leak pattern matches anywhere in --root",
    )
    args = parser.parse_args()
    sys.exit(run_audit(args.root, strict_leaks=args.strict_leaks))


if __name__ == "__main__":
    main()
