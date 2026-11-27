"""Match a verified Route A witness against an exact integer SOS log."""
import argparse
import json
import sys
from fractions import Fraction
from itertools import zip_longest
from pathlib import Path

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def square(coefficients):
    result = [0] * (2*len(coefficients)-1)
    for j, coefficient in enumerate(coefficients):
        result[2*j] += coefficient**2
        for k in range(j+1, len(coefficients)):
            result[j+k] += 2*coefficient*coefficients[k]
    return result


def check_sos(data, sos):
    integers = data["integer_data"]
    cutoff = Fraction(data["bracket"][1])
    n = len(data["powers"])-1
    if (sos["dimension"], sos["degree"], sos["A"], sos["D"]) != (
            data["dimension"], n, cutoff.numerator, cutoff.denominator):
        raise ValueError("SOS dimension, degree or reduced cutoff mismatch")
    if list(map(Fraction, sos["bracket"])) != list(map(Fraction, data["bracket"])):
        raise ValueError("SOS bracket mismatch")
    for field in ("weights", "powers"):
        if list(map(int, integers[field])) != sos[field]:
            raise ValueError(f"SOS normalization mismatch in {field}")
    left, sh, sk, sr = (sos[key] for key in ("left", "sh", "sk", "sr"))
    h, k, residual = (sos[key] for key in ("H", "K", "R"))
    if (min(left, sh, sk, sr) <= 0 or not h or not k or not residual or
            any(c < 0 for c in residual)):
        raise ValueError("Invalid SOS multipliers or residual signs")
    hs = square(h)
    ks = square(k)
    a, b = cutoff.numerator, cutoff.denominator
    shifted = [-a*ks[0], *(b*x-a*y for x, y in zip(ks, ks[1:])), b*ks[-1]]
    for expected, x, y, r in zip_longest(sos["powers"], hs, shifted, residual, fillvalue=0):
        if left*expected != sh*x+sk*y+sr*r:
            raise ValueError("Exact SOS coefficient identity failed")
    return n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("sos", type=Path)
    args = parser.parse_args()
    data = json.loads(args.certificate.read_text())
    degree = check_sos(data, json.loads(args.sos.read_text()))
    print(f"PASS exact SOS d={data['dimension']} degree={degree}; normalized inputs match")


if __name__ == "__main__":
    main()
