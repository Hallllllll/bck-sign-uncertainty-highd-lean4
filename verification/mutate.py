"""Apply a single negative-test mutation to a scratch RouteData module."""
import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re


def integers(text, name):
    match=re.search(r'def '+name+r' : List ℤ := \[([^\]]+)\]',text,re.S)
    if not match: raise ValueError(f'{name} was missing')
    return match, [int(x.strip()) for x in match[1].split(',')]


def replace(text, begin, end, value):
    return text[:begin]+str(value)+text[end:]


def mutate(file, kind):
    s=file.read_text()
    w, weights=integers(s,'weights')
    _, powers=integers(s,'powers')
    degree=2*(len(weights)-1)
    if len(powers)!=degree+1 or min(weights[-1],powers[-1])<=0:
        raise ValueError('Original leading term should be strictly positive')
    if kind=='weight':
        found=list(re.finditer(r'-?\d+',w[1]))[-1]
        s=replace(s,w.start(1)+found.start(),w.start(1)+found.end(),-weights[-1])
        print(f'degree {degree}: top Laguerre weight changed from positive to negative')
    else:
        a=re.search(r'def A : ℤ := (\d+)',s)
        d=int(re.search(r'def D : ℤ := (\d+)',s)[1])
        original=int(a[1])
        # Exact sign by homogeneous Horner evaluation. Both denominators are positive.
        def sign(n):
            accum,scale=0,1
            for c in reversed(powers):
                accum=accum*n+c*scale
                scale*=d
            return (accum>0)-(accum<0)
        if (sign(original-1),sign(original))!=(-1,1):
            raise ValueError('Mutation must straddle the actual sign-changing root')
        print(f'degree {degree}: P({Fraction(original-1,d)})<0<P({Fraction(original,d)})')
        s=replace(s,a.start(1),a.end(1),original-1)
    print('original_sha256',sha256(file.read_bytes()).hexdigest())
    file.write_text(s)
    print('mutant_sha256',sha256(file.read_bytes()).hexdigest())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scratch_file',type=Path)
    parser.add_argument('mutation',choices=['weight','cutoff'])
    args=parser.parse_args()
    mutate(args.scratch_file,args.mutation)
