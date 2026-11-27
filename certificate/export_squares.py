"""Generate Lean coefficient lists from an exact rational ray certificate."""
import argparse
import json
from pathlib import Path

def render(record):
    fields=[]
    for key in ('H','K','R'):
        values=record[key]
        if not values or not all(type(x) is int for x in values):
            raise ValueError('Invalid integer coefficient list')
        fields.append(f'def {key} : List ℤ := [\n  '+',\n  '.join(map(str,values))+'\n]')
    for key in ('left','sh','sk','sr'):
        v=record[key]
        if type(v) is not int or v<=0: raise ValueError('Invalid identity scale')
        fields.append(f'def {key} : ℤ := {v}')
    ns=f"HighD.SOSDataD{record['dimension']}"
    return '\n\n'.join(['import Mathlib.Algebra.Algebra.Rat',f'namespace {ns}',*fields,f'end {ns}'])+'\n'


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('record',type=Path)
    args=parser.parse_args()
    print(render(json.loads(args.record.read_text())),end='')
