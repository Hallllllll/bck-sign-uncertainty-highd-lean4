"""Check the public Route A source, mathematical data links and build evidence."""
import ast
from fractions import Fraction as Q
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import re
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from route_a.check_sos_data import check_sos
from route_a.export_lean_data import render as render_main
from certificate.export_squares import render as render_sos


def require(condition, message):
    if not condition: raise ValueError(message)


def main():
    ev=ROOT/'evidence/routeA-full'
    project=ROOT/'lean_proof'
    for line in (ev/'sources.sha256').read_text().splitlines():
        digest,name=line.split(None,1)
        require(sha256((project/name).read_bytes()).hexdigest()==digest,f'Changed source {name}')
    modules={'HighD',*('HighD.'+f.stem for f in (project/'HighD').glob('*.lean'))}
    statuses=dict(line.split('\t') for line in (ev/'status.tsv').read_text().splitlines())
    require((ev/'exit').read_text().strip()=='0' and statuses.get('build')=='0','Build incomplete')
    require({m for m in modules if statuses.get('replay-'+m)=='0'}==modules, 'Missing replay')
    queries=(ROOT/'verification/Axioms.lean').read_text().splitlines()
    theorems=[line.split()[-1] for line in queries if line.startswith('#print axioms ')]
    wanted=[f"'{t}' depends on axioms: [propext, Classical.choice, Quot.sound]" for t in theorems]
    require((ev/'axioms.log').read_text().splitlines()==wanted,'Axiom transcript mismatch')
    for d,stem,cert in [(2,'d128','degree128-lp-lifted'),(3,'d3','degree112-hermite'),(4,'d4','degree144-hermite')]:
        data=json.loads((ROOT/f'route_a/data/d{d}/{cert}.json').read_text())
        sos=json.loads((ROOT/f'evidence/routeA-exact/{stem}-squares.log').read_text())
        check_sos(data,sos)
        high=project/'HighD'
        require(render_main(data)==(high/f'RouteDataD{d}.lean').read_text(),'Witness export mismatch')
        require(render_sos(sos)==(high/f'SOSDataD{d}.lean').read_text(),'Square export mismatch')
        u=Q(data['upper'])
        require(f'Aplus {d} ^ 2 ≤ ({u.numerator} / {u.denominator} : ℝ)' in (high/'Main.lean').read_text(),
                'Public theorem literal mismatch')
        neg=ROOT/f'audit/route_a/negative/d{d}'
        require((neg/'exit').read_text().strip()=='0' and
                (neg/'status.tsv').read_text()=='weight\t1\ncutoff\t1\nrestored\t0\n','Mutation statuses')
        for kind,line in (('weight',15),('cutoff',17)):
            log=(neg/f'{kind}.log').read_text()
            require(f'error: HighD/WinnerD{d}.lean:{line}:' in log and 'false' in log,
                    'Missing expected proof failure')
        digest=sha256((high/f'RouteDataD{d}.lean').read_bytes()).hexdigest()
        require((neg/'restored.sha256').read_text().split()[0]==digest,'Restoration hash mismatch')
    # Load the earlier scanner by file to avoid the identically named verifier package.
    spec=importlib.util.spec_from_file_location('source_scan',ROOT/'audit/audit.py')
    scan=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(scan)
    require(not scan.scan_shortcuts(ROOT)[0], 'Lean proof shortcut found')
    require(not scan.scan_leaks(ROOT),'Private path or credential-like string found')
    for path in [*ROOT.glob('*verify.py'),*(ROOT/'route_a').glob('*verify.py'),*(ROOT/'baseline').glob('*verify*.py')]:
        tree=ast.parse(path.read_text())
        for node in ast.walk(tree):
            if isinstance(node,ast.Call) and isinstance(node.func,ast.Name):
                require(node.func.id not in {'eval','exec','compile'},f'Dynamic code in {path.name}')
    print(f'PASS {len(modules)} compiled and replayed modules, {len(theorems)} axiom queries, 3 exact data pairs, 6 rejected mutants, 3 restorations')
    print('PASS source hashes, Lean trust scan, arithmetic-verifier source scan and release privacy scan')

if __name__=='__main__':main()
