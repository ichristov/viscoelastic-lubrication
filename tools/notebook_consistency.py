#!/usr/bin/env python3
"""Consistency of the notebooks with each other and with the committed CSVs.

1. Copied code: every top-level function or class defined in more than one place (the code cells of the notebooks, the
   scripts in tools/) is compared by the SHA-256 of its source; groups of identical copies are printed, and every
   name with more than one version is listed with where each version lives.
2. Recorded data: every value a notebook records inline from a CSV of tools/ is compared with that CSV, exactly (as
   text, as exact fractions or polynomials in c, and floats to the digits recorded), and the numbers one notebook, or
   a figure script, takes from another notebook's printed output are compared with that output.
It reads the notebooks as committed (their code, and the printed sign change and range of De0 it compares with), the
scripts and the CSVs, and runs nothing else:

    python3 tools/notebook_consistency.py

Needs SymPy.
"""
import ast
import csv
import hashlib
import json
import re
from fractions import Fraction
from pathlib import Path

NOTEBOOKS = ['oldroydb_cylinder_series', 'oldroydb_cylinder_series_checks', 'oldroydb_cylinder_dilute',
             'oldroydb_cylinder_dilute_checks', 'oratis_2025_cylinder_incline']
SCRIPTS = ['oldroydb_cylinder_series_runs', 'oldroydb_cylinder_dilute_runs', 'oldroydb_cylinder_finite_c_runs',
           'oldroydb_cylinder_dilute_benchmark', 'oldroydb_cylinder_dilute_checks', 'oldroydb_cylinder_dilute_first_order',
           'paper_figure_schematic', 'paper_figure_dilute', 'paper_figure_growth', 'paper_figure_data',
           'digitize_oratis_fig3', 'digitize_oratis_supp_fig1']
ORATIS = ['oratis_2025_cylinder_incline']                               # the reanalysis
read = lambda path: [r for r in csv.reader(line for line in open(path) if not line.startswith('#'))][1:]
cells = {nb: [''.join(c['source']) for c in json.load(open(f'notebooks/{nb}.ipynb'))['cells'] if c['cell_type'] == 'code']
         for nb in NOTEBOOKS}
code_index = {nb: [i for i, c in enumerate(json.load(open(f'notebooks/{nb}.ipynb'))['cells']) if c['cell_type'] == 'code']
              for nb in NOTEBOOKS}

def python_only(source):
    """The source with IPython magics and shell lines commented out, so that it parses."""
    return '\n'.join('#' + l if l.lstrip().startswith(('%', '!')) else l for l in source.split('\n'))

# 1. copied code
definitions = {}
places = [(f'{nb} cell {code_index[nb][k]}', src) for nb in NOTEBOOKS for k, src in enumerate(cells[nb])]
places += [(f'tools/{name}.py', Path(f'tools/{name}.py').read_text()) for name in sorted(SCRIPTS)]
for where, src in places:
    src = python_only(src)
    for node in ast.parse(src).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            text = ast.get_source_segment(src, node)
            definitions.setdefault(node.name, []).append((where, hashlib.sha256(text.encode()).hexdigest()[:12]))
print('COPIED CODE: names defined in more than one place, grouped by identical source (SHA-256)')
differing = []
for name in sorted(definitions):
    entries = definitions[name]
    if len(entries) < 2:
        continue
    groups = {}
    for where, h in entries:
        groups.setdefault(h, []).append(where)
    if len(groups) > 1:
        differing.append(name)
    print(f'  {name}: ' + ' | '.join(f'{h}: ' + ', '.join(ws) for h, ws in groups.items()))
print(f'  {sum(len(v) > 1 for v in definitions.values())} names copied; with more than one version: {", ".join(differing) or "none"}')

# 2. recorded data
def literal(nb, name):
    """The value assigned to name in a code cell of nb (a literal, or dict(...) of literals), and the cell index."""
    for k, src in enumerate(cells[nb]):
        for node in ast.parse(python_only(src)).body:
            if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets):
                value = eval(compile(ast.Expression(node.value), name, 'eval'), {'dict': dict, '__builtins__': {}})
                return value, code_index[nb][k]
    raise KeyError(name)

checks = []
def check(label, ok, detail=''):
    """Record and print one comparison."""
    checks.append(ok)
    print(f'  {label}: {"identical" if ok else "DIFFERS"}{"; " + detail if detail else ""}')

print('\nRECORDED DATA against the committed CSVs')
# digitized data in the oratis notebook, in the columns it records (the legend columns dropped)
mapping = {'fig3_text': ('tools/oratis_fig3_digitized.csv', lambda r: [r[0], r[1], r[3], r[6], r[7]]),
           'supp_text': ('tools/oratis_supp_fig1_digitized.csv', lambda r: [r[0], r[1], r[3], r[4]])}
for nb in ORATIS:
    for name, (path, columns) in mapping.items():
        text, i = literal(nb, name)
        inline = [line.split(',') for line in text.split()]
        check(f'{nb} cell {i}, {name} against {path}', inline == [columns(r) for r in read(path)],
              f'{len(inline)} rows')
# the benchmark sweep
sweep = read('tools/oldroydb_cylinder_dilute_benchmark.csv')
for nb in ['oldroydb_cylinder_dilute', 'oldroydb_cylinder_dilute_checks']:
    text, i = literal(nb, 'sweep_text')
    check(f'{nb} cell {i}, sweep_text against the benchmark CSV', [l.split(',') for l in text.split()] == sweep,
          f'{len(sweep)} rows')
text, i = literal('oldroydb_cylinder_dilute', 'checks_text')
checks_csv = read('tools/oldroydb_cylinder_dilute_checks.csv')
check(f'oldroydb_cylinder_dilute cell {i}, checks_text against the checks CSV', [l.split(',') for l in text.split()] == checks_csv,
      f'{len(checks_csv)} rows')
best = {r[0]: r for r in sweep if r[1:5] == ['160', '40', '16', '1e-08']}
for nb in ORATIS:
    text, i = literal(nb, 'benchmark_text')
    inline = [l.split(',') for l in text.split()]
    check(f'{nb} cell {i}, benchmark_text against the X = 160 rows (De, free L, D, w)',
          inline == [[best[r[0]][0], best[r[0]][11], best[r[0]][12], best[r[0]][10]] for r in inline] and len(inline) == len(best),
          f'{len(inline)} rows')
value, i = literal('oldroydb_cylinder_dilute', 'recorded_De1')
row = next(r for r in sweep if r[:5] == ['1', '80', '40', '16', '1e-08'])
cols = {'held_T': 8, 'free_q': 9, 'free_w': 10, 'free_L': 11, 'free_D': 12}
check(f'oldroydb_cylinder_dilute cell {i}, recorded_De1 against the De = 1, X = 80 row',
      all(v == float(row[cols[k]]) for k, v in value.items()), f'{len(value)} values')
# the coefficients at first order in c
coefficients = read('tools/oldroydb_cylinder_dilute_coefficients.csv')
free = {(q, int(n)): Fraction(v) for s, q, n, v in coefficients if s == 'free'}
for nb in ['oldroydb_cylinder_series', 'oldroydb_cylinder_dilute', 'oldroydb_cylinder_dilute_checks']:
    value, i = literal(nb, 'dilute_recorded')
    pairs = [((k, n), Fraction(v)) for k, d in value.items() for n, v in d.items()]
    check(f'{nb} cell {i}, dilute_recorded against the free rows of the coefficients CSV',
          all(free[key] == v for key, v in pairs) and {key for key, _ in pairs} == {key for key in free if key[0] in value},
          f'{len(pairs)} coefficients')
for nb in ORATIS:
    value, i = literal(nb, 'FIRST')
    check(f'{nb} cell {i}, FIRST (the first terms) against the coefficients CSV',
          all(Fraction(a).limit_denominator(1000) == free[(k, n)] for k, (a, n) in value.items()))
# finite c
finite = {(cv, q, int(n)): Fraction(v) for cv, q, n, v in read('tools/oldroydb_cylinder_finite_c_coefficients.csv')}
for nb in ['oldroydb_cylinder_series']:
    value, i = literal(nb, 'finite_c_recorded')
    pairs = [((cv, k, n), Fraction(v)) for cv, d in value.items() for k, e in d.items() for n, v in e.items()]
    check(f'{nb} cell {i}, finite_c_recorded against the finite-c CSV', all(finite[key] == v for key, v in pairs),
          f'{len(pairs)} coefficients')
# the range of the first-order result
csv_first = {q: float(De) for q, De, _ in read('tools/oldroydb_cylinder_dilute_first_order.csv')}
for nb in ORATIS:
    value, i = literal(nb, 'FIRST_ORDER_10')
    check(f'{nb} cell {i}, FIRST_ORDER_10 against the first-order CSV', value == csv_first)
# the series coefficients for any c: order 4 (by the series engine) and orders 10-13, against the series CSV
import sympy as sp
c_sym = sp.Symbol('c', real=True)
series_csv = {(s_, q, int(n)): sp.sympify(v, locals={'c': c_sym}) for s_, q, n, v in read('tools/oldroydb_cylinder_series_coefficients.csv')}
over_pi = lambda q: sp.pi if q in ('L', 'D', 'T') else 1
for nb in ['oldroydb_cylinder_series']:
    for k, src in enumerate(cells[nb]):
        tree = ast.parse(python_only(src))
        for node in tree.body:
            if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'slow_order_4' for t in node.targets):
                value = eval(compile(ast.Expression(node.value), 'slow_order_4', 'eval'), {'dict': dict, 'sp': sp, 'c': c_sym})
                ok = all(sp.simplify(v - series_csv.get((name, q, 4), 0)*over_pi(q)) == 0
                         for name, d in value.items() for q, v in d.items() if q != 'FD')
                check(f'{nb} cell {code_index[nb][k]}, slow_order_4 against the series CSV at order 4', ok)
            if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'recorded_text' for t in node.targets):
                value = ast.literal_eval(node.value)
                pairs = [((name, q, n), sp.sympify(v, locals={'c': c_sym})) for (name, n), d in value.items() for q, v in d.items()]
                ok = all(sp.expand(v - series_csv[key]) == 0 for key, v in pairs) and \
                    all(key in dict(pairs) or series_csv[key] == 0 for key in series_csv if 10 <= key[2] <= 13 and key[1] != 'FD')
                check(f'{nb} cell {code_index[nb][k]}, recorded_text (orders 10-13) against the series CSV',
                      ok, f'{len(pairs)} coefficients')
# the first-order-in-c coefficients to order 8, held and free, against the coefficients CSV
both = {(s_, q, int(n)): Fraction(v) for s_, q, n, v in coefficients}
value, i = literal('oldroydb_cylinder_dilute_checks', 'recorded_series')
pairs = {(name, q, n): Fraction(v) for name, d in value.items() for n, e in d.items() for q, v in e.items()}
ok = all(both[key] == v for key, v in pairs.items()) and \
    all(key in pairs or v == 0 for key, v in both.items() if key[2] <= 8 and key[1] in ('q', 'w', 'L', 'D'))
check(f'oldroydb_cylinder_dilute_checks cell {i}, recorded_series (orders 0-8) against the coefficients CSV', ok, f'{len(pairs)} coefficients')
# numbers carried from one notebook to another, against what the dilute notebook prints (its committed output)
printed = ''.join(''.join(''.join(o.get('text', '')) for o in c.get('outputs', []))
                  for c in json.load(open('notebooks/oldroydb_cylinder_dilute.ipynb'))['cells'] if c['cell_type'] == 'code')
found = re.search(r'the lift at first order in c changes sign at De = ([0-9.]+)', printed).group(1)
for nb in ORATIS:
    value, i = literal(nb, 'SIGN_CHANGE')
    check(f'{nb} cell {i}, SIGN_CHANGE = {value}, against the dilute notebook\'s printed {found}', value == float(found))
# the range of De0 of the experiments recorded in the figure of the result at first order in c, against what the oratis notebook prints
oratis_printed = ''.join(''.join(''.join(o.get('text', '')) for o in c.get('outputs', []))
                         for c in json.load(open('notebooks/oratis_2025_cylinder_incline.ipynb'))['cells'] if c['cell_type'] == 'code')
found = tuple(float(v) for v in re.search(r'not flagged; their De0 from ([0-9.]+) to ([0-9.]+)', oratis_printed).groups())
value = tuple(float(v) for v in re.search(r'^DE0_DATA = \(([0-9.]+), ([0-9.]+)\)', Path('tools/paper_figure_dilute.py').read_text(), re.M).groups())
check(f'tools/paper_figure_dilute.py, DE0_DATA = {value}, against the oratis notebook\'s printed {found}', value == found)
print(f'\n{sum(checks)} of {len(checks)} recorded data sets identical to their CSVs or to the printed output they are taken from')
