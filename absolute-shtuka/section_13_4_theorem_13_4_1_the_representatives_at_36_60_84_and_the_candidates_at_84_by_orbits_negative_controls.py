"""Negative controls for section_13_4_theorem_13_4_1_the_representatives_at_36_60_84_and_the_candidates_at_84_by_orbits.py: three
one-line changes to that program, each of which must make the tests it bears on print False and the last line print
ALL HOLD: False (26 December 2026).

(a) the shift read at 5^h r in place of 3^h r: the law for A must fail;
(b) a transposition of two adjacent places, which is not a symmetry of the hexagon, added to the group: the laws for A,
    for the candidates and for the closing pairs must fail;
(c) the split {1, 2, 3}, {4, 5, 6} in place of the squares {1, 2, 4} and the non-squares {3, 5, 6} modulo 7: the
    closing pairs must fail to be all among the candidates.
Each change is applied to the text of the program, after a check that the old text occurs exactly once; the changed
text runs with the same interpreter in a temporary folder, and every line of its output that carries True or False is
printed. The program itself is read, not modified.
"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PROG = os.path.join(HERE, 'section_13_4_theorem_13_4_1_the_representatives_at_36_60_84_and_the_candidates_at_84_by_orbits.py')
SRC = open(PROG).read()
CHANGES = [
    ('a', 'SHIFT_BASE = 3', 'SHIFT_BASE = 5', ['read at ']),
    ('b', 'for idx in dihedral()]', 'for idx in list(dihedral()) + [[1, 0, 2, 3, 4, 5]]]',
     ['read at ', 'four candidates at j onto', 'closing pairs at j onto']),
    ('c', 'SQ, NSQ = (1, 2, 4), (3, 5, 6)', 'SQ, NSQ = (1, 2, 3), (4, 5, 6)', ['is one of the four candidates']),
]
ok = True
for name, old, new, must_fail in CHANGES:
    once = SRC.count(old) == 1
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'changed.py')
        with open(path, 'w') as f:
            f.write(SRC.replace(old, new))
        run = subprocess.run([sys.executable, path], capture_output=True, text=True)
    lines = [l for l in run.stdout.splitlines() if 'True' in l or 'False' in l]
    failed = all(any(p in l and 'False' in l for l in lines) for p in must_fail)
    whole = any(l.strip() == 'ALL HOLD: False' for l in lines)
    ok &= once and run.returncode == 0 and failed and whole
    print(f'control ({name}): "{old}" -> "{new}" (old text occurs once: {once}; exit {run.returncode})')
    for l in lines:
        print('   ' + l)
    print(f'   the tests it bears on print False: {failed}; ALL HOLD: False printed: {whole}')
print('ALL CONTROLS FAIL AS THEY MUST:', ok)
