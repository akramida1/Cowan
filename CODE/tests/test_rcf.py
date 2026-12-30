"""RCF, and its operators in RCG and RCE.

Needs freshly compiled RCN36K, RCN2K, rcg11kd, RCE20KD and RCF: set COWAN_BIN
to their folder.
The case is Ti III 3d 4p and Ti II 3d2 4p.
"""

import os
import re
import subprocess
from pathlib import Path

import pytest

BIN = Path(os.environ.get('COWAN_BIN', '.'))
EXE = '.exe' if os.name == 'nt' else ''
PROGRAMS = ('RCN36K', 'RCN2K', 'rcg11kd', 'RCE20KD', 'RCF')
pytestmark = pytest.mark.skipif(
    'COWAN_BIN' not in os.environ
    or not all((BIN / (p + EXE)).exists() for p in PROGRAMS),
    reason='COWAN_BIN does not name a folder of new builds')

CARD = '200-90 0 0  01.  4.0    5.E-08    1.E-11-2 00190 0 1.0  0.65  0.0 0.00   -6\n'
G5INP = list('G5INP'.ljust(80))
for col, text in ((10, '1'), (11, '0'), (12, ' 0'), (14, '    0.0'),
                  (21, '2'), (51, '9999999999'), (73, '229')):
    G5INP[col - 1:col - 1 + len(text)] = text
G5INP = ''.join(G5INP) + '\n        -1\n'


def run(folder, program, *args):
    r = subprocess.run([str(BIN / (program + EXE)), *args], cwd=folder,
                       capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stdout[-500:] + r.stderr[-500:]


def structure(folder, configs, decks):
    folder.mkdir()
    (folder / 'COWAN.CFG').write_text(str(decks) + os.sep + '\n')
    (folder / 'IN36').write_text(CARD + configs + '   -1\n')
    (folder / 'IN2').write_text(G5INP)
    for program in ('RCN36K', 'RCN2K', 'rcg11kd'):
        run(folder, program)
    run(folder, 'RCF', 'all', str(BIN / ('rcg11kd' + EXE)))


def effects(folder):
    """{configuration: (rms of W3, rms of WX)} of RCFOUT, in cm-1."""
    return {m[1]: (float(m[2]), float(m[3])) for m in re.finditer(
        r'(\S+) +RMS EFFECT OF W3, WX \(CM-1\) +(\S+) +(\S+)',
        (folder / 'RCFOUT').read_text())}


def rcg_levels(folder):
    """{J: energies} of the eigenvalue print of OUTG11."""
    out, j = {}, None
    for line in (folder / 'OUTG11').read_text().splitlines():
        m = re.match(r'[01]? *EIGENVALUES +\(J= *([\d.]+)\)', line)
        if m:
            j = float(m[1])
            out[j] = []
        elif j is not None and line.strip():
            if not re.fullmatch(r'[\s\d.-]+', line):
                j = None
            else:
                out[j] += [float(x) for x in line.split()]
    return out


def with_operators(folder, card='      21'):
    deck = (folder / 'ING11').read_text().split('\n', 1)
    head = deck[0].ljust(92)
    (folder / 'ING11').write_text(head[:84] + card + head[92:] + '\n' + deck[1])
    run(folder, 'rcg11kd')
    return rcg_levels(folder)


def test_two_electrons_need_no_new_operator(tmp_path, cowan_code):
    """F, G and the illegal-k parameters describe any two-electron operator."""
    structure(tmp_path / 'a', '   22    3Ti2+  3d4p       3p6  3d1  4p1\n',
              cowan_code)
    w3, wx = effects(tmp_path / 'a')['3d4p']
    assert w3 < 0.1 and wx < 0.1


def test_operators_in_rcg_and_rce(tmp_path, cowan_code):
    folder = tmp_path / 'b'
    structure(folder, '   22    2Ti1+  d24p       3p6  3d2  4p1\n'
                      '   22    2Ti1+  d25p       3p6  3d2  5p1\n'
                      '   22    2Ti1+  d14s4p     3p6  3d1  4s1  4p1\n',
              cowan_code)
    w3, wx = effects(folder)['d24p']
    assert w3 < 0.1 < 10 < wx < 1000
    plain = rcg_levels(folder)
    ingw = (folder / 'INGW').read_text()
    # factors of zero change nothing
    (folder / 'INGW').write_text(re.sub(r'1\.0000', '0.0000', ingw))
    assert with_operators(folder) == plain
    (folder / 'INGW').write_text(ingw)
    levels = with_operators(folder)
    assert levels.keys() == plain.keys()
    # the operators move levels but not their sum: they contain no Eav
    total = {n: sum((2 * j + 1) * sum(e) for j, e in x.items())
             for n, x in (('plain', plain), ('new', levels))}
    assert total['new'] == pytest.approx(total['plain'], abs=0.1)
    assert max(abs(a - b) for j in plain
               for a, b in zip(plain[j], levels[j])) > 0.03
    # RCE finds the same levels
    for name in ('TAPE2E', 'OUTGINE'):
        (folder / name).write_bytes((folder / (name + '.W')).read_bytes())
    run(folder, 'RCE20KD')
    rce = {}
    for line in (folder / 'LEVELS1').read_text().splitlines():
        m = re.match(r' *(\S+?)\*? +(-?[\d.]+) .*?J= *([\d.]+)', line)
        if m:                            # the file lists every level twice
            rce.setdefault(float(m[3]), set()).add(float(m[2]))
    assert rce.keys() == levels.keys()
    for j in levels:
        assert sorted(rce[j]) == pytest.approx(sorted(levels[j]), abs=0.002)
    # all levels taken as known, those of one term 60 cm-1 too high
    out, target = [], {}
    for line in (folder / 'RCEOUT').read_text().splitlines():
        m = re.match(r'( *-?\d+\.\d+)\*( *-?\d+\.\d+) +(\d+)(/2)? *-?\d+ '
                     r'(\S+) +(\(\S+\) \w+)', line)
        if m:
            e = float(m[2]) + 0.06 * (m[5] == 'd24p' and m[6] == '(3F) 4G')
            target.setdefault(int(m[3]) / (2 if m[4] else 1), []).append(e)
            line = '%*.6f ' % (len(m[1]), e) + line[len(m[1]) + 1:]
        out.append(line)
    assert target.keys() == levels.keys()
    (folder / 'RCEOUT').write_text('\n'.join(out) + '\n')
    (folder / 'RCFIN').write_text('TUNE 200 2 600\n')
    run(folder, 'RCF', 'tune')
    run(folder, 'rcg11kd')
    tuned = rcg_levels(folder)
    moved = []
    for j in levels:
        assert sorted(tuned[j]) == pytest.approx(sorted(target[j]), abs=0.01)
        moved += [abs(a - b) for a, b in zip(sorted(target[j]),
                                             sorted(levels[j]))]
    assert max(moved) > 0.04
