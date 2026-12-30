"""The optional BRILL card of RCN2.

Needs freshly compiled RCN36K and RCN2K: set COWAN_BIN to their folder.
The case is Mn II 3d5 4s, 5s and 3d4 4s 5s, Hartree-Slater, relativistic, no
correlation. The third configuration puts 4s and 5s into different columns.
"""

import os
import subprocess
from pathlib import Path

import pytest

IN36 = (
    '200-90 0 0  01.  4.0    5.E-08    1.E-11-2 00190 0 1.0  0.65  0.0 0.00   -6\n'
    '   25    2Mn1+  d54s             3p6  3d5  4s  \n'
    '   25    2Mn1+  d55s             3p6  3d5  5s  \n'
    '%s'
    '   -1\n')
G5INP = list('G5INP'.ljust(80))
for col, text in ((8, '0'), (10, '1'), (11, '0'), (12, ' 0'), (14, '    0.0'),
                  (21, '0'), (51, '9999999999'), (73, '229')):
    G5INP[col - 1:col - 1 + len(text)] = text
G5INP = ''.join(G5INP) + '\n        -1\n'


THIRD = '   25    2Mn1+  d44s5s           3p6  3d4  4s   5s  \n'


def interaction(folder, card, third=THIRD):
    """The Rk of the d54s-d55s card of ING11, in 1000 cm-1."""
    exe = '.exe' if os.name == 'nt' else ''
    bin_dir = Path(os.environ['COWAN_BIN'])
    folder.mkdir()
    (folder / 'IN36').write_text(IN36 % third)
    (folder / 'IN2').write_text(card + G5INP)
    for program in ('RCN36K', 'RCN2K'):
        subprocess.run([str(bin_dir / (program + exe))], cwd=folder,
                       check=True, capture_output=True, timeout=60)
    line = next(l for l in (folder / 'ING11').read_text().splitlines()
                if l.startswith('d54s') and '-d55s' in l)
    return [float(line[20 + 10 * i:29 + 10 * i]) for i in range(2)]


skip = pytest.mark.skipif('COWAN_BIN' not in os.environ,
                          reason='COWAN_BIN does not name a folder of '
                                 'new builds')


@skip
def test_brill_card_balances_the_average(tmp_path):
    plain = interaction(tmp_path / 'plain', '')
    off = interaction(tmp_path / 'off', 'BRILL    0\n')
    on = interaction(tmp_path / 'on', 'BRILL\n')
    assert plain == off
    assert plain[0] == 0
    assert on[1:] == plain[1:]
    # 1/2 (0 2 2; 0 0 0)**2 = 1/10
    assert on[0] == pytest.approx(on[1] / 10, abs=2e-4)


@skip
def test_same_column_is_left_to_rcg(tmp_path):
    """RCG removes the average itself when 4s and 5s share a column."""
    plain = interaction(tmp_path / 'plain', '', '')
    assert interaction(tmp_path / 'on', 'BRILL\n', '') == plain
