"""The optional BRILL card of RCN2.

Needs freshly compiled RCN36K and RCN2K: set COWAN_BIN to their folder.
The case is Mn II 3d5 4p, 5p, Hartree-Slater, relativistic, no correlation.
"""

import os
import subprocess
from pathlib import Path

import pytest

IN36 = (
    '200-90 0 0  01.  4.0    5.E-08    1.E-11-2 00190 0 1.0  0.65  0.0 0.00   -6\n'
    '   25    2Mn1+  d54p             3p6  3d5  4p  \n'
    '   25    2Mn1+  d55p             3p6  3d5  5p  \n'
    '   -1\n')
G5INP = list('G5INP'.ljust(80))
for col, text in ((8, '0'), (10, '1'), (11, '0'), (12, ' 0'), (14, '    0.0'),
                  (21, '0'), (51, '9999999999'), (73, '229')):
    G5INP[col - 1:col - 1 + len(text)] = text
G5INP = ''.join(G5INP) + '\n        -1\n'


def interaction(folder, card):
    """The Rk of the d54p-d55p card of ING11, in 1000 cm-1."""
    exe = '.exe' if os.name == 'nt' else ''
    bin_dir = Path(os.environ['COWAN_BIN'])
    folder.mkdir()
    (folder / 'IN36').write_text(IN36)
    (folder / 'IN2').write_text(card + G5INP)
    for program in ('RCN36K', 'RCN2K'):
        subprocess.run([str(bin_dir / (program + exe))], cwd=folder,
                       check=True, capture_output=True, timeout=60)
    line = next(l for l in (folder / 'ING11').read_text().splitlines()
                if l.startswith('d54p') and '-d55p' in l)
    return [float(line[20 + 10 * i:29 + 10 * i]) for i in range(4)]


@pytest.mark.skipif('COWAN_BIN' not in os.environ,
                    reason='COWAN_BIN does not name a folder of new builds')
def test_brill_card_balances_the_average(tmp_path):
    plain = interaction(tmp_path / 'plain', '')
    off = interaction(tmp_path / 'off', 'BRILL    0\n')
    on = interaction(tmp_path / 'on', 'BRILL\n')
    assert plain == off
    assert plain[0] == 0
    assert on[1:] == plain[1:]
    # 1/2 (1 1 2; 0 0 0)**2 = 1/15 and 1/2 (1 3 2; 0 0 0)**2 = 3/70
    assert on[0] == pytest.approx(on[2] / 15 + on[3] * 3 / 70, abs=2e-4)
    assert on[0] == pytest.approx(0.3108, rel=0.01)   # Kurucz's Mn II value
