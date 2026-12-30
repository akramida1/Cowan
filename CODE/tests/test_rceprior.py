"""The PRIOR card block of `FOR/RCE20KD.F`, on the uranium example WORK/U90.

The deck, the build of RCE and TAPE2E are those of test_relgroups.py.  What
is asserted follows from the definition of the prior and not from a run: a
very wide prior is no prior, a very narrow one fixes the parameter, and
parameters with a common relative error and no error of their own keep their
ratio.
"""

import os
import re
import subprocess

import pytest

from test_relgroups import SET2, avdevs, deck, rce, run, tape2e  # noqa: F401

#: number, name and fitted value of three parameters of set 1
EAV_2P2 = (3, 'EAV 2p2')
F2 = (4, 'F2(33)')
ZETA = (6, 'ZETA 3')


def prior(cards, header='', shared=()):
    lines = [' PRIOR' + header]
    for (number, name), value, sigma, letter in cards:
        lines.append('%5d %-10s%14.6f%14.6f %s' % (number, name, value,
                                                   sigma, letter))
    lines += [' SHARED %s       %14.6f' % (a, b) for a, b in shared]
    lines.append('')
    text = deck().split(b'\r\n')
    return b'\r\n'.join(text[:SET2 - 1] + [x.encode() for x in lines]
                        + text[SET2 - 1:])


def fitted(got):
    """The parameters of set 1 in RCEOUT."""
    section = got.rceout.decode().split('PARAMETER FLAG')[1]
    out = {}
    for line in section.splitlines()[1:12]:
        out[line[:10].strip()] = float(line[15:29])
    return out


def test_a_wide_prior_changes_nothing(rce, tape2e, tmp_path):
    plain = run(rce, tape2e, tmp_path / 'plain', deck())
    wide = run(rce, tape2e, tmp_path / 'wide',
               prior([(F2, 5000., 1e6, ''), (ZETA, 9000., 1e7, '')]))
    assert avdevs(wide.oute)[0][-1] == pytest.approx(191.931, abs=0.01)
    # a set without the block is not touched by the block of another set
    assert avdevs(wide.oute)[1] == avdevs(plain.oute)[1]
    for name, value in fitted(plain).items():
        assert fitted(wide)[name] == pytest.approx(value, rel=1e-3, abs=0.5)


def test_a_narrow_prior_fixes_the_parameter(rce, tape2e, tmp_path):
    got = run(rce, tape2e, tmp_path / 'narrow',
              prior([(F2, 1700., .01, '')]))
    assert fitted(got)['F2(33)'] == pytest.approx(1700., abs=0.05)
    assert avdevs(got.oute)[0][-1] > 191.931


def test_a_narrow_prior_uses_no_degree_of_freedom(rce, tape2e, tmp_path):
    def count(sigma):
        got = run(rce, tape2e, tmp_path / ('s%g' % sigma),
                  prior([(F2, 1700., sigma, '')]))
        return float(re.findall(
            r'EFFECTIVE NUMBER OF PARAMETERS= *([\d.]+)', got.oute)[-1])
    assert count(1e6) - count(.01) == pytest.approx(1., abs=0.05)


def test_a_shared_error_keeps_the_ratio(rce, tape2e, tmp_path):
    got = run(rce, tape2e, tmp_path / 'shared',
              prior([(F2, 1700., .01, 'A'), (ZETA, 24000., .1, 'A')],
                    shared=[('A', .5)]))
    par = fitted(got)
    assert par['ZETA 3'] != pytest.approx(24000., rel=.01)
    assert par['F2(33)'] / par['ZETA 3'] == pytest.approx(1700. / 24000.,
                                                          rel=1e-3)


def test_the_block_is_written_back(rce, tape2e, tmp_path):
    text = prior([(F2, 1700., 50., 'A')], '%14.3f%14.1f' % (150., 4.),
                 [('A', .1)])
    first = run(rce, tape2e, tmp_path / 'one', text)
    lines = first.rceout.decode().splitlines()
    at = lines.index(' PRIOR    150.000000      4.000000')
    assert lines[at + 1].rstrip() == ('    4 F2(33)       1700.000000'
                                      '     50.000000 A')
    assert lines[at + 2].split() == ['SHARED', 'A', '0.100000']
    second = run(rce, tape2e, tmp_path / 'two', first.rceout)
    assert avdevs(second.oute)[0][-1] == pytest.approx(
        avdevs(first.oute)[0][-1], abs=0.05)


@pytest.mark.parametrize('card', [((4, 'F2(11)'), 1700., 50., ''),
                                  ((99, 'F2(33)'), 1700., 50., ''),
                                  (F2, 1700., 0., '')])
def test_a_wrong_card_stops(rce, tape2e, tmp_path, card):
    got = run(rce, tape2e, tmp_path / 'bad', prior([card]))
    assert 'BAD PRIOR CARD' in got.message


def test_rcf_writes_the_block(rce, tape2e, tmp_path):
    """`rcf prior` on the deck of U90, whose parameters are taken for HF."""
    rcf = os.path.join(os.environ.get('COWAN_BIN', ''), 'RCF')
    if 'COWAN_BIN' not in os.environ:
        pytest.skip('COWAN_BIN does not name a folder of new builds')
    (tmp_path / 'RCEINP').write_bytes(deck())
    (tmp_path / 'ING11').write_bytes((tape2e.parent / 'ING11').read_bytes())
    (tmp_path / 'RCFIN').write_text('PRIOR 0.5 0.1 F2(pp=)\n')
    subprocess.run([rcf, 'prior'], cwd=tmp_path, check=True)
    text = (tmp_path / 'RCEINP.P').read_text()
    assert text.count(' PRIOR ') == 2                    # both parities
    line = next(x for x in text.splitlines() if x[6:16] == 'F2(33)    ')
    assert float(line[16:30]) == pytest.approx(1591.62 / 2)
    assert float(line[30:44]) == pytest.approx(1591.62 / 20, rel=1e-4)
    # RCE reads what RCF wrote
    got = run(rce, tape2e, tmp_path / 'fit',
              (tmp_path / 'RCEINP.P').read_bytes())
    assert 'EFFECTIVE NUMBER OF PARAMETERS' in got.oute
    assert avdevs(got.oute)[0]
