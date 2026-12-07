"""Calculate elementary modes through PySCeS, which runs the installed binaries."""

import contextlib
import io
import os

import pytest

import pysces_metatool

# Skip this module when PySCeS is not installed: CI tests the wheels
# without it, as pysces>=1.3.0dev0 is not on PyPI yet.
pysces = pytest.importorskip('pysces')
METATOOLlink = pytest.importorskip('pysces.PyscesLink').METATOOLlink

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
MODELS = ['branch1', 'moiety1', 'branch1_irrev']


def quietly(func, *args):
    with contextlib.redirect_stdout(io.StringIO()) as out:
        result = func(*args)
    return result, out.getvalue()


def load(model, tmp_path):
    """
    Load a PySCeS test model, with its output directory in `tmp_path`.

    'branch1_irrev' is pysces_test_branch1 with R0 made irreversible: all
    reactions in the PySCeS test models are reversible. MetaTool ignores the
    rate equation, which stays reversible.
    """
    psc_dir = os.path.join(pysces.install_dir, 'pscmodels')
    if model == 'branch1_irrev':
        with open(os.path.join(psc_dir, 'pysces_test_branch1.psc')) as fh:
            text = fh.read()
        assert text.count('x0 = s1') == 1
        (tmp_path / 'branch1_irrev.psc').write_text(text.replace('x0 = s1', 'x0 > s1'))
        mod, _ = quietly(pysces.model, 'branch1_irrev.psc', str(tmp_path))
    else:
        mod, _ = quietly(pysces.model, f'pysces_test_{model}', psc_dir)
    output_dir = tmp_path / 'output'
    output_dir.mkdir()
    mod.ModelOutput = str(output_dir)
    return mod


def expected(model, kind):
    with open(os.path.join(DATA, f'{model}_{kind}.emodes.txt')) as fh:
        return fh.read()


@pytest.mark.parametrize('model', MODELS)
def test_link_finds_packaged_binaries(model, tmp_path):
    link, out = quietly(METATOOLlink, load(model, tmp_path))
    assert link.__metatool_path__ == os.path.dirname(pysces_metatool.__file__)
    assert link.__emode_exe_int__ == pysces_metatool.get_binary_path('int')
    assert link.__emode_exe_dbl__ == pysces_metatool.get_binary_path('double')
    assert 'Using METATOOL dbl' in out


@pytest.mark.parametrize('kind', ['int', 'dbl'])
@pytest.mark.parametrize('model', MODELS)
def test_elementary_modes(model, kind, tmp_path):
    mod = load(model, tmp_path)
    link, _ = quietly(METATOOLlink, mod)
    link.__emode_intmode__ = kind == 'int'
    quietly(link.doEModes)
    assert link.EModes == expected(model, kind)
    # doEModes removes its input and output files
    assert os.listdir(mod.ModelOutput) == []


@pytest.mark.parametrize('kind', ['int', 'dbl'])
def test_irreversible_reaction(kind, tmp_path):
    # The two modes through the irreversible R0 become irreversible; the
    # mode that bypasses R0 stays reversible. MetaTool renumbers the modes
    # (the reversible one comes first), so match them by their reactions.
    link, _ = quietly(METATOOLlink, load('branch1_irrev', tmp_path))
    link.__emode_intmode__ = kind == 'int'
    quietly(link.doEModes)
    lines = [line.strip() for line in link.EModes.splitlines() if line.strip()]
    modes = {
        frozenset(lines[i - 1].split()): line
        for i, line in enumerate(lines)
        if line in ('reversible', 'irreversible')
    }
    assert modes == {
        frozenset(['R0', 'R1', 'R2', 'R4']): 'irreversible',
        frozenset(['R0', 'R1', 'R3', 'R5']): 'irreversible',
        frozenset(['-R2', 'R3', '-R4', 'R5']): 'reversible',
    }
