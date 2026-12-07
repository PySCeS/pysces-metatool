"""Run the installed MetaTool binaries directly on reference inputs."""

import os
import subprocess

import pytest

import pysces_metatool
from pysces_metatool import get_binary_path

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
KINDS = {'int': 'int', 'dbl': 'double'}
MODELS = ['branch1', 'moiety1', 'branch1_irrev']


def run(kind, infile, outfile, cwd, tmpdir):
    """Run meta43_<kind> with stdin closed, so an error prompt cannot block."""
    env = dict(os.environ, TMPDIR=str(tmpdir), TMP=str(tmpdir), TEMP=str(tmpdir))
    return subprocess.run(
        [get_binary_path(KINDS[kind]), str(infile), str(outfile)],
        check=False,
        cwd=cwd,
        env=env,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        timeout=60,
    )


def results(path):
    """The output from the first result section on: the header lines name paths."""
    with open(path) as fh:
        text = fh.read()
    start = text.find('INTERNAL METABOLITES:')
    assert start != -1, f'no results in {path}:\n{text}'
    return text[start:]


@pytest.fixture
def dirs(tmp_path):
    cwd = tmp_path / 'cwd'
    tmp = tmp_path / 'tmp'
    cwd.mkdir()
    tmp.mkdir()
    return cwd, tmp


@pytest.mark.parametrize('kind', ['int', 'double'])
def test_get_binary_path(kind):
    path = get_binary_path(kind)
    assert os.path.isabs(path)
    assert os.path.dirname(path) == os.path.dirname(pysces_metatool.__file__)
    assert os.path.isfile(path)
    assert os.access(path, os.X_OK)


def test_get_binary_path_default_is_double():
    assert get_binary_path() == get_binary_path('double')


@pytest.mark.parametrize('kind', ['dbl', 'meta43_int', '', None])
def test_get_binary_path_rejects_unknown_kind(kind):
    with pytest.raises(ValueError):
        get_binary_path(kind)


@pytest.mark.parametrize('kind', KINDS)
@pytest.mark.parametrize('model', MODELS)
def test_reference_output(model, kind, dirs):
    cwd, tmp = dirs
    out = cwd / 'result.out'
    proc = run(kind, os.path.join(DATA, model + '.in'), out, cwd, tmp)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert results(out) == results(os.path.join(DATA, f'{model}_{kind}.out'))
    # temporary files are removed, and none are written to the cwd
    assert sorted(os.listdir(cwd)) == ['result.out']
    assert os.listdir(tmp) == []


@pytest.mark.parametrize('kind', KINDS)
def test_comments_are_ignored(kind, dirs):
    cwd, tmp = dirs
    out = cwd / 'result.out'
    proc = run(kind, os.path.join(DATA, 'comments.in'), out, cwd, tmp)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert results(out) == results(os.path.join(DATA, f'branch1_{kind}.out'))
    assert os.listdir(tmp) == []


@pytest.mark.parametrize('kind', KINDS)
def test_missing_cat_section_fails(kind, dirs):
    # Before 0.8.0 this waited forever for the ENTER key.
    cwd, tmp = dirs
    proc = run(kind, os.path.join(DATA, 'nocat.in'), cwd / 'result.out', cwd, tmp)
    assert proc.returncode == 1
    assert '"-CAT" not found' in proc.stdout
    assert os.listdir(tmp) == []
