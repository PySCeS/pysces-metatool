"""
MetaTool binaries for elementary mode analysis in PySCeS.

METATOOL is a C program developed from 1998 to 2000 by Thomas Pfeiffer
(Berlin) in cooperation with Stefan Schuster and Ferdinand Moldenhauer
(Berlin) and Juan Carlos Nuno (Madrid).

This package installs two standalone programs, ``meta43_int`` and
``meta43_double``, which PySCeS runs to calculate elementary modes
(``mod.doEModes()``). Use :func:`get_binary_path` to locate them.
"""

import os
import sys
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version('pysces-metatool')
except PackageNotFoundError:  # running from a source tree
    __version__ = 'unknown'

__all__ = ['get_binary_path']

_BINARIES = {'int': 'meta43_int', 'double': 'meta43_double'}


def get_binary_path(kind='double'):
    """
    Return the absolute path of an installed MetaTool binary.

    Parameters
    ----------
    kind : {'double', 'int'}
        ``'double'`` for meta43_double (floating-point stoichiometry) or
        ``'int'`` for meta43_int (integer stoichiometry).

    Raises
    ------
    ValueError
        If `kind` is not ``'double'`` or ``'int'``.
    FileNotFoundError
        If the binary is not installed next to this module.
    """
    try:
        name = _BINARIES[kind]
    except KeyError:
        raise ValueError(
            f"kind must be one of {sorted(_BINARIES)}, not {kind!r}"
        ) from None
    if sys.platform == 'win32':
        name += '.exe'
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), name)
    if not os.path.isfile(path):
        raise FileNotFoundError(f'MetaTool binary not found: {path}')
    return path
