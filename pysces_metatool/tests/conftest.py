import os

import pytest

import pysces_metatool

# The binaries exist only in an installed pysces_metatool. Running pytest
# inside the source tree imports the sources instead, and every test fails.
try:
    for _kind in ('int', 'double'):
        pysces_metatool.get_binary_path(_kind)
except FileNotFoundError as err:
    pytest.exit(
        f'{err}\npysces_metatool was imported from '
        f'{os.path.dirname(pysces_metatool.__file__)}, which is not an '
        'installed copy.\nInstall pysces-metatool and run the tests outside '
        'the source tree:\n  pytest --pyargs pysces_metatool',
        returncode=pytest.ExitCode.USAGE_ERROR,
    )
