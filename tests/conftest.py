"""Fixtures for the regression tests of the legacy pipeline (milestone M0)."""

import os
import subprocess

os.environ.setdefault('MPLBACKEND', 'Agg')  # the old plotting scripts must not open windows

import pytest  # noqa: E402

import legacy_commands as L  # noqa: E402


@pytest.fixture(scope='session')
def v05():
    """The michi2_v05 binary, when it can run on this machine."""
    binary = L.v05_binary()
    if binary is None:
        pytest.skip('no michi2_v05 binary for this platform')
    try:
        subprocess.run([str(binary)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    except (OSError, subprocess.SubprocessError) as error:
        pytest.skip('michi2_v05 does not run here: %s' % error)
    return binary


@pytest.fixture
def lvg_dir(tmp_path):
    """A scratch copy of the LVG demo, with the library unzipped."""
    run = tmp_path / 'lvg'
    L.prepare_lvg_dir(run)
    return run


@pytest.fixture
def sed_dir(tmp_path):
    """A scratch directory with the inputs of the 2019 Arp220 run and the libraries."""
    if not L.sed_libs_available():
        pytest.skip('the libraries of the Arp220 demo are not in this checkout')
    run = tmp_path / 'sed'
    L.prepare_sed_dir(run)
    return run
