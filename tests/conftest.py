"""Fixtures of the tests: the legacy pipeline (milestone M0), the core and the
Python package (M1 and M2)."""

import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault('MPLBACKEND', 'Agg')  # the old plotting scripts must not open windows

import pytest  # noqa: E402

import legacy_commands as L  # noqa: E402

# The Python package, until it is installed (M4).
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))

# The FITS and the HDF5 formats need CFITSIO, HDF5 and h5py. Without them the
# tests of those formats skip -- except in CI, where they are installed
# (MICHI2_REQUIRE_FORMATS is set there) and a skip would hide that they are not.
REQUIRE_FORMATS = os.environ.get('MICHI2_REQUIRE_FORMATS') == '1'


def missing_format(message):
    """A test that cannot run for want of a format of a library: skipped, or
    failed where the formats are required (the CI)."""
    if REQUIRE_FORMATS:
        pytest.fail(message)
    pytest.skip(message)


_WHERE_THE_DATA_ARE = []  # the function that says where the third-party data are, as the package has it


@pytest.fixture(autouse=True)
def no_third_party_data(monkeypatch, tmp_path):
    """What a machine may have as third-party data -- what `michi2 makelib setup` put in `data/third_party/` of the
    checkout -- is not seen by a test, so that what a test does does not depend on the machine; a test that reads
    the data asks for `third_party_data`. Neither does a test see the cache of the runs of RADEX of the machine:
    it has one of its own, of the test alone."""
    from michi2.makelib import _third_party
    if not _WHERE_THE_DATA_ARE:
        _WHERE_THE_DATA_ARE.append(_third_party.third_party_root)
    monkeypatch.delenv('MICHI2_THIRD_PARTY', raising=False)
    monkeypatch.setenv('MICHI2_CACHE', str(tmp_path / 'cache'))
    monkeypatch.setattr(_third_party, 'third_party_root', lambda: None)


@pytest.fixture
def third_party_data(no_third_party_data, monkeypatch):
    """The third-party data of this machine, where `michi2 makelib setup` put them: None when there are none."""
    from michi2.makelib import _third_party
    monkeypatch.setattr(_third_party, 'third_party_root', _WHERE_THE_DATA_ARE[0])
    return _WHERE_THE_DATA_ARE[0]()


@pytest.fixture(scope='session')
def core_build():
    """Configure and build the core once per session, in Release mode."""
    build = L.REPO / 'build'
    jobs = str(min(8, os.cpu_count() or 2))
    L.run(['cmake', '-S', L.REPO, '-B', build, '-DCMAKE_BUILD_TYPE=Release'], L.REPO)
    L.run(['cmake', '--build', build, '--parallel', jobs], L.REPO, timeout=1800)
    return build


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
