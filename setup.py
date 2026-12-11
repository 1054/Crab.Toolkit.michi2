"""The build of michi2: the C++ core is compiled by CMake and put next to the
Python modules (`michi2/_core_bin/michi2-core`). Needs CMake and a C++
compiler; CFITSIO and HDF5 are found by CMake when they are there."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext

ROOT = Path(__file__).resolve().parent
BINARY = 'michi2-core' + ('.exe' if os.name == 'nt' else '')


class BuildTheCore(build_ext):
    """Configure and build with CMake, in the `build/` directory the tests
    use too, and copy the executable into the package."""

    def run(self):
        build = ROOT / 'build'
        jobs = str(min(8, os.cpu_count() or 2))
        for command in (['cmake', '-S', str(ROOT), '-B', str(build), '-DCMAKE_BUILD_TYPE=Release'],
                        ['cmake', '--build', str(build), '--parallel', jobs]):
            print('+ ' + ' '.join(command), flush=True)
            subprocess.check_call(command, cwd=str(ROOT))
        made = build / BINARY
        if not made.is_file():
            sys.exit('CMake did not make %s' % made)
        target = Path(self.build_lib) / 'michi2' / '_core_bin' / BINARY
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(made, target)


setup(
    ext_modules=[Extension('michi2._core', sources=[])],  # only to have build_ext run
    cmdclass={'build_ext': BuildTheCore},
)
