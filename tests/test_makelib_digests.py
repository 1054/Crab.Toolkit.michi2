"""What every preset of the package makes, by the digest of the data rows of its library
(tests/baseline/makelib_digests.json, made by tests/baseline/make_makelib_digests.py): a change in how a library
is made shows here, whatever made it -- the preset, a parameter, a reader, the law of attenuation, the assembly.

The tests are slow and need the third-party data (`michi2 makelib setup`, where the presets read them by default),
or the models by $MICHI2_SED_MODELS and RADEX by $MICHI2_RADEX; without them they are skipped. The digests of the
line ladders are those of one build of RADEX: with another the weakest lines differ in their last digits (user
guide, section 9), and the test is skipped. Those whose grid is minutes of RADEX are digested on a slice of it
(SLICES in make_makelib_digests.py).
"""

import hashlib
import importlib.util
import json
import os
from pathlib import Path

import pytest

from michi2 import makelib
from michi2.makelib import _lvg, _radex, _third_party
from michi2.makelib._expression import RecipeError

KEPT = Path(__file__).parent / 'baseline' / 'makelib_digests.json'
_spec = importlib.util.spec_from_file_location('make_makelib_digests', KEPT.with_name('make_makelib_digests.py'))
_maker = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_maker)
SLICES = _maker.SLICES  # the presets of line ladders digested on a slice of their grid, and what --set makes the slice


def digest(path):
    """(the number of the data rows of an ASCII library, the SHA-256 of them)."""
    hasher, rows = hashlib.sha256(), 0
    with open(path, 'rb') as stream:
        for line in stream:
            if not line.startswith(b'#'):
                hasher.update(line)
                rows += 1
    return {'rows': rows, 'sha256': hasher.hexdigest()}


def made(recipe, where, **given):
    """{the name of a library: its digest}: the ASCII libraries the recipe makes in `where`."""
    recipe.formats = ['ascii']
    return {Path(file).name: digest(file) for file in makelib.make(recipe, where, **given)['files'] if Path(file).suffix in ('.SED', '.lvg')}


def keys(kind_of_library):
    """The presets of the libraries that are not line ladders, or those that are: '<kind>/<preset>'."""
    return sorted('%s/%s' % (kind, preset) for kind, preset, _, _ in makelib.presets() if (kind == 'lvg') == kind_of_library)


@pytest.mark.slow
def test_every_preset_of_templates_makes_the_rows_it_made(tmp_path, third_party_data):
    kept = json.loads(KEPT.read_text())['libraries']
    assert sorted(name for name in kept if not name.startswith('lvg/')) == keys(False)
    models = os.environ.get('MICHI2_SED_MODELS')
    if models is not None and not Path(models).is_dir():
        pytest.skip('no models to read at %s: MICHI2_SED_MODELS names a directory that is not there' % models)
    data = models is not None or (third_party_data is not None and (third_party_data / 'bc03').is_dir())
    for name, files in sorted(kept.items()):
        if not name.startswith('lvg/'):
            kind, preset = name.split('/')
            if makelib.kind(kind).groups and not data:  # a kind that reads the third-party data: without it its test is skipped
                continue
            assert made(makelib.prepare(kind, preset)[0], tmp_path / name.replace('/', '_'), models=models) == files, name


@pytest.mark.slow
def test_every_preset_of_line_ladders_makes_the_rows_it_made(tmp_path, third_party_data):
    kept = json.loads(KEPT.read_text())
    assert sorted(name for name in kept['libraries'] if name.startswith('lvg/')) == keys(True)
    try:
        executable, _ = _lvg.radex_to_run(makelib.prepare('lvg')[0])
    except RecipeError:
        pytest.skip('no RADEX to run: MICHI2_RADEX is its executable, MICHI2_RADEX_DATA the directory of its molecular data, '
                    'or `michi2 makelib setup` puts both in the third-party data')
    if _radex.sha256(executable) != kept['radex']:
        pytest.skip('%s is not the build of RADEX that made the digests: the weakest lines differ in their last digits (user guide, section 9)'
                    % executable)
    for name, files in kept['libraries'].items():
        if name.startswith('lvg/'):
            kind, preset = name.split('/')
            recipe = makelib.prepare(kind, preset, sets=SLICES.get(name, ()))[0]
            if recipe.geometry != 'lvg':
                sphere = _third_party.radex_executable(geometry=recipe.geometry)
                if sphere is None or _radex.sha256(sphere) != kept.get('radex_uniform_sphere'):
                    pytest.skip('%s is not the build of the RADEX of the uniform sphere that made the digests' % sphere)
            assert made(recipe, tmp_path / name.replace('/', '_')) == files, name
