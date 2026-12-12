"""What every recipe of the package makes, by the digest of the data rows of its library
(tests/baseline/makelib_digests.json, made by tests/baseline/make_makelib_digests.py): a change in how a library
is made shows here, whatever made it -- the recipe, a reader, the law of attenuation, the assembly, the writing.

The tests are slow and need the third-party data (`michi2 makelib setup`, where the recipes read them by default),
or the models by $MICHI2_SED_MODELS and RADEX by $MICHI2_RADEX; without them they are skipped. The digests of the
line ladders are those of one build of RADEX: with another the weakest lines differ in their last digits (user
guide, section 9), and the test is skipped.
"""

import hashlib
import json
import os
from pathlib import Path

import pytest

from michi2 import makelib
from michi2.makelib import _lvg, _radex
from michi2.makelib._expression import RecipeError

KEPT = Path(__file__).parent / 'baseline' / 'makelib_digests.json'
RECIPES = Path(makelib.__file__).parent / 'recipes'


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


def names(kind):
    return sorted(name for name, _, _, what in makelib.recipes() if what == kind)


@pytest.mark.slow
def test_every_recipe_of_seds_makes_the_rows_it_made(tmp_path, third_party_data):
    kept = json.loads(KEPT.read_text())
    assert sorted(kept['sed']) == names('sed')
    models = os.environ.get('MICHI2_SED_MODELS')
    if models is None and (third_party_data is None or not (third_party_data / 'bc03').is_dir()):
        pytest.skip('no models to read: MICHI2_SED_MODELS is the directory of the models, or `michi2 makelib setup` puts them '
                    'where the recipes read them (the user guide, making a library of SEDs)')
    for name, files in kept['sed'].items():
        assert made(makelib.load(RECIPES / 'sed' / (name + '.yaml'))[0], tmp_path / name, models=models) == files, name


@pytest.mark.slow
def test_every_recipe_of_line_ladders_makes_the_rows_it_made(tmp_path, third_party_data):
    kept = json.loads(KEPT.read_text())['lvg']
    assert sorted(name for name in kept if name != 'radex') == names('lvg')
    try:
        executable, _ = _lvg.radex_to_run(makelib.load(RECIPES / 'lvg' / (names('lvg')[0] + '.yaml'))[0])
    except RecipeError:
        pytest.skip('no RADEX to run: MICHI2_RADEX is its executable, MICHI2_RADEX_DATA the directory of its molecular data, '
                    'or `michi2 makelib setup` puts both in the third-party data')
    if _radex.sha256(executable) != kept['radex']:
        pytest.skip('%s is not the build of RADEX that made the digests: the weakest lines differ in their last digits (user guide, section 9)'
                    % executable)
    for name in names('lvg'):
        assert made(makelib.load(RECIPES / 'lvg' / (name + '.yaml'))[0], tmp_path / name) == kept[name], name
