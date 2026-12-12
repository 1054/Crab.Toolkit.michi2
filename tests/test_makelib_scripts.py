"""The scripts with which the libraries of michi2 v05 were made, kept in makelib/ (M5, step 3): only small text files
are there -- none of the models, the libraries, the code of others --; the README says how many, where each is, and
which recipe makes its library now; and the top level of the repository is what it is taken to be."""

import re
import subprocess
from pathlib import Path

import pytest

from michi2 import makelib

REPO = Path(__file__).resolve().parents[1]
HERE = REPO / 'makelib'
LIMIT = 1024 * 1024  # a script or a note is far smaller; a table of data or a library is not
KINDS = {'.sm', '.pro', '.py', '.sh', '.bash', '.txt'}
WITHOUT_AN_EXTENSION = r'^(a_|ReadMe$|see_|inputfile_|input_for_csp$)'  # the author's notes, a pointer, the inputs of BC03
NOT_HERE = ('read_spec.pro', 'RADMC3D', '/RADEX/src', '/bc03/src', 'Moustakas', 'radex_grid.py', 'radex_column.py', '/test_')
# what is at the top of the checkout: the new (core, src, docs, tests, makelib, data) beside the old, the old where it
# was left working until M7 moves it to legacy/
TOP_LEVEL = {'.gitignore', '.github', 'CMakeLists.txt', 'NOTES.md', 'README.md', 'README_CHANGE_LOG.md', 'README_TODO.md', 'SETUP.bash',
             'SETUP.fish', 'batch', 'bin', 'core', 'data', 'demo', 'docs', 'lib', 'makelib', 'note', 'src', 'test', 'tests',
             'pyproject.toml', 'setup.py'}


def files():
    return sorted(path for path in HERE.rglob('*') if path.is_file())


def test_only_small_text_files_are_kept():
    kept = files()
    assert len(kept) > 100
    for path in kept:
        if path == HERE / 'README.md':
            continue
        assert path.suffix in KINDS or re.search(WITHOUT_AN_EXTENSION, path.name), path
        assert not path.name.startswith('.') and path.suffix not in ('.smhist', '.readme'), path
        assert path.stat().st_size < LIMIT, path
        path.read_text(encoding='utf-8')  # not text: not kept
        assert not any(word in str(path) for word in NOT_HERE), path


def test_the_readme_says_how_many():
    text = ' '.join((HERE / 'README.md').read_text().split())  # the lines of the README do not matter
    kept = [path for path in files() if path.name != 'README.md']
    said = re.search(r'Here: (\d+) text files, ([\d.]+) MB', text)
    assert int(said.group(1)) == len(kept)
    assert float(said.group(2)) == pytest.approx(round(sum(path.stat().st_size for path in kept) / 1e6, 2), abs=0.0051)
    kinds = [path.suffix for path in kept]
    for number, pattern in ((kinds.count('.sm'), r'(\d+) macros of SuperMongo'), (kinds.count('.pro'), r'(\d+) programs in IDL'),
                            (kinds.count('.py'), r'(\d+) scripts in Python'), (kinds.count('.sh') + kinds.count('.bash'), r'(\d+) in the shell')):
        assert int(re.search(pattern, text).group(1)) == number, pattern


def test_every_script_the_readme_names_is_here_and_every_recipe_too():
    text = (HERE / 'README.md').read_text()
    here = [str(path.relative_to(HERE)) for path in files()]
    directories = [str(path.relative_to(HERE)) for path in HERE.rglob('*') if path.is_dir()]
    recipes = {name: kind for name, _, _, kind in makelib.recipes()}
    named = 0
    for line in text.split('\n'):
        if not line.startswith('|'):
            continue
        cells = line.strip('|').split('|')
        for item in re.findall(r'`([^`]+)`', cells[0] if len(cells) > 2 else ''):
            if not re.search(r'\.(sm|pro|py|sh|bash)/?$|/$', item):
                continue  # the name of a library, not of a script
            named += 1
            where = item.replace('.../', '', 1) if item.startswith('.../') else item
            if '*' in where:
                assert [name for name in here if re.search(r'(?:^|/)' + re.escape(where).replace(r'\*', '.*') + r'$', name)], item
            elif where.endswith('/'):
                assert any(name == where.rstrip('/') or name.endswith('/' + where.rstrip('/')) for name in directories), item
            else:
                assert [name for name in here if name == where or name.endswith('/' + where)], item
        for kind, name in re.findall(r'\b(sed|lvg) ([a-z0-9_]+)', cells[2] if len(cells) > 2 else ''):
            assert recipes.get(name) == kind, name
    assert named >= 20


def test_the_top_level_of_the_repository():
    listed = subprocess.run(['git', 'ls-files', '-z', '--cached', '--others', '--exclude-standard'], cwd=REPO, capture_output=True, text=True)
    if listed.returncode != 0:
        pytest.skip('not a checkout of the repository')
    top = {name.split('/')[0] for name in listed.stdout.split('\0') if name}
    assert top == TOP_LEVEL, (sorted(top - TOP_LEVEL), sorted(TOP_LEVEL - top))
