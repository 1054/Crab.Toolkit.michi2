"""Writes makelib_digests.json: of every recipe of the package, the number and the SHA-256 of the data rows of the
library it makes -- in ASCII, the lines after the header --, and the SHA-256 of the RADEX that ran for the line
ladders. tests/test_makelib_digests.py compares what the recipes make with it.

The third-party data are needed (`michi2 makelib setup`), or the models by $MICHI2_SED_MODELS and RADEX by
$MICHI2_RADEX. From the root of the repository:

    python tests/baseline/make_makelib_digests.py [sed|lvg]

Both when nothing is said; a recipe that is in the file already is not made again. The libraries are made in a
directory of the temporary directory of the system. A digest changes when how a library is made changes: read what
did before the file is kept.
"""

import hashlib
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'src'))

from michi2 import makelib  # noqa: E402
from michi2.makelib import _lvg, _radex  # noqa: E402

KEPT = Path(__file__).with_name('makelib_digests.json')
NOTE = ('Made on %s with the package at %s, by tests/baseline/make_makelib_digests.py: every recipe of the package, in ASCII. '
        'What is hashed is the data rows of a library, the lines after its header, as they are written; the header has the date and '
        'the recipe. The line ladders are those of the RADEX whose SHA-256 is said (%s): another build gives the weakest lines in '
        'other last digits (user guide, section 9).')


def digest(path):
    """(the number of the data rows of an ASCII library, the SHA-256 of them)."""
    hasher, rows = hashlib.sha256(), 0
    with open(path, 'rb') as stream:
        for line in stream:
            if not line.startswith(b'#'):
                hasher.update(line)
                rows += 1
    return {'rows': rows, 'sha256': hasher.hexdigest()}


def make(recipe, where, **given):
    """{the name of a library file: its digest} of the ASCII libraries the recipe makes in `where`."""
    recipe.formats = ['ascii']
    return {Path(file).name: digest(file) for file in makelib.make(recipe, where, **given)['files'] if Path(file).suffix in ('.SED', '.lvg')}


def main(kinds):
    kept = json.loads(KEPT.read_text()) if KEPT.is_file() else {}
    for kind in kinds:
        kept.setdefault(kind, {})
    with tempfile.TemporaryDirectory(prefix='michi2-digests-') as temporary:
        for name, path, _, kind in makelib.recipes():
            if kind in kinds and name not in kept[kind]:
                recipe, _ = makelib.load(path)
                kept[kind][name] = make(recipe, Path(temporary) / name, processes=8) if kind == 'lvg' else make(recipe, Path(temporary) / name)
                print('%s: %s' % (name, kept[kind][name]))
        if 'lvg' in kinds:
            executable, _ = _lvg.radex_to_run(recipe)  # RADEX as the recipes of line ladders find it
            kept['lvg']['radex'] = _radex.sha256(executable)
    commit = subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=REPO, stdout=subprocess.PIPE, text=True).stdout.strip()
    kept['note'] = NOTE % (time.strftime('%Y-%m-%d'), commit or 'a commit not known', executable if 'lvg' in kinds else kept['lvg']['radex'])
    KEPT.write_text(json.dumps(kept, indent=1, sort_keys=True) + '\n')
    print('Wrote %s' % KEPT)


if __name__ == '__main__':
    main(set(sys.argv[1:]) or {'sed', 'lvg'})
