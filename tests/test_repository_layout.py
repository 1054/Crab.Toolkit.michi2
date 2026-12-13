"""What is at the top of the repository: the new (core, src, docs, tests, data) beside the old, the old where it was
left working until M7 moves it to legacy/.  A new directory at the top is meant to be a decision: adding one means
changing the list here (and the layout in docs/refactor/requirements.md, section 8)."""

import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
TOP_LEVEL = {'.gitignore', '.github', 'CMakeLists.txt', 'LICENSE', 'NOTES.md', 'README.md', 'README_CHANGE_LOG.md', 'README_TODO.md', 'SETUP.bash',
             'SETUP.fish', 'batch', 'bin', 'core', 'data', 'demo', 'docs', 'lib', 'note', 'src', 'test', 'tests', 'pyproject.toml', 'setup.py'}


def test_the_top_level_of_the_repository():
    listed = subprocess.run(['git', 'ls-files', '-z'], cwd=REPO, capture_output=True, text=True)
    if listed.returncode != 0:
        pytest.skip('not a checkout of the repository')
    top = {name.split('/')[0] for name in listed.stdout.split('\0') if name}
    assert top == TOP_LEVEL, (sorted(top - TOP_LEVEL), sorted(TOP_LEVEL - top))
