"""The demos run from a clean copy, as their READMEs say.

Each demo directory holds only the photometry, a README and a script. The script
deploys the libraries from data/ and works in a separate directory, so the demo
directory itself must be unchanged afterwards.
"""

import shutil

import pytest

import legacy_commands as L


@pytest.mark.slow
@pytest.mark.parametrize('relative, script, produced', L.DEMOS,
                         ids=[relative.rsplit('/', 1)[-1] for relative, _, _ in L.DEMOS])
def test_demo_runs_and_leaves_its_directory_unchanged(request, tmp_path, relative, script, produced):
    if 'LVG' in relative:
        request.getfixturevalue('v05')  # the LVG demo runs michi2_v05 itself; the SED demos go through the wrapper, which fits by the new michi2
    demo = tmp_path / 'demo'
    shutil.copytree(L.REPO / 'demo' / relative, demo)
    before = sorted(path.name for path in demo.iterdir())

    L.run_demo(demo, script, cwd=tmp_path, sampling=30, threads=2)

    assert (tmp_path / produced).stat().st_size > 0
    assert sorted(path.name for path in demo.iterdir()) == before
