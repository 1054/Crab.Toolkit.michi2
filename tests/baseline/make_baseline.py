#!/usr/bin/env python
"""Regenerate the frozen reference outputs of the legacy pipeline.

    python tests/baseline/make_baseline.py [lvg] [sed]

michi2_v05 and the old plotting scripts are run with the commands defined in
tests/legacy_commands.py; their outputs are written next to this script, and the
tests in tests/test_lvg_demo_pipeline.py and tests/test_sed_demo_pipeline.py
compare against them.

Regenerate only on purpose: a difference in these files means that the results of
the legacy pipeline have changed.
"""

import shutil
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import legacy_commands as L  # noqa: E402
import table_utils  # noqa: E402

TABLES = ('best-fit_param_*.txt', 'chi-square_table_*.txt')


def copy_tables(from_dir, to_dir):
    to_dir.mkdir(parents=True, exist_ok=True)
    tables = sorted(table for pattern in TABLES for table in from_dir.glob(pattern))
    for table in tables:
        shutil.copy(table, to_dir / table.name)
    return len(tables)


def timed(label, command, cwd):
    start = time.time()
    L.run(command, cwd)
    print('  %-46s %6.1f s' % (label, time.time() - start))


def make_lvg(work):
    print('LVG demo')
    dest = HERE / 'lvg_demo'
    previous = (dest / 'fit.out').read_text() if (dest / 'fit.out').exists() else None
    run = work / 'lvg'
    L.prepare_lvg_dir(run)
    timed('michi2_v05, every template, one thread', L.v05_lvg_fit(), run)
    # michi2_v05 writes the rows in sampling order, which differs between
    # platforms. Sort them by template index so that the frozen file is the same
    # everywhere (the lines start with the template's pool id, right-aligned).
    fit_out = run / 'output' / 'fit.out'
    lines = fit_out.read_text().splitlines()
    header = [line for line in lines if line.startswith('#')]
    body = sorted(line for line in lines if not line.startswith('#'))
    fit_out.write_text('\n'.join(header + body) + '\n')
    timed('LVG plotting script', L.lvg_plot(), run)
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copy(fit_out, dest / 'fit.out')
    shutil.copy(run / 'output' / 'fit.out.info', dest / 'fit.out.info')
    n_tables = copy_tables(run / 'output', dest / 'plot')
    print('  frozen: fit.out (%d rows), fit.out.info, %d tables' % (len(body), n_tables))
    print('  fit.out identical to the previous one: %s' % (previous == fit_out.read_text()))


def make_sed(work):
    if not L.sed_libs_available():
        print('SED demo: the libraries are missing, skipped')
        return
    print('SED demo')
    key = L.platform_key()
    dest = HERE / 'sed_arp220'
    run = work / 'sed'
    L.prepare_sed_dir(run)
    # Which trials michi2_v05 samples depends on the platform (it uses rand()),
    # so the frozen output is kept per platform.
    previous = (dest / ('fit_5.%s.out' % key)).read_bytes() if (dest / ('fit_5.%s.out' % key)).exists() else None
    timed('michi2_v05, sampling %s, one thread' % L.SED_SAMPLING, L.v05_sed_fit(), run)
    (run / 'results_fit_5').mkdir()
    timed('SED plotting script', L.sed_plot(), run)
    dest.mkdir(parents=True, exist_ok=True)
    fit_out = run / L.SED_FIT_OUT
    shutil.copy(fit_out, dest / fit_out.name.replace('fit_5.', 'fit_5.%s.' % key))
    shutil.copy(run / (L.SED_FIT_OUT + '.info'), dest / ('fit_5.%s.out.info' % key))
    n_tables = copy_tables(run / 'results_fit_5', dest / ('plot_%s' % key))
    print('  frozen: fit_5.%s.out (%d rows), .info, %d tables' % (key, len(table_utils.numeric_rows(fit_out)), n_tables))
    print('  fit output identical to the previous one: %s' % (previous == fit_out.read_bytes()))


def main():
    wanted = sys.argv[1:] or ['lvg', 'sed']
    if L.v05_binary() is None:
        sys.exit('no michi2_v05 binary for this platform')
    work = Path(tempfile.mkdtemp(prefix='michi2_baseline_'))
    try:
        if 'lvg' in wanted:
            make_lvg(work)
        if 'sed' in wanted:
            make_sed(work)
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == '__main__':
    main()
