import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np


class CoreError(RuntimeError):
    """michi2-core refused or failed; its output is in the message."""


PROGRESS = 'michi2-core progress '  # how a line of the core about its progress begins (--progress; core/include/michi2/progress.hpp)


def run(args, cwd=None, timeout=None, core=None, watch=None):
    """Run michi2-core with `args` (texts and paths); its output. CoreError
    when it failed. With `watch`: what the core says on stderr is read while
    it runs, a line at a time, and every line is given to `watch` -- it says
    of its progress there, when asked --; what stdout has is returned, with
    the lines of stderr that are not of the progress after it."""
    from ._find import locate
    command = [str(locate(core))] + [str(arg) for arg in args]
    if watch is not None:
        return _watched(command, cwd, watch)
    try:
        done = subprocess.run(command, cwd=None if cwd is None else str(cwd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, timeout=timeout)
    except OSError as error:
        raise CoreError('cannot run %s: %s' % (command[0], error)) from None
    if done.returncode != 0:
        error = CoreError('michi2-core failed (exit %d):\n  %s\n%s' % (done.returncode, ' '.join(command), done.stdout.rstrip()))
        error.code = done.returncode  # what the command line gives back
        raise error from None
    return done.stdout


def _watched(command, cwd, watch):
    """`run` with a `watch`: the core's stdout goes to a file of its own (read once it is over), its stderr is read line by line
    while it runs."""
    with tempfile.TemporaryFile('w+', encoding='utf-8', errors='replace') as out:
        try:
            process = subprocess.Popen(command, cwd=None if cwd is None else str(cwd), stdout=out, stderr=subprocess.PIPE, text=True,
                                       errors='replace')
        except OSError as error:
            raise CoreError('cannot run %s: %s' % (command[0], error)) from None
        rest = []
        for line in process.stderr:
            line = line.rstrip('\n')
            if line.startswith(PROGRESS):
                try:
                    watch(line)
                except Exception:  # what is said of the progress is not needed for the fit: a fault in saying it fails no fit
                    pass
            else:
                rest.append(line)
        process.stderr.close()
        code = process.wait()
        out.seek(0)
        output = out.read()
    if rest:
        output = output.rstrip('\n') + '\n' + '\n'.join(rest)
    if code != 0:
        error = CoreError('michi2-core failed (exit %d):\n  %s\n%s' % (code, ' '.join(command), output.rstrip()))
        error.code = code  # what the command line gives back
        raise error from None
    return output


def write_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w') as stream:
        json.dump(value, stream, indent=2)
        stream.write('\n')


def write_spec(spec, path):
    """Write a run specification (a dictionary) as the JSON the core reads."""
    write_json(spec, path)


def read_json(path):
    with open(path) as stream:
        return json.load(stream)


def samples_dtype(head):
    """The numpy dtype of the records of samples.bin, from what samples.json
    says of them."""
    fields = []
    for field in head['fields']:
        kind = '<i4' if field['type'] == 'int32' else '<f8'
        count = int(field.get('count', 1))
        fields.append((field['name'], kind) if count == 1 else (field['name'], kind, (count,)))
    return np.dtype(fields)


def read_samples(directory):
    """The records of samples.bin in the directory of a run of the core, as a
    structured numpy array (see samples.json there for what the fields are)."""
    directory = Path(directory)
    with open(directory / 'samples.json') as stream:
        head = json.load(stream)
    records = np.fromfile(directory / 'samples.bin', dtype=samples_dtype(head))
    if len(records) != head['count']:
        raise CoreError('%s: samples.json says %d records, samples.bin has %d' % (directory, head['count'], len(records)))
    return records


class CoreRun:
    """What a run of michi2-core left in its directory: the specification it
    had and the files it wrote (docs/refactor/design.md, section 3.8), each
    as the dictionary of its JSON."""

    def __init__(self, directory):
        self.directory = Path(directory)
        self.bestfit = read_json(self.directory / 'bestfit.json')
        self.posterior = read_json(self.directory / 'posterior.json')
        self.evidence = read_json(self.directory / 'evidence.json')
        self.diagnostics = read_json(self.directory / 'diagnostics.json')
        self.spec = read_json(self.directory / 'spec.json')
        self.samples_head = read_json(self.directory / 'samples.json')
        self._samples = None

    @property
    def samples(self):
        """The records of samples.bin (read once)."""
        if self._samples is None:
            self._samples = read_samples(self.directory)
        return self._samples

    @property
    def solver(self):
        return self.diagnostics['solver']

    @property
    def log_z(self):
        """The logarithm of the evidence, or None when the solver gives none."""
        return self.evidence.get('log_z')

    @property
    def marginal(self):
        """The coefficients were integrated out (the chi2 of a sample is then
        not the profile's; `profile_chi2` is)."""
        return 'marginal' in self.bestfit

    @property
    def legacy_dir(self):
        """The directory of the table of michi2 v05 when the run wrote it."""
        directory = self.directory / 'legacy'
        return directory if (directory / 'fit.out').is_file() else None
