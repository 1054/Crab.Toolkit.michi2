"""Running RADEX from Python: its input written, a run made as many times as
it has to be, and what RADEX printed read back.

RADEX is the radiative transfer code of van der Tak et al. (2007). Its public
version (30nov2011) reads twelve lines from the keyboard and writes the lines
it calculated to a file. The recipes of make.libs drove it from SuperMongo,
one run after another; this does the same, as many runs at a time as wanted,
and keeps what became of every run: how many attempts it took, how many
iterations RADEX made, whether it converged.
"""

import hashlib
import json
import os
import re
import shutil
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# A number goes into the input of RADEX with so many significant digits. The
# SuperMongo recipes of make.libs wrote them with ten; it is what makes their
# libraries come out the same to the last digit.
DIGITS = 10

FINISHED = re.compile(r'finished in\s+(\d+)\s+iterations', re.IGNORECASE)
GAVE_UP = re.compile(r'finished in\s*\*+', re.IGNORECASE)  # "Calculation finished in **** iterations": RADEX stopped at its maximum
VERSION = re.compile(r'Radex version\s*:\s*(\S+)')


def number(value):
    """A number as it goes into the input of RADEX."""
    return '%.*g' % (DIGITS, value)


def sha256(path):
    """The SHA-256 of a file, as hex."""
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


_CODE = None


def code_version():
    """A hash of the code that writes what RADEX reads and reads what it writes (this module, and the driver of the
    recipes): the same code, the same input, the same reading of the output. The cache of the runs is keyed with it,
    that a change of the code does not serve what the code before would have said."""
    global _CODE
    if _CODE is None:
        digest = hashlib.sha256()
        for name in ('_radex.py', '_lvg.py'):
            digest.update(name.encode())
            digest.update(sha256(Path(__file__).parent / name).encode())
        _CODE = digest.hexdigest()
    return _CODE


class Job:
    """One run of RADEX. `data` is a file of molecular data (the LAMDA format)
    by its name; `frequency` the range in GHz that RADEX reports the lines of;
    `partners` the collision partners, each with the density RADEX is given
    [cm-3]; `t_kin`, `t_background` [K], `column` [cm-2] and `line_width`
    [km/s] what RADEX asks for. `tag` names the files of the run and `about`
    says which point of a grid it is."""

    def __init__(self, data, frequency, t_kin, partners, t_background, column, line_width, tag, about=''):
        self.data = str(data)
        self.frequency = (float(frequency[0]), float(frequency[1]))
        self.t_kin = float(t_kin)
        self.partners = [(str(name), float(density)) for name, density in partners]
        self.t_background = float(t_background)
        self.column = float(column)
        self.line_width = float(line_width)
        self.tag = str(tag)
        self.about = about

    def input(self, output):
        """The twelve lines RADEX reads, with its output going to `output`, a path as RADEX sees it."""
        lines = ['./data/' + self.data, output, number(self.frequency[0]) + ' ' + number(self.frequency[1]), number(self.t_kin),
                 '%d' % len(self.partners)]
        for name, density in self.partners:
            lines += [name, number(density)]
        lines += [number(self.t_background), number(self.column), number(self.line_width), '0']
        return '\n'.join(lines) + '\n'


class Run:
    """What one run of RADEX gave.

    status: 'done', or 'failed' with what is wrong in `error`
    attempts: how many times RADEX was run for it
    iterations: how many RADEX says it made; None when it does not say
    converged: whether RADEX says its calculation converged; None when it does not say.
        RADEX writes its lines even when it did not converge, after 9999 iterations
    lines: what RADEX printed, one row for a line: the J of the upper and of the
        lower level, E_up [K], the frequency [GHz], the wavelength [um], T_ex [K],
        tau, T_RJ [K], the population of the upper and of the lower level, the
        flux [K km/s] and the flux [erg/cm2/s]
    """

    def __init__(self, status, lines=(), iterations=None, converged=None, error='', given=''):
        self.status = status
        self.attempts = 1
        self.iterations = iterations
        self.converged = converged
        self.error = error
        self.lines = list(lines)
        self.given = given  # the input RADEX was given, for the record of a run that failed
        self.output = ''  # the text of the output file, for the cache of a run that is done

    def __repr__(self):
        return 'Run(%s, %d lines, %s iterations, converged=%s, attempts=%d)' % (
            self.status, len(self.lines), self.iterations, self.converged, self.attempts)


def read_output(text, name='the output of RADEX'):
    """The lines, the number of iterations and whether it converged, from the
    text of the output file of RADEX. ValueError when a line of it is not as
    expected."""
    lines = []
    for row in text.split('\n')[13:]:
        parts = row.split()
        if len(parts) >= 13 and parts[1] == '--':
            if not (parts[0].isdigit() and parts[2].isdigit()):  # int("2_1_0") would be 210: a label of another kind is not read as a J
                raise ValueError('%s numbers a line "%s -- %s", which are not two integers: this reads lines numbered by their J'
                                 % (name, parts[0], parts[2]))
            lines.append((int(parts[0]), int(parts[2])) + tuple(float(value) for value in parts[3:13]))
    finished = FINISHED.search(text)
    gave_up = GAVE_UP.search(text) is not None
    iterations = int(finished.group(1)) if finished else None
    converged = (not gave_up) if (finished or gave_up) else None
    return lines, iterations, converged


class Radex:
    """RADEX at `executable`, its molecular data in `data_dir`. It runs in a
    directory of its own under `work_dir`, one for every thread that runs it;
    the files it reads and writes are short paths there, as in the recipes of
    make.libs (RADEX keeps a file name in 120 characters)."""

    def __init__(self, executable, data_dir, work_dir, timeout=600.0, cache_dir=None):
        self.executable = os.path.abspath(str(executable))
        if not (os.path.isfile(self.executable) and os.access(self.executable, os.X_OK)):
            raise ValueError('there is no RADEX to run at %s: say --radex PATH, or set MICHI2_RADEX' % executable)
        self.data_dir = os.path.abspath(str(data_dir))
        if not os.path.isdir(self.data_dir):
            raise ValueError('%s, where the molecular data of RADEX should be, is not a directory: say --data-dir PATH' % data_dir)
        self.work_dir = str(work_dir)
        self.timeout = float(timeout)
        self.cache_dir = str(cache_dir) if cache_dir else None  # where the runs once made are kept, or None: no cache
        self.hits = 0      # of the last run(), how many jobs the cache answered
        self.ran = 0       # how many RADEX ran for
        self.local = threading.local()
        self.lock = threading.Lock()
        self.slots = 0
        self.files = {}  # the name of a file of molecular data: its SHA-256
        self.version = None  # what RADEX says of itself, once it has run
        self.sha256 = sha256(self.executable)

    def slot(self):
        """The directory the calling thread runs RADEX in: `out/` for what it writes and `data/` for what it reads."""
        directory = getattr(self.local, 'directory', None)
        if directory is None:
            with self.lock:
                self.slots += 1
                directory = os.path.join(self.work_dir, 'run-%d' % self.slots)
            os.makedirs(os.path.join(directory, 'out'), exist_ok=True)
            os.makedirs(os.path.join(directory, 'data'), exist_ok=True)
            self.local.directory = directory
        return directory

    def data(self, name, directory):
        """The file of molecular data `name` where RADEX reads it, in the directory it runs in."""
        here = os.path.join(directory, 'data', os.path.basename(name))
        if not os.path.exists(here):
            source = os.path.join(self.data_dir, os.path.basename(name))
            if not os.path.isfile(source):
                raise ValueError('there is no %s in %s' % (name, self.data_dir))
            shutil.copyfile(source, here)
            with self.lock:
                self.files.setdefault(os.path.basename(name), sha256(source))
        return here

    def key_of(self, job):
        """The key of the cache for a job: what RADEX reads, without where its output goes (that the thread decides),
        the file of molecular data by its content, RADEX by its own bytes, and the code of this driver -- the same
        key, the same lines out. None when there is no cache."""
        if self.cache_dir is None:
            return None
        name = os.path.basename(job.data)
        data = self.files.get(name)
        if data is None:
            source = os.path.join(self.data_dir, name)
            if not os.path.isfile(source):
                return None  # the run fails on its own, with its own message
            data = sha256(source)
            with self.lock:
                self.files[name] = data
        lines = job.input('the output').split('\n')
        lines[1] = 'the output'  # where the output goes is of the thread, not of the key
        record = json.dumps({'code': code_version(), 'radex': self.sha256, 'data': data, 'input': lines}, sort_keys=True)
        return hashlib.sha256(record.encode()).hexdigest()

    def from_cache(self, key):
        """What the cache has for a key, as a Run, or None. Only runs whose convergence the output file itself says
        are kept, that what comes back is what a live run would have said; a file that does not read is not served
        (half-written, of a run that died)."""
        path = os.path.join(self.cache_dir, key + '.out')
        if not os.path.isfile(path):
            return None
        try:
            with open(path, errors='replace') as stream:
                text = stream.read()
            lines, iterations, converged = read_output(text)
        except (OSError, ValueError):
            return None
        if converged is None or not lines:
            return None
        found = VERSION.search(text)
        with self.lock:
            if found and self.version is None:
                self.version = found.group(1)
        run = Run('done', lines, iterations, converged)
        run.attempts = 0  # RADEX itself did not run for it
        return run

    def to_cache(self, key, run):
        """A run that is done into the cache, written as a file beside and renamed, that two writers of one key
        cannot leave half of one. The cache is not worth a failure of the run."""
        if not run.output:
            return
        try:
            os.makedirs(self.cache_dir, exist_ok=True)
            temporary = os.path.join(self.cache_dir, '.%s.%d.tmp' % (key, os.getpid()))
            with open(temporary, 'w') as stream:
                stream.write(run.output)
            os.replace(temporary, os.path.join(self.cache_dir, key + '.out'))
        except OSError:
            pass

    def once(self, job, listen=False):
        """Run the job once. What RADEX prints on the screen is thrown away, unless `listen`: a build with its debug on prints a
        great deal of it, and the lines it calculated are in its output file; when a run fails it is run again, listening."""
        directory = self.slot()
        self.data(job.data, directory)
        output = os.path.join(directory, 'out', job.tag + '.out')
        if os.path.exists(output):
            os.remove(output)
        given = job.input('./out/' + job.tag + '.out')
        try:
            done = subprocess.run([self.executable], input=given.encode(), cwd=directory,
                                  stdout=subprocess.PIPE if listen else subprocess.DEVNULL, stderr=subprocess.STDOUT, timeout=self.timeout)
        except subprocess.TimeoutExpired:
            return Run('failed', error='RADEX did not end within %g s' % self.timeout, given=given)
        except OSError as error:
            return Run('failed', error='RADEX could not be run: %s' % error, given=given)
        said = (done.stdout or b'').decode('utf-8', errors='replace')
        if done.returncode != 0:
            return Run('failed', error='RADEX ended with the code %d. The last it said: %s' % (done.returncode, _tail(said)), given=given)
        try:
            with open(output, errors='replace') as stream:
                text = stream.read()
        except OSError as error:
            return Run('failed', error='RADEX wrote no output file: %s' % error, given=given)
        try:
            lines, iterations, converged = read_output(text)
        except ValueError as error:
            return Run('failed', error=str(error), given=given)
        if converged is None and re.search(r'did not converge', said, re.IGNORECASE):  # said on the screen, by what was heard of it
            converged = False
        if not lines:
            return Run('failed', error='RADEX printed no line between %s and %s GHz' % (number(job.frequency[0]), number(job.frequency[1])), given=given)
        found = VERSION.search(text)
        with self.lock:
            if found and self.version is None:
                self.version = found.group(1)
        run = Run('done', lines, iterations, converged, given=given)
        run.output = text
        return run

    def run(self, jobs, processes=1, attempts=2):
        """Run every job, `processes` at a time; one that fails is run again,
        at most `attempts` times in all, the last time with an ear to what
        RADEX prints. A Run for every job, in their order."""
        runs = [None] * len(jobs)
        if not jobs:
            return runs
        attempts = max(1, attempts)
        self.hits, self.ran = 0, 0

        def one(index):
            job = jobs[index]
            key = self.key_of(job)
            if key is not None:
                hit = self.from_cache(key)
                if hit is not None:
                    with self.lock:
                        self.hits += 1
                    runs[index] = hit
                    return
            with self.lock:
                self.ran += 1
            for attempt in range(1, attempts + 1):
                run = self.once(job, listen=attempt > 1)
                run.attempts = attempt
                if run.status == 'done' or attempt == attempts:
                    runs[index] = run
                    if key is not None and run.status == 'done' and run.converged is not None:
                        self.to_cache(key, run)
                    return

        with ThreadPoolExecutor(max_workers=max(1, processes)) as pool:
            list(pool.map(one, range(len(jobs))))
        return runs

    def clean(self):
        """Remove the directory RADEX ran in."""
        shutil.rmtree(self.work_dir, ignore_errors=True)


def _tail(text, width=300):
    """The last of what RADEX said, on one line."""
    return ' '.join(text.strip().split())[-width:] or '(nothing)'
