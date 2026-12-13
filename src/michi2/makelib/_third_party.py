"""The third-party data a library is made of: where it is, what of it each kind of library reads, and how
`michi2 makelib setup` puts it there.

The data are third-party and are not in the repository. They are in one directory, the root, looked for where
$MICHI2_THIRD_PARTY says, else in `data/third_party/` of a checkout, else in `~/.michi2/third_party`. What is in
the root follows one layout, by which every kind of library finds its files:

    radex/         RADEX: bin/radex for macOS on arm64; bin_mac/ for macOS on x86_64 (radex_LVG, radex_uniform_sphere);
                   bin_linux/ for Linux on x86_64; src/ (the large velocity gradient); src_uniform_sphere/, the source of
                   the uniform sphere, from which setup builds radex_uniform_sphere; data/, the files of molecular data
    bc03/          what BC03 printed for the libraries of constant star formation
    fsps/          csp/<run>/: what FSPS printed for composite populations; ssp/: the same for simple populations
    dl07/          the files of Draine and Li (2007) as they were first published
    dl14/          the same files updated in 2014: a directory a model
    mullaney/      table 3 of Mullaney et al. (2011)
    siebenmorgen/  the 3600 spectra of the torus models of Siebenmorgen et al.
    hfls3/         the starburst template of HFLS-3
    bc03/program/, fsps/program/   the codes that made the models, to run them again: not needed to make a library

`setup` fills the root from make.libs -- the directory in which the libraries of michi2 v05 were made, with what
they were made with --: what the kinds read goes, what the runs left does not, and make.libs is not changed. Or it
unpacks an archive given by its link, which is the same layout (docs/models.md).
"""

import fnmatch
import gzip
import os
import platform
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
import zipfile
from pathlib import Path, PurePosixPath

__all__ = ['DataError', 'DEFAULT_SOURCE', 'DEFAULT_FSPS', 'GROUPS', 'PROGRAMS', 'NAMES', 'third_party_root', 'root_to_fill',
           'radex_executable', 'radex_data', 'build_uniform_sphere', 'status', 'copy_from', 'download', 'pack', 'size_text', 'PUBLISHED',
           'PUBLISHED_SHA256']

RADEX = 'make_lib_LVG/01_RadiativeTransferCode'
SED = 'make_lib_SED/01_SED_Models'
LIBRARIES = 'make_lib_SED/02_Make_Lib_SED'
DEFAULT_SOURCE = '~/Cloud/Github/Crab.Toolkit.michi2.make.libs'
DEFAULT_FSPS = '~/Software/_SED_Fitting_/FSPS/fsps'
ARCHIVES = ('.zip', '.tgz', '.tar.gz', '.tar')
PARTIAL = '.setup-partial'  # what a file is written as before it has its name: a run cut short leaves no half file that looks whole
# The archive of the data as published with michi2, and what it hashes to: what `setup --download` takes when no link is given.
# When the archive is made again, both change with it, and the digests in docs/models.md.
PUBLISHED = 'https://cosmos.ac.cn/michi2/michi2-third-party-2026-12-13.tar.gz'
PUBLISHED_SHA256 = 'c90f484d4abfd6ef08188a855d612348b277f3f54371caa82eacae8621c608c1'
UNIFORM_SOURCE = 'radex/src_uniform_sphere'  # the source of RADEX with a radex.inc that says the uniform sphere
UNIFORM_NAME = 'radex_uniform_sphere'  # what the RADEX of the uniform sphere is called where the others are
UNIFORM_INCLUDE = 'radex(copy-uniform-sphere).inc'  # the radex.inc of that source, as make.libs names it
SOURCES = ('main', 'io', 'readdata', 'matrix', 'background', 'slatec')  # the files of RADEX, in the order of its Makefile
RUNNABLE = ('radex/bin/radex', 'radex/bin_mac/radex_LVG', 'radex/bin_mac/radex_uniform_sphere', 'radex/bin_linux/radex_LVG')  # what is to be run under the root


class DataError(ValueError):
    """What is wrong with the third-party data, or with what was asked of `setup`."""


# ---- one thing to put under the root
# ---------------------------------------------------------------------------

class _Copied:
    """Files of make.libs, each copied as it is to its place under the root."""

    def __init__(self, pairs):
        self.pairs = pairs  # [(from, to)]

    def put(self, root):
        for origin, target in self.pairs:
            with open(origin, 'rb') as stream:
                _write(root / target, None, lambda out: shutil.copyfileobj(stream, out, 1 << 20))
            shutil.copystat(origin, root / target)  # the mode and the times, as the file copied has them
        return len(self.pairs)


class _Unpacked:
    """The files of an archive, to their places under the root, keeping their names in the archive."""

    def __init__(self, archive, members):
        self.archive, self.members = Path(archive), members  # members: [(in the archive, name, mode)]

    def put(self, root):
        if zipfile.is_zipfile(self.archive):
            with zipfile.ZipFile(self.archive) as zipped:
                for member, name, mode in self.members:
                    _write(root.joinpath(*PurePosixPath(name).parts), mode, lambda out, member=member: shutil.copyfileobj(zipped.open(member), out, 1 << 20))
        else:
            with tarfile.open(self.archive) as tar:
                for member, name, mode in self.members:
                    _write(root.joinpath(*PurePosixPath(name).parts), mode, lambda out, member=member: shutil.copyfileobj(tar.extractfile(member), out, 1 << 20))
        return len(self.members)


def _write(target, mode, copy):
    """Write a file through the file beside it that stands for it, and give it its name when it is whole. `mode` is
    what an archive says the file has: to be run by its owner, or not; None is a file copied, which gets its mode after."""
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_name(target.name + PARTIAL)
    with open(partial, 'wb') as out:
        copy(out)
    if mode is not None:
        os.chmod(partial, 0o755 if mode & 0o111 else 0o644)
    os.replace(partial, target)


def _is_archive(path):
    name = path.name.lower()
    return name.endswith(ARCHIVES)


def _members(archive):
    """[(in the archive, name, mode)] of the regular files in an archive; `name` is where a file goes under the
    directory the archive is unpacked in. A member that would not land under it -- an absolute name, `..` in it, a
    link, a device -- is refused: an archive comes from outside."""
    found = []
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as zipped:
            for member in zipped.infolist():
                if member.is_dir():
                    continue
                mode = member.external_attr >> 16
                if mode & 0o170000 not in (0, 0o100000):  # a file, or made where a file has no type of Unix
                    raise DataError('%s: %s in it is not a file' % (archive, member.filename))
                found.append((member, _inside(archive, member.filename), mode))
    elif tarfile.is_tarfile(archive):
        with tarfile.open(archive) as tar:
            for member in tar:
                if member.isdir():
                    continue
                if not member.isfile():
                    raise DataError('%s: %s in it is not a file' % (archive, member.name))
                found.append((member, _inside(archive, member.name), member.mode))
    else:
        raise DataError('%s is neither a zip archive nor a tar one' % archive)
    return found


def _inside(archive, name):
    """`name` as it goes under the directory the archive is unpacked in; refused when it would not be under it."""
    parts = PurePosixPath(name.replace('\\', '/')).parts
    if not parts or name.startswith(('/', '\\')) or PurePosixPath(name.replace('\\', '/')).drive or '..' in parts or ':' in parts[0]:
        raise DataError('%s: %s in it would not be unpacked under the directory of the data' % (archive, name))
    return '/'.join(parts)


class Entry:
    """One thing put under the root. `source` is where make.libs has it, `target` where it goes under the root. A
    file is copied as it is; a directory with the files in it -- those whose name matches one of `only`, when there
    are --, not going into the directories named in `skip`; an archive (.zip, .tgz, .tar.gz, .tar) with the files in
    it, or those of them that match `only`, under `target`, by their names in the archive."""

    def __init__(self, source, target, only=(), skip=()):
        self.source, self.target = Path(source), Path(target)
        self.only, self.skip = tuple(only), tuple(skip)

    def __repr__(self):
        return 'Entry(%s, %s)' % (self.source, self.target)

    def wanted(self, name):
        return not name.startswith('.') and not name.endswith('.pyc') and (not self.only or any(fnmatch.fnmatchcase(name, pattern) for pattern in self.only))

    def plan(self, source):
        """What the entry puts under the root, from make.libs at `source`: a _Copied or an _Unpacked; None when
        make.libs has it not."""
        where = Path(source) / self.source
        if not where.exists():
            return None
        if where.is_file():
            if _is_archive(where):
                members = [(member, '%s/%s' % (self.target.as_posix(), name), mode) for member, name, mode in _members(where)
                           if self.wanted(PurePosixPath(name).name)]
                return _Unpacked(where, members)
            return _Copied([(where, self.target)])
        pairs = []
        for directory, names, files in os.walk(where):
            names[:] = sorted(name for name in names if not name.startswith('.') and name not in self.skip and name != '__pycache__')
            for name in sorted(files):
                if self.wanted(name):
                    origin = Path(directory) / name
                    pairs.append((origin, self.target / origin.relative_to(where)))
        return _Copied(pairs)


class Group:
    """One set of files under the root: `name` is what it is called, `kinds` the kinds of library that read it,
    `text` what it is, `entries` where make.libs has it, `probe` the files that are there when it is all there, and
    `directory` is where it is under the root -- its name, unless it says otherwise."""

    def __init__(self, name, kinds, text, entries, probe, directory=None):
        self.name, self.kinds, self.text = name, kinds, text
        self.entries, self.probe = list(entries), list(probe)
        self.directory = directory or name

    def present(self, root):
        """Whether it is all under `root`."""
        return root is not None and all((Path(root) / name).exists() for name in self.probe)


# the source of RADEX as make.libs has it for macOS on arm64: its radex.inc is the large velocity gradient, and beside it is the
# copy that says the uniform sphere
UNIFORM_SPHERE_SOURCE = Entry(RADEX + '/RADEX/src_mac_arm64', UNIFORM_SOURCE,
                              only=['*.f', 'Makefile', UNIFORM_INCLUDE])

# what is under the root: the files the libraries read, and -- only to run the models again -- the codes that made them
GROUPS = [
    Group('radex', 'lvg', 'RADEX: its executables for macOS (arm64, x86_64) and Linux, its source (the large velocity gradient, and '
           'that of the uniform sphere), and the files of molecular data', [
        Entry(RADEX + '/RADEX/bin/radex', 'radex/bin/radex'),
        Entry(RADEX + '/RADEX/bin_mac', 'radex/bin_mac', only=['radex_LVG', 'radex_uniform_sphere', 'libgfortran*']),
        Entry(RADEX + '/RADEX/bin_linux/radex_LVG', 'radex/bin_linux/radex_LVG'),
        Entry(RADEX + '/RADEX/src', 'radex/src'),
        UNIFORM_SPHERE_SOURCE,
        Entry(RADEX + '/RADEX/data', 'radex/data'),
    ], ['radex/data/co.dat', 'radex/data/catom.dat']),
    Group('bc03', 'bc03', 'what BC03 printed: stellar populations of constant star formation at twelve ages', [
        Entry(LIBRARIES + '/BC03_Constant_SFH_at_multiple_ages/BC03_output_files.zip', 'bc03'),
    ], ['bc03/out_constant_SFH_age_and_mass_tot.txt', 'bc03/out_constant_SFH_wave_flux_at_1Gyr.txt']),
    Group('fsps', 'fsps, fsps_ssp', 'what FSPS printed: composite populations in csp/, simple ones in ssp/', [
        Entry(SED + '/FSPS/fsps_csp', 'fsps/csp', only=['*.out.spec', 'ReadMe.txt']),
        Entry(SED + '/FSPS/README.txt', 'fsps/README.txt'),
        Entry(SED + '/FSPS/fsps_ssp/SSP_Padova_BaSeL_Chabrier_allZ.tar.gz', 'fsps/ssp', only=['*.out.spec']),
        Entry(SED + '/FSPS/fsps_ssp/README', 'fsps/ssp/README'),
    ], ['fsps/csp/Z_EQ_1.0_Zsun_tau_varying/CSP_tau1.5.out.spec', 'fsps/ssp/SSP_Padova_BaSeL_Chabrier_Z0.0190.out.spec']),
    Group('dl07', 'dl07_dust', 'the emission of dust of Draine and Li (2007), as it was first published', [
        Entry(SED + '/DL07/DL07spec.tgz', 'dl07'),
    ], ['dl07/U0.10/U0.10_1e6_MW3.1_00.txt', 'dl07/U25.0/U25.0_1e6_MW3.1_60.txt']),
    Group('dl14', 'dl14_dust', 'the files of Draine and Li (2007) updated in 2014: a directory a model', [
        Entry(SED + '/DL07_2014_updates/dl2014', 'dl14'),
    ], ['dl14/U0.100_0.100_MW3.1_000/spec_1.0.dat', 'dl14/U50.00_1e7_MW3.1_100/spec_2.0.dat']),
    Group('mullaney', 'mullaney_agn', 'the spectra of AGN: table 3 of Mullaney et al. (2011)', [
        Entry(SED + '/MullaneyAGNspec/Mullaney_AGN_table3.txt', 'mullaney/Mullaney_AGN_table3.txt'),
    ], ['mullaney/Mullaney_AGN_table3.txt']),
    Group('siebenmorgen', 'siebenmorgen_agn', 'the 3600 spectra of the torus models of Siebenmorgen et al.', [
        Entry(SED + '/AGN_Siebenmorgen/agnsed.zip', 'siebenmorgen'),
    ], ['siebenmorgen/R0300_Vc015_Ac0000_Ad0000.th1', 'siebenmorgen/R1545_Vc777_Ac0450_Ad1000.th9']),
    Group('hfls3', 'hfls3_sb', 'the starburst template of HFLS-3', [
        Entry(LIBRARIES + '/HFLS-3_SB_Template/sed_z101_U101_radio.Riechers.txt', 'hfls3/sed_z101_U101_radio.Riechers.txt'),
    ], ['hfls3/sed_z101_U101_radio.Riechers.txt']),
]
PROGRAMS = [
    Group('bc03_program', 'bc03', 'BC03 itself, the code and its models: to run it again, not to make a library', [
        Entry(SED + '/BC03/bc03/src', 'bc03/program/src'),
        Entry(SED + '/BC03/bc03/models', 'bc03/program/models'),
        Entry(SED + '/BC03/bc03', 'bc03/program', only=['inputfile*', 'rungalaxev.*', 'runBC03reduced.*', 'read_bc03_output_by_Moustakas_code']),
    ], ['bc03/program/src/csp_galaxev', 'bc03/program/models'], directory='bc03/program'),
    Group('fsps_program', 'fsps, fsps_ssp', 'FSPS itself, the code and its data: to run it again, not to make a library', [
        Entry('.', 'fsps/program', skip=['OUTPUTS', 'do_dzliu_compilation', 'do_dzliu_simple_run']),
    ], ['fsps/program/src/autosps.exe', 'fsps/program/ISOCHRONES'], directory='fsps/program'),
]
NAMES = [group.name for group in GROUPS + PROGRAMS]
LAYOUT = sorted({group.directory for group in GROUPS})  # the directories an archive of the data is made of


# ---- where the data are, and what is there
# ---------------------------------------------------------------------------

def third_party_root():
    """The directory of the third-party data, or None when there is none: `_root` of what MICHI2_THIRD_PARTY says
    and of the checkout the package runs from."""
    from ..core import repository_root
    return _root(os.environ.get('MICHI2_THIRD_PARTY'), repository_root())


def _root(said, checkout, home=None):
    """Where the third-party data are, or None when there are none: the directory `said` ($MICHI2_THIRD_PARTY), as it
    is named; else `data/third_party/` of the `checkout`, else `.michi2/third_party` under `home` -- the last two
    when they are there."""
    if said:
        return Path(said).expanduser()
    for path in ([Path(checkout) / 'data' / 'third_party'] if checkout is not None else []) + [Path(home or Path.home()) / '.michi2' / 'third_party']:
        if path.is_dir():
            return path
    return None


def radex_places():
    """The directories under radex/ that have the RADEX of the machine it is run on, the first the one to prefer; none where
    RADEX does not run: macOS on arm64 runs what bin/ has, or what macOS on x86_64 has; macOS on x86_64 and Linux on x86_64
    what their directory has."""
    system, machine = platform.system(), platform.machine()
    if system == 'Darwin':
        return ['bin', 'bin_mac'] if machine == 'arm64' else ['bin_mac']
    return ['bin_linux'] if system == 'Linux' and machine == 'x86_64' else []


def radex_executable(root=None, geometry='lvg'):
    """The RADEX of the data for the machine it is run on -- of the large velocity gradient (`geometry` 'lvg') or of the
    uniform sphere ('uniform_sphere') --, or None when there is none."""
    root = third_party_root() if root is None else root
    if root is None or geometry not in ('lvg', 'uniform_sphere'):
        return None
    for place in radex_places():
        name = UNIFORM_NAME if geometry == 'uniform_sphere' else ('radex' if place == 'bin' else 'radex_LVG')
        path = Path(root) / 'radex' / place / name
        if path.is_file() and os.access(path, os.X_OK):
            return str(path)
    return None


def _compile(command, where, name):
    """Run the compiler as `command` says, in `where`; a DataError says what it said when it fails."""
    made = subprocess.run(command, cwd=where, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if made.returncode != 0:
        raise DataError('%s did not make %s: %s' % (Path(command[0]).name, name, made.stdout.strip()[-600:]))


def build_uniform_sphere(root=None, log=lambda text: None):
    """Build the RADEX of the uniform sphere for the machine it is run on -- from the source under the root, with gfortran and
    as the Makefile of RADEX does (-O2) --, unless it is there. Returns its path, or None when it is not built, and says why
    in `log`: RADEX does not run on this machine, its source is not under the root, or there is no gfortran. Nothing is left
    of the building."""
    root = third_party_root() if root is None else root
    if root is None:
        return None
    there = radex_executable(root, 'uniform_sphere')
    if there:
        return there
    source, places = Path(root) / UNIFORM_SOURCE, radex_places()
    wanted = [source / (name + '.f') for name in SOURCES] + [source / UNIFORM_INCLUDE]
    compiler = shutil.which('gfortran')
    if not places:
        log('The RADEX of the uniform sphere was not built: RADEX does not run on %s %s' % (platform.system(), platform.machine()))
    elif not all(path.is_file() for path in wanted):
        log('The RADEX of the uniform sphere was not built: its source is not all under %s (`michi2 makelib setup --from DIR` takes it '
            'from make.libs)' % source)
    elif compiler is None:
        log('The RADEX of the uniform sphere was not built: there is no gfortran to compile it with')
    else:
        with tempfile.TemporaryDirectory(prefix='michi2-radex-') as temporary:
            work = Path(temporary)
            for path in wanted:
                shutil.copyfile(path, work / ('radex.inc' if path.name == UNIFORM_INCLUDE else path.name))  # what the sources include
            for name in SOURCES:
                _compile([compiler, '-O2', '-c', name + '.f', '-o', name + '.o'], work, name + '.o')
            _compile([compiler, '-O2'] + [name + '.o' for name in SOURCES] + ['-o', 'radex', '-s'], work, 'radex')
            target = Path(root) / 'radex' / places[0] / UNIFORM_NAME
            with open(work / 'radex', 'rb') as stream:
                _write(target, 0o755, lambda out: shutil.copyfileobj(stream, out))
        log('Built the RADEX of the uniform sphere: %s, from %s with %s' % (target, source, compiler))
        return str(target)
    return None


def _runnable(root):
    """What is to be run under the root is made executable, whatever it came with: the bit is lost on the way (in make.libs the
    RADEX of Linux has it not), and without it `radex_executable` passes the file by."""
    for name in RUNNABLE:
        path = Path(root) / name
        if path.is_file():
            path.chmod(path.stat().st_mode | 0o111)


def _uniform_sphere_from(source, root, log):
    """Of `setup --from`: the source of the RADEX of the uniform sphere put under the root when it is not there -- the group
    was there before the source was taken along --, and the RADEX built (`build_uniform_sphere`)."""
    if not (Path(root) / UNIFORM_SOURCE / UNIFORM_INCLUDE).is_file():
        plan = UNIFORM_SPHERE_SOURCE.plan(source)
        if plan is not None and plan.put(root):
            log('radex: the source of the uniform sphere written to %s' % (Path(root) / UNIFORM_SOURCE))
    build_uniform_sphere(root, log)


def radex_data(root=None):
    """The files of molecular data of the RADEX of the data, or None."""
    root = third_party_root() if root is None else root
    return str(Path(root) / 'radex' / 'data') if root is not None and (Path(root) / 'radex' / 'data').is_dir() else None


def status(root=None):
    """What is under the root: [(group, there, files, bytes)] for every group, the programs last; nothing is there
    when there is no root."""
    root = third_party_root() if root is None else root
    found = []
    for group in GROUPS + PROGRAMS:
        files = size = 0
        there = None if root is None else root / group.directory
        for at, names, members in os.walk(there) if there is not None and there.is_dir() else ():
            names[:] = [name for name in names if not name.startswith('.')]
            for name in members:
                if not name.endswith(PARTIAL):
                    files += 1
                    size += (Path(at) / name).stat().st_size
        found.append((group, group.present(root), files, size))
    return found


# ---- filling the root
# ---------------------------------------------------------------------------

def copy_from(source, root=None, only=None, force=False, programs=False, fsps=None, log=lambda text: None):
    """Put under the root what make.libs at `source` has: the groups named in `only` (all by default), and the programs
    when `programs` says so (FSPS is looked for at `fsps`). A group that is all there is left as it is, unless
    `force`; make.libs is not changed."""
    source = Path(source).expanduser()
    if not source.is_dir():
        raise DataError('there is no directory %s: --from names make.libs, or --download brings the archive of the data published with michi2 (docs/models.md)'
                        % source)
    root = root_to_fill(root)
    wanted = _groups(only, programs)
    fsps = Path(fsps).expanduser() if fsps else Path(DEFAULT_FSPS).expanduser()
    for group in wanted:
        if group.present(root) and not force:
            log('%s is there: left as it is' % group.name)
            continue
        where = fsps if group.name == 'fsps_program' else source  # FSPS is not in make.libs: it is where it was installed
        count, missing = 0, []
        for entry in group.entries:
            plan = entry.plan(where)
            if plan is None:
                missing.append(str(entry.source))
                continue
            count += plan.put(root)
        if count:
            log('%s: %d files written to %s' % (group.name, count, root))
        if missing:
            log('%s: there is no %s in %s' % (group.name, ', '.join(missing), where))
    if any(group.name == 'radex' for group in wanted):
        _uniform_sphere_from(source, root, log)
    _runnable(root)


def download(url, root=None, sha256_of=None, log=lambda text: None):
    """Unpack under the root the archive at `url` -- the layout of the data, as `setup --from` makes it and `pack` writes
    it --, after checking that it hashes to `sha256_of` when that is said. Returns the number of files. A file:// address is
    as good as an http:// one. The README.md of the archive is written unless the root has one, which is the repository's."""
    root = root_to_fill(root)
    from ._radex import sha256
    log('Downloading %s' % url)
    with tempfile.TemporaryDirectory(prefix='michi2-setup-') as temporary:
        archive = Path(temporary) / 'downloaded'  # what it is, zip or tar, is read in it
        with urllib.request.urlopen(url, timeout=120) as stream, open(archive, 'wb') as out:
            shutil.copyfileobj(stream, out, 1 << 20)
        digest = sha256(archive)
        if sha256_of and digest != sha256_of.lower():
            raise DataError('%s hashes to %s, not to %s as --sha256 says: nothing is unpacked' % (url, digest, sha256_of))
        members = _members(archive)
        outside = sorted({name.split('/')[0] for _, name, _ in members} - set(LAYOUT) - {'README.md'})
        if outside:
            raise DataError('%s is not an archive of the data: it has %s in it, which is not one of %s' % (url, ', '.join(outside), ', '.join(LAYOUT)))
        kept = [(member, name, mode) for member, name, mode in members if name != 'README.md' or not (root / 'README.md').is_file()]
        log('%s: %d files, %s' % (url, len(members), digest))
        written = _Unpacked(archive, kept).put(root)
        _runnable(root)
        return written


def _files_under(where):
    """The files under a directory of the data, by their names from the root, sorted: not the hidden ones (a .DS_Store),
    nor what a run cut short."""
    found = []
    for directory, names, files in os.walk(where):
        names[:] = sorted(name for name in names if not name.startswith('.') and name != '__pycache__')
        for name in sorted(files):
            if not name.startswith('.') and not name.endswith(PARTIAL):
                found.append(Path(directory) / name)
    return found


def pack(archive, root=None, only=None, programs=False, log=lambda text: None):
    """Write the third-party data under the root into `archive` -- a .tar.gz or a .zip by its name --, as `download`
    unpacks it: the groups named in `only` (all by default), the programs when `programs` says so, and the README.md
    of the root when it has it. Only what is whole goes in: a group that is not all under the root is left out and said
    in `log`; no hidden file goes in. The same data give the same bytes, so the SHA-256 that is returned is one to
    publish. Returns (the SHA-256 of the archive, whether every group asked for went in)."""
    root = third_party_root() if root is None else root
    if root is None:
        raise DataError('there are no third-party data to pack: say where they are with $MICHI2_THIRD_PARTY, or fill them first (`michi2 makelib setup`)')
    archive = Path(archive)
    zipped, tarred = archive.name.endswith('.zip'), archive.name.endswith('.tar.gz')
    if not zipped and not tarred:
        raise DataError('%s: an archive of the data is a .tar.gz or a .zip, by its name' % archive)
    wanted, files, whole = _groups(only, programs), [], True
    for group in wanted:
        if not group.present(root):
            log('%s is not all under %s: not packed' % (group.name, root))
            whole = False
            continue
        files += [(path, path.relative_to(root).as_posix()) for path in _files_under(Path(root) / group.directory)]
    if (Path(root) / 'README.md').is_file():
        files.append((Path(root) / 'README.md', 'README.md'))
    if not files:
        raise DataError('there is nothing to pack under %s: none of the data asked for is all there' % root)
    partial = archive.with_name(archive.name + PARTIAL)  # what it is written as before it has its name
    partial.parent.mkdir(parents=True, exist_ok=True)
    try:
        if zipped:
            with zipfile.ZipFile(partial, 'w', zipfile.ZIP_DEFLATED) as zipped_archive:
                for path, name in files:
                    member = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))  # the same data, the same bytes
                    member.external_attr = (0o100755 if name in RUNNABLE or path.stat().st_mode & 0o111 else 0o100644) << 16
                    zipped_archive.writestr(member, path.read_bytes())
        else:
            with open(partial, 'wb') as out, gzip.GzipFile(filename='', mode='wb', fileobj=out, mtime=0) as squeezed, \
                    tarfile.open(fileobj=squeezed, mode='w', format=tarfile.GNU_FORMAT) as tar:
                for path, name in files:
                    with open(path, 'rb') as stream:  # what a file holds, were it a link: a link is refused on the way in
                        info = tar.gettarinfo(str(path), arcname=name)
                        info.type, info.linkname, info.uid, info.gid, info.uname, info.gname = tarfile.REGTYPE, '', 0, 0, '', ''
                        if name in RUNNABLE:
                            info.mode = 0o755  # what is to be run is that in the archive, whatever the file came with
                        tar.addfile(info, stream)
        os.replace(partial, archive)
    except BaseException:
        if partial.is_file():
            os.remove(partial)
        raise
    log('Packed %d files, %s, into %s' % (len(files), size_text(sum(path.stat().st_size for path, _ in files)), archive.resolve()))
    from ._radex import sha256
    return sha256(archive), whole


def size_text(size):
    """A number of bytes as it is read: 12 B, 4.1 kB, 3.9 MB, 2.80 GB."""
    if size < 1e3:
        return '%d B' % size
    if size < 1e6:
        return '%.1f kB' % (size / 1e3)
    if size < 1e9:
        return '%.1f MB' % (size / 1e6)
    return '%.2f GB' % (size / 1e9)


def root_to_fill(root=None):
    """Where `setup` writes: the root given, or -- $MICHI2_THIRD_PARTY, else `data/third_party/` of the checkout, else
    ~/.michi2/third_party -- made when it is not there."""
    if root is not None:
        root = Path(root).expanduser()
    else:
        said = os.environ.get('MICHI2_THIRD_PARTY')
        if said:
            root = Path(said).expanduser()
        else:
            from ..core import repository_root
            checkout = repository_root()
            root = checkout / 'data' / 'third_party' if checkout is not None else Path.home() / '.michi2' / 'third_party'
    root.mkdir(parents=True, exist_ok=True)
    return root


def _groups(only, programs):
    """The groups `only` names -- every one when it is None --, the programs when `programs` says so."""
    every = GROUPS + (PROGRAMS if programs else [])
    if only is None:
        return every
    unknown = [name for name in only if name not in NAMES]
    if unknown:
        raise DataError('--only: %s; not %s' % (', '.join(NAMES), ', '.join(unknown)))
    of_programs = [name for name in only if name in [group.name for group in PROGRAMS]]
    if not programs and of_programs:
        raise DataError('--only %s goes with --with-programs: the programs are not needed to make a library' % ', '.join(of_programs))
    return [group for group in every if group.name in only]
