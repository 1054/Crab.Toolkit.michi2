"""`michi2 makelib setup`: the third-party data put where the kinds of library read them (makelib, step 1) -- copied
of a make.libs what the libraries read and nothing of what the runs left, or unpacked from the archive downloaded by
its link; where the data are looked for; that the recipes read them there by default. A make.libs in little stands
in for the real one: the files it has are those `setup` reads, where the real one has them, and some it must leave."""

import hashlib
import io
import os
import subprocess
import tarfile
import zipfile
from pathlib import Path

import pytest

from michi2 import makelib
from michi2.cli import main
from michi2.makelib import _lvg, _third_party as data
from michi2.makelib._expression import RecipeError

from test_makelib_sed import write_mullaney

RAD = 'make_lib_LVG/01_RadiativeTransferCode/RADEX'
SED = 'make_lib_SED/01_SED_Models'
LIB = 'make_lib_SED/02_Make_Lib_SED'
KINDS = [group.name for group in data.GROUPS]
PROGRAMS = [group.name for group in data.PROGRAMS]
# what setup puts under the root, by the make.libs in little
WANTED = ['radex/bin/radex', 'radex/bin_linux/radex_LVG', 'radex/bin_mac/libgfortran.5.dylib', 'radex/bin_mac/radex_LVG',
          'radex/bin_mac/radex_uniform_sphere', 'radex/data/catom.dat', 'radex/data/co.dat', 'radex/src/radex.inc',
          'bc03/out_constant_SFH_age_and_mass_tot.txt'] + ['bc03/out_constant_SFH_wave_flux_at_%s.txt' % age for age in
                                                          ('100Myr', '200Myr', '300Myr', '400Myr', '500Myr', '600Myr', '700Myr', '800Myr', '900Myr', '1Gyr', '2Myr', '4Myr')]
WANTED += ['fsps/README.txt', 'fsps/ssp/README', 'fsps/ssp/SSP_Padova_BaSeL_Chabrier_Z0.0096.out.spec', 'fsps/ssp/SSP_Padova_BaSeL_Chabrier_Z0.0190.out.spec',
           'fsps/csp/Z_EQ_1.0_Zsun_tau_varying/ReadMe.txt']
WANTED += ['fsps/csp/Z_EQ_1.0_Zsun_tau_varying/CSP_tau%s.out.spec' % tau for tau in ('0.1', '0.2', '0.3', '0.4', '0.5', '0.6', '0.7', '0.8', '0.9', '1.0', '1.1', '1.2', '1.3', '1.4', '1.5')]
WANTED += ['dl07/U0.10/U0.10_1e6_MW3.1_00.txt', 'dl07/U25.0/U25.0_1e6_MW3.1_60.txt', 'dl07/README.txt',
           'dl14/U0.100_0.100_MW3.1_000/spec_1.0.dat', 'dl14/U50.00_1e7_MW3.1_100/spec_2.0.dat', 'mullaney/Mullaney_AGN_table3.txt',
           'siebenmorgen/R0300_Vc015_Ac0000_Ad0000.th1', 'siebenmorgen/R1545_Vc777_Ac0450_Ad1000.th9', 'hfls3/sed_z101_U101_radio.Riechers.txt']
EXECUTABLES = ['radex/bin/radex', 'radex/bin_mac/radex_LVG', 'radex/bin_mac/radex_uniform_sphere', 'radex/bin_linux/radex_LVG']
WANTED.sort()


def put(root, name, text='the file\n', mode=None):
    """A file under `root`, with the lines `text` says."""
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    if mode is not None:
        os.chmod(path, mode)
    return path


def zipped(path, files):
    """A zip archive at `path` with `files` in it ({name: text})."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path, 'w') as archive:
        for name, text in files.items():
            archive.writestr(name, text)
    return path


def tarred(path, files, link=None):
    """A compressed tar archive at `path` with `files` in it ({name: text}), and a link to /bin/sh named `link`."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(path, 'w:gz') as archive:
        for name, text in files.items():
            member = tarfile.TarInfo(name)
            member.size = len(text.encode())
            archive.addfile(member, io.BytesIO(text.encode()))
        if link:
            member = tarfile.TarInfo(link)
            member.type, member.linkname = tarfile.SYMTYPE, '/bin/sh'
            archive.addfile(member)
    return path


def under(root):
    """The files under a directory, by their names from it."""
    return sorted(str(path.relative_to(root)) for path in root.rglob('*') if path.is_file())


@pytest.fixture
def make_libs(tmp_path):
    """A make.libs in little: what the eight groups read, where the real make.libs has it, and what is to be left."""
    source = tmp_path / 'make.libs'
    put(source, RAD + '/bin/radex', 'the arm64 Mac\n', 0o755)
    put(source, RAD + '/bin_mac/radex_LVG', 'the x86_64 Mac\n', 0o755)
    put(source, RAD + '/bin_mac/radex_uniform_sphere', 'the x86_64 Mac, a sphere\n', 0o755)
    put(source, RAD + '/bin_mac/libgfortran.5.dylib', 'a library\n')
    put(source, RAD + '/bin_linux/radex_LVG', 'Linux\n')  # as in the real make.libs: the bit to be run with is lost there
    put(source, RAD + '/src/radex.inc', '      parameter (method = 2)\n')
    put(source, RAD + '/data/co.dat', 'CO\n')
    put(source, RAD + '/data/catom.dat', 'C I\n')
    zipped(source / LIB / 'BC03_Constant_SFH_at_multiple_ages/BC03_output_files.zip',
           dict.fromkeys(['out_constant_SFH_age_and_mass_tot.txt'] + ['out_constant_SFH_wave_flux_at_%s.txt' % age for age in
                                                                       ('2Myr', '4Myr', '100Myr', '200Myr', '300Myr', '400Myr', '500Myr', '600Myr', '700Myr', '800Myr', '900Myr', '1Gyr')],
                         'a spectrum\n'))
    put(source, SED + '/FSPS/README.txt', 'Flexible Stellar Population Synthesis\n')
    put(source, SED + '/FSPS/fsps_csp/Z_EQ_1.0_Zsun_tau_varying/ReadMe.txt', 'what FSPS printed\n')
    for step in range(1, 16):
        put(source, SED + '/FSPS/fsps_csp/Z_EQ_1.0_Zsun_tau_varying/CSP_tau%.1f.out.spec' % (step / 10), 'a spectrum\n')
    tarred(source / SED / 'FSPS/fsps_ssp/SSP_Padova_BaSeL_Chabrier_allZ.tar.gz',
           {'SSP_Padova_BaSeL_Chabrier_Z0.0190.out.spec': 'a population\n', 'SSP_Padova_BaSeL_Chabrier_Z0.0096.out.spec': 'a population\n'})
    put(source, SED + '/FSPS/fsps_ssp/README', 'the simple populations of FSPS\n')
    tarred(source / SED / 'DL07/DL07spec.tgz', {'U0.10/U0.10_1e6_MW3.1_00.txt': 'dust\n', 'U25.0/U25.0_1e6_MW3.1_60.txt': 'dust\n', 'README.txt': 'the files of Draine and Li\n'})
    put(source, SED + '/DL07_2014_updates/dl2014/U0.100_0.100_MW3.1_000/spec_1.0.dat', 'dust\n')
    put(source, SED + '/DL07_2014_updates/dl2014/U50.00_1e7_MW3.1_100/spec_2.0.dat', 'dust\n')
    put(source, SED + '/MullaneyAGNspec/Mullaney_AGN_table3.txt', 'the table\n')
    zipped(source / SED / 'AGN_Siebenmorgen/agnsed.zip', {'R0300_Vc015_Ac0000_Ad0000.th1': 'a torus\n', 'R1545_Vc777_Ac0450_Ad1000.th9': 'a torus\n'})
    put(source, LIB + '/HFLS-3_SB_Template/sed_z101_U101_radio.Riechers.txt', 'a starburst\n')
    # what the runs left, what no library reads, and what was not to go out
    left = [put(source, RAD + '/' + name, 'left\n') for name in ('out/co_t5_n2.inp', 'out/co_t5_n2.out', 'inp/one.inp', 'radex.log', 'lib.lvg',
                                                                  'bin_mac/radex_LVG_debug', 'bin_mac/radex.exe__', 'bin_mac/radex.log', 'bin/.DS_Store',
                                                                  'refer/radex_manual.pdf', 'RADMC3D/radmc3d')]
    left += [put(source, SED + '/' + name, 'left\n') for name in ('FSPS/fsps_csp/Z_EQ_1.0_Zsun_tau_varying/CSP_tau0.1.out.mags', 'FSPS/fsps_csp/Z_EQ_1.0_Zsun/output_wave_fluxes.dat',
                                                                   'DL07/DL07spec.ReadMe.txt', 'DL07_2014_updates/dl2014.tar.gz', 'MullaneyAGNspec/Mullaney_AGN_table3.ascii.txt',
                                                                   'AGN_Siebenmorgen/Paper_0412023.pdf')]
    left.append(put(source, LIB + '/HFLS-3_SB_Template/lib.HFLS-3_SB.SED', 'a library that was made\n'))
    return source, under(source)


def there(root):
    """{the name of a group: whether it is all under `root`}."""
    return {group.name: all((root / name).exists() for name in group.probe) for group in data.GROUPS + data.PROGRAMS}


# ---- copied of make.libs

def test_setup_copies_what_the_libraries_read_and_leaves_the_rest(tmp_path, make_libs, capsys):
    source, before = make_libs
    root = tmp_path / 'data' / 'third_party'
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(root)]) == 0
    assert under(root) == WANTED
    assert all(os.access(root / name, os.X_OK) for name in EXECUTABLES)  # the RADEX of Linux had the bit lost in make.libs
    assert not any(os.access(root / name, os.X_OK) for name in WANTED if not name.startswith('radex/bin'))  # what an archive holds is data, to be read
    assert under(source) == before and not os.access(source / RAD / 'bin_linux/radex_LVG', os.X_OK)  # make.libs is not changed
    assert there(root) == dict.fromkeys(KINDS, True) | dict.fromkeys(PROGRAMS, False)
    printed = capsys.readouterr().out
    assert 'The third-party data, in %s:' % root in printed
    for name in KINDS:
        assert '\n%-16s' % name in printed and 'yes' in [line for line in printed.split('\n') if line.startswith(name + ' ')][0]
    assert 'Not there:' not in printed


def test_what_is_there_is_left_as_it_is_unless_force(tmp_path, make_libs, capsys):
    source, _ = make_libs
    root = tmp_path / 'third_party'
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(root)]) == 0
    (root / 'mullaney/Mullaney_AGN_table3.txt').write_text('changed by hand\n')
    os.remove(root / 'hfls3/sed_z101_U101_radio.Riechers.txt')
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(root)]) == 0
    printed = capsys.readouterr().out.split('\n')
    assert 'mullaney is there: left as it is' in printed and 'hfls3: 1 files written to %s' % root in printed
    assert (root / 'mullaney/Mullaney_AGN_table3.txt').read_text() == 'changed by hand\n' and under(root) == WANTED
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(root), '--force']) == 0
    assert (root / 'mullaney/Mullaney_AGN_table3.txt').read_text() == 'the table\n' and under(root) == WANTED


def test_only_some_of_the_data(tmp_path, make_libs, capsys):
    source, _ = make_libs
    root = tmp_path / 'third_party'
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(root), '--only', 'hfls3,radex']) == 1
    assert under(root) == [name for name in WANTED if name.startswith(('radex/', 'hfls3/'))]
    printed = capsys.readouterr().out
    assert 'Not there: bc03, fsps, dl07, dl14, mullaney, siebenmorgen.' in printed and '--from DIR' in printed and '`michi2 makelib setup --download` unpacks the archive of the data published with michi2' in printed
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(root), '--only', 'bc03_program']) == 1  # a program is not asked for without --with-programs
    assert '--only bc03_program goes with --with-programs' in capsys.readouterr().err


def test_the_published_archive_is_what_download_takes_with_no_link(tmp_path, monkeypatch):
    """`--download` with no link takes the archive of the data published with michi2 and checks the SHA-256 it is known by;
    with a link, the digest is checked only when said. The link and the digest are written in docs/models.md and in the
    README of the data: the same as the code has."""
    taken = []

    def download(url, root=None, sha256_of=None, log=lambda text: None):
        taken.append((url, sha256_of))
        return 0

    monkeypatch.setattr(data, 'download', download)
    assert main(['makelib', 'setup', '--download', '--into', str(tmp_path / 'a')]) == 1  # 1: nothing was brought
    assert taken == [(data.PUBLISHED, data.PUBLISHED_SHA256)]
    assert main(['makelib', 'setup', '--download', 'http://somewhere-else.invalid/data.tar.gz', '--into', str(tmp_path / 'a')]) == 1
    assert taken[-1] == ('http://somewhere-else.invalid/data.tar.gz', None)
    assert main(['makelib', 'setup', '--download', '--sha256', 'f' * 64, '--into', str(tmp_path / 'a')]) == 1
    assert taken[-1] == (data.PUBLISHED, 'f' * 64)
    assert data.PUBLISHED.startswith('https://cosmos.ac.cn/michi2/michi2-third-party-') and data.PUBLISHED.endswith('.tar.gz')
    assert len(data.PUBLISHED_SHA256) == 64 and data.PUBLISHED_SHA256 == data.PUBLISHED_SHA256.lower()
    repo = Path(data.__file__).resolve().parents[3]
    page = (repo / 'docs' / 'models.md').read_text()
    assert data.PUBLISHED in page and page.count(data.PUBLISHED_SHA256) == 1
    assert 'https://cosmos.ac.cn/michi2/michi2-libraries-2026-12-13.tar.gz' in page
    assert page.count('cc2a8895e69fadc11f314cd5657d5cd4d675d36eb299049c4aa7dc40bcd25074') == 1
    readme = (repo / 'data' / 'third_party' / 'README.md').read_text()
    assert data.PUBLISHED in readme and data.PUBLISHED_SHA256 in readme


def test_a_make_libs_that_is_not_there(tmp_path, make_libs, capsys):
    source, _ = make_libs
    root = tmp_path / 'third_party'
    assert main(['makelib', 'setup', '--from', str(tmp_path / 'nowhere'), '--into', str(root)]) == 1
    assert ('there is no directory %s: --from names make.libs, or --download brings the archive of the data published with michi2 (docs/models.md)'
            % (tmp_path / 'nowhere')) in capsys.readouterr().err
    assert under(root) == []  # and nothing of what is wanted is in an empty make.libs
    (tmp_path / 'empty').mkdir()
    assert main(['makelib', 'setup', '--from', str(tmp_path / 'empty'), '--into', str(root)]) == 1
    printed = capsys.readouterr().out
    assert under(root) == [] and all('%s: there is no %s' % (group.name, group.entries[0].source) in printed for group in data.GROUPS)
    assert printed.count(' in %s\n' % (tmp_path / 'empty')) == len(data.GROUPS)
    assert 'Not there: %s.' % ', '.join(KINDS) in printed
    assert main(['makelib', 'setup', '--sha256', 'abc']) == 1 and '--sha256 says what the archive of --download must hash to: give --download too' in capsys.readouterr().err
    with pytest.raises(SystemExit) as stopped:
        main(['makelib', 'setup', '--only', 'radex,nowhere'])
    assert stopped.value.code == 2 and 'comma-separated, among %s; not radex,nowhere' % ', '.join(KINDS + PROGRAMS) in capsys.readouterr().err


def test_the_programs_only_when_asked_for(tmp_path, make_libs, capsys):
    source, _ = make_libs
    put(source, SED + '/BC03/bc03/src/csp_galaxev', 'the code\n', 0o755)
    put(source, SED + '/BC03/bc03/src/csp_galaxev.f', 'the source\n')
    put(source, SED + '/BC03/bc03/models/Padova1994/chabrier/bc2003_lr_BaSeL_m62_chab_ssp.ised', 'a model\n')
    put(source, SED + '/BC03/bc03/inputfile', 'what was run\n')
    put(source, SED + '/BC03/bc03/rungalaxev.sh', 'how it was run\n')
    put(source, SED + '/BC03/bc03/out/x', 'what the run left\n')
    put(source, SED + '/BC03/bc03/src_20231130_backup.zip', 'a copy kept\n')
    put(source, SED + '/BC03/bc03_Updated_version_2016/x', 'the other version\n')
    fsps = tmp_path / 'fsps'
    put(fsps, 'src/autosps.exe', 'the code\n', 0o755)
    put(fsps, 'src/autosps.o', 'what building left\n')
    put(fsps, 'ISOCHRONES/padova/isoc_z0.0190.dat', 'an isochrone\n')
    put(fsps, 'SPECTRA/BaSeL/x', 'a spectrum\n')
    put(fsps, 'LICENSE', 'the terms\n')
    put(fsps, 'OUTPUTS/CSP.out.spec', 'what a run left\n')
    put(fsps, '.DS_Store', 'left\n')
    root = tmp_path / 'third_party'
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(root), '--with-programs', '--fsps', str(fsps)]) == 0
    assert under(root) == sorted(WANTED + ['bc03/program/inputfile', 'bc03/program/rungalaxev.sh', 'bc03/program/src/csp_galaxev', 'bc03/program/src/csp_galaxev.f',
                                           'bc03/program/models/Padova1994/chabrier/bc2003_lr_BaSeL_m62_chab_ssp.ised',
                                           'fsps/program/LICENSE', 'fsps/program/src/autosps.exe', 'fsps/program/src/autosps.o', 'fsps/program/ISOCHRONES/padova/isoc_z0.0190.dat',
                                           'fsps/program/SPECTRA/BaSeL/x'])
    assert there(root) == dict.fromkeys(KINDS + PROGRAMS, True) and os.access(root / 'bc03/program/src/csp_galaxev', os.X_OK)
    printed = capsys.readouterr().out
    assert [line for line in printed.split('\n') if line.startswith('fsps_program ')][0].endswith(' -- not needed to make a library')
    # FSPS where it is not: said so, and the rest is there
    root = tmp_path / 'elsewhere'
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(root), '--with-programs', '--fsps', str(tmp_path / 'no-fsps')]) == 0
    printed = capsys.readouterr().out
    assert 'fsps_program: there is no . in %s' % (tmp_path / 'no-fsps') in printed and not (root / 'fsps/program').exists() and (root / 'bc03/program').is_dir()


# ---- downloaded

def archive_of(root, name):
    """An archive of what is under `root`: the layout of the data, as a .zip or a .tar.gz by the name."""
    if name.endswith('.zip'):
        with zipfile.ZipFile(root.parent / name, 'w') as archive:
            for path in sorted(root.rglob('*')):
                if path.is_file():
                    archive.write(path, str(path.relative_to(root)))
    else:
        with tarfile.open(root.parent / name, 'w:gz') as archive:
            for path in sorted(root.rglob('*')):
                if path.is_file():
                    archive.add(path, str(path.relative_to(root)))
    return root.parent / name


@pytest.mark.parametrize('name', ['data.zip', 'data.tar.gz'])
def test_the_archive_of_the_data_is_unpacked_after_its_digest_is_checked(tmp_path, make_libs, capsys, name):
    source, _ = make_libs
    filled = tmp_path / 'filled'
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(filled)]) == 0
    archive = archive_of(filled, name)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    root = tmp_path / 'third_party'
    address = archive.as_uri()
    assert main(['makelib', 'setup', '--download', address, '--into', str(root), '--sha256', digest.upper()]) == 0
    assert under(root) == WANTED and all(os.access(root / file, os.X_OK) for file in EXECUTABLES)
    assert 'Not there:' not in capsys.readouterr().out
    other = tmp_path / 'other'
    assert main(['makelib', 'setup', '--download', address, '--into', str(other)]) == 0 and under(other) == WANTED  # the digest not said: not checked
    wrong = tmp_path / 'wrong'
    assert main(['makelib', 'setup', '--download', address, '--into', str(wrong), '--sha256', '0' * 64]) == 1
    assert '%s hashes to %s, not to %s as --sha256 says: nothing is unpacked' % (address, digest, '0' * 64) in capsys.readouterr().err
    assert under(wrong) == []


@pytest.mark.parametrize('files, said', [
    ({'lib/other.SED': 'a library\n'}, 'it has lib in it, which is not one of'),
    ({'radex/data/co.dat': 'x\n', '../outside.txt': 'x\n'}, '../outside.txt in it would not be unpacked under the directory of the data'),
    ({'/etc/michi2': 'x\n'}, '/etc/michi2 in it would not be unpacked under the directory of the data'),
    ({'C:\\outside.txt': 'x\n'}, 'outside.txt in it would not be unpacked under the directory of the data'),
    ({'mullaney/../../outside.txt': 'x\n'}, 'would not be unpacked under the directory of the data'),
])
def test_an_archive_that_is_not_of_the_data_is_refused(tmp_path, capsys, files, said):
    """An archive comes from outside: what is not the layout of the data is refused, and nothing is written."""
    root = tmp_path / 'third_party'
    archive = zipped(tmp_path / 'data.zip', files)
    assert main(['makelib', 'setup', '--download', archive.as_uri(), '--into', str(root)]) == 1
    assert said in capsys.readouterr().err and under(root) == []
    # a part of the layout is the layout: it goes where it belongs, and the rest is said to be not there
    part = zipped(tmp_path / 'part.zip', {'radex/data/co.dat': 'CO\n', 'README.md': 'the page of the directory\n'})
    assert main(['makelib', 'setup', '--download', part.as_uri(), '--into', str(root)]) == 1
    assert under(root) == ['README.md', 'radex/data/co.dat'] and 'Not there: %s.' % ', '.join(KINDS) in capsys.readouterr().out


def test_an_archive_with_a_link_in_it_is_refused(tmp_path, capsys):
    root = tmp_path / 'third_party'
    archive = tarred(tmp_path / 'data.tar.gz', {'radex/data/co.dat': 'x\n'}, link='radex/bin/radex')
    assert main(['makelib', 'setup', '--download', archive.as_uri(), '--into', str(root)]) == 1
    assert 'radex/bin/radex in it is not a file' in capsys.readouterr().err and under(root) == []
    plain = put(tmp_path, 'data.tgz', 'not an archive at all\n')
    assert main(['makelib', 'setup', '--download', plain.as_uri(), '--into', str(root)]) == 1
    assert 'is neither a zip archive nor a tar one' in capsys.readouterr().err


# ---- packed again

def test_the_data_are_packed_as_download_unpacks_them(tmp_path, make_libs, capsys, monkeypatch):
    """`setup --pack` writes what is under the root into an archive that `--download` unpacks: the layout, with the
    README.md of the root, without what is hidden or was cut short or is not of the layout; the same data give the
    same bytes, so the SHA-256 printed is one to publish. A group that is not all there is left out and said. The
    README.md of an archive is not written over one that is under the root: in a checkout it is the repository's."""
    source, _ = make_libs
    filled = tmp_path / 'filled'
    assert main(['makelib', 'setup', '--from', str(source), '--into', str(filled)]) == 0
    put(filled, 'README.md', '# the data\n')
    for left in ('radex/.DS_Store', 'radex/data/co.dat' + data.PARTIAL, 'radex/data/.hidden.dat', 'not-of-the-layout.txt'):
        put(filled, left)
    monkeypatch.setattr(data, 'third_party_root', lambda: filled)
    archive = tmp_path / 'data.tar.gz'
    assert main(['makelib', 'setup', '--pack', str(archive)]) == 0
    printed = capsys.readouterr().out
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    assert 'Packed %d files' % (len(WANTED) + 1) in printed and 'SHA-256 of %s: %s' % (archive, digest) in printed
    assert '`michi2 makelib setup --download URL --sha256 %s` unpacks it' % digest in printed
    with tarfile.open(archive) as tar:
        assert sorted(tar.getnames()) == sorted(WANTED + ['README.md'])
    again = tmp_path / 'again.tar.gz'
    assert main(['makelib', 'setup', '--pack', str(again)]) == 0 and again.read_bytes() == archive.read_bytes()  # the same data, the same bytes
    capsys.readouterr()
    root = tmp_path / 'third_party'
    assert main(['makelib', 'setup', '--download', archive.as_uri(), '--into', str(root), '--sha256', digest]) == 0
    assert under(root) == sorted(WANTED + ['README.md']) and all(os.access(root / file, os.X_OK) for file in EXECUTABLES)
    assert (root / 'README.md').read_text() == '# the data\n' and 'Not there:' not in capsys.readouterr().out
    keep = tmp_path / 'keep'
    put(keep, 'README.md', '# the page of the repository\n')
    assert main(['makelib', 'setup', '--download', archive.as_uri(), '--into', str(keep)]) == 0
    assert (keep / 'README.md').read_text() == '# the page of the repository\n' and under(keep) == sorted(WANTED + ['README.md'])
    capsys.readouterr()
    # some of the data, in a zip
    of_radex = sorted([name for name in WANTED if name.startswith('radex/')] + ['README.md'])
    zipped_archive = tmp_path / 'radex.zip'
    assert main(['makelib', 'setup', '--pack', str(zipped_archive), '--only', 'radex']) == 0 and capsys.readouterr().out.count('SHA-256 of') == 1
    unzipped = tmp_path / 'unzipped'
    digest = hashlib.sha256(zipped_archive.read_bytes()).hexdigest()
    assert main(['makelib', 'setup', '--download', zipped_archive.as_uri(), '--into', str(unzipped), '--sha256', digest.upper()]) == 1  # the other data are not there
    assert under(unzipped) == of_radex and all(os.access(unzipped / file, os.X_OK) for file in EXECUTABLES)
    # a group that is not all under the root is left out, and said
    (filled / 'dl07/U0.10/U0.10_1e6_MW3.1_00.txt').unlink()
    rest = tmp_path / 'rest.tar.gz'
    assert main(['makelib', 'setup', '--pack', str(rest)]) == 1 and 'dl07 is not all under %s: not packed' % filled in capsys.readouterr().out
    with tarfile.open(rest) as tar:
        assert sorted(tar.getnames()) == sorted([name for name in WANTED if not name.startswith('dl07/')] + ['README.md'])
    # what is refused, and that a packing that fails leaves the archive that was there as it was
    named = tmp_path / 'data.tar'
    with pytest.raises(data.DataError, match='an archive of the data is a .tar.gz or a .zip, by its name'):
        data.pack(named, root=filled)
    assert not named.exists() and not named.with_name(named.name + data.PARTIAL).exists()

    def refuse(self, info, stream=None):
        raise OSError('the disk is full')

    monkeypatch.setattr(tarfile.TarFile, 'addfile', refuse)
    broken = put(tmp_path, 'broken.tar.gz', 'the archive that was there\n')
    with pytest.raises(OSError, match='the disk is full'):
        data.pack(broken, root=filled)
    assert broken.read_text() == 'the archive that was there\n' and not broken.with_name(broken.name + data.PARTIAL).exists()
    monkeypatch.setattr(data, 'third_party_root', lambda: None)
    with pytest.raises(data.DataError, match='there are no third-party data to pack'):
        data.pack(tmp_path / 'none.tar.gz')
    assert main(['makelib', 'setup', '--pack', str(tmp_path / 'x.tar.gz'), '--download', 'http://nowhere']) == 1
    assert '--pack writes the data that are there into an archive: it goes with none of --from, --download and --sha256' in capsys.readouterr().err


# ---- where the data are, and that the recipes read them there

def test_where_the_data_are_looked_for(tmp_path, monkeypatch):
    checkout, home = tmp_path / 'checkout', tmp_path / 'home'
    assert data._root(None, None, home) is None
    (checkout / 'data' / 'third_party').mkdir(parents=True)
    assert data._root(None, checkout, home) == checkout / 'data' / 'third_party'  # of a checkout first
    (home / '.michi2' / 'third_party').mkdir(parents=True)
    assert data._root(None, None, home) == home / '.michi2' / 'third_party'  # of an installed package
    assert data._root('~/said', checkout, home) == Path.home() / 'said'  # what the variable says, as it is named
    monkeypatch.setattr('michi2.core.repository_root', lambda: checkout)
    monkeypatch.setenv('MICHI2_THIRD_PARTY', str(tmp_path / 'said'))
    assert data.root_to_fill() == tmp_path / 'said' and (tmp_path / 'said').is_dir()  # setup writes where it is told, and makes it
    monkeypatch.delenv('MICHI2_THIRD_PARTY')
    assert data.root_to_fill() == checkout / 'data' / 'third_party' and (checkout / 'data' / 'third_party').is_dir()  # made, not looked for
    monkeypatch.setattr('michi2.core.repository_root', lambda: None)
    monkeypatch.setattr(Path, 'home', classmethod(lambda cls: home))
    assert data.root_to_fill() == home / '.michi2' / 'third_party'
    assert data.root_to_fill(tmp_path / 'given') == tmp_path / 'given'


def test_the_radex_of_the_data_by_the_machine(tmp_path, monkeypatch):
    root = tmp_path / 'third_party'
    assert data.radex_executable(root) is None and data.radex_data(root) is None
    for name in ('bin/radex', 'bin_mac/radex_LVG', 'bin_mac/radex_uniform_sphere', 'bin_linux/radex_LVG'):
        put(root, 'radex/' + name, 'x\n', 0o755)
    put(root, 'radex/data/co.dat', 'CO\n')
    for system, machine, wanted in (('Darwin', 'arm64', 'bin/radex'), ('Darwin', 'x86_64', 'bin_mac/radex_LVG'), ('Linux', 'x86_64', 'bin_linux/radex_LVG')):
        monkeypatch.setattr(data.platform, 'system', lambda system=system: system)
        monkeypatch.setattr(data.platform, 'machine', lambda machine=machine: machine)
        assert data.radex_executable(root) == str(root / 'radex' / wanted) and data.radex_data(root) == str(root / 'radex/data')
    monkeypatch.setattr(data.platform, 'machine', lambda: 'aarch64')
    assert data.radex_executable(root) is None
    monkeypatch.setattr(data.platform, 'system', lambda: 'Darwin')
    monkeypatch.setattr(data.platform, 'machine', lambda: 'arm64')
    os.chmod(root / 'radex/bin/radex', 0o644)
    assert data.radex_executable(root) == str(root / 'radex/bin_mac/radex_LVG')  # one that cannot be run is not taken
    assert data.radex_executable(None) is None and data.radex_data(None) is None
    assert data.size_text(12) == '12 B' and data.size_text(4100) == '4.1 kB' and data.size_text(3.9e6) == '3.9 MB' and data.size_text(2.8e9) == '2.80 GB'


def test_the_recipes_read_the_third_party_data_by_default(tmp_path, monkeypatch, capsys):
    for variable in ('MICHI2_SED_MODELS', 'MICHI2_RADEX', 'MICHI2_RADEX_DATA', 'MICHI2_THIRD_PARTY'):
        monkeypatch.delenv(variable, raising=False)
    root = tmp_path / 'third_party'
    root.mkdir()
    assert main(['makelib', 'mullaney_agn', '--out', str(tmp_path / 'no'), '--formats', 'ascii']) == 1  # no data anywhere: said, with the way out
    assert 'there is no directory of the models: say --models DIR, set MICHI2_SED_MODELS, put `models:` in the recipe, or run `michi2 makelib setup`' in capsys.readouterr().err
    monkeypatch.setattr(data, 'third_party_root', lambda: root)
    assert main(['makelib', 'mullaney_agn', '--out', str(tmp_path / 'no'), '--formats', 'ascii']) == 1  # the data are there, but not what it reads
    assert 'table: there is no file %s (`michi2 makelib setup` puts the third-party data there)' % (root / 'mullaney/Mullaney_AGN_table3.txt') in capsys.readouterr().err
    write_mullaney(root)  # mullaney/Mullaney_AGN_table3.txt under it
    assert main(['makelib', 'mullaney_agn', '--out', str(tmp_path / 'yes'), '--formats', 'ascii']) == 0
    header = (tmp_path / 'yes' / 'lib.MullaneyAGN.SED').read_text()
    assert 'INPUTSHA = %s mullaney/Mullaney_AGN_table3.txt' % hashlib.sha256((root / 'mullaney/Mullaney_AGN_table3.txt').read_bytes()).hexdigest() in header
    # RADEX and its molecular data: of the data, unless said otherwise
    recipe = makelib.load(Path(makelib.__file__).parent / 'presets/lvg/co_ci.yaml')[0]
    with pytest.raises(RecipeError, match='there is no RADEX to run: say --radex PATH, set MICHI2_RADEX, put `radex:` in the recipe, or run `michi2 makelib setup`'):
        _lvg.radex_to_run(recipe)
    monkeypatch.setattr(data.platform, 'system', lambda: 'Darwin')  # the RADEX put below is the one of a Mac on arm64: looked for there
    monkeypatch.setattr(data.platform, 'machine', lambda: 'arm64')
    put(root, 'radex/bin/radex', 'x\n', 0o755)
    with pytest.raises(RecipeError, match='there are no files of molecular data for RADEX: say --data-dir PATH, set MICHI2_RADEX_DATA, or run `michi2 makelib setup`'):
        _lvg.radex_to_run(recipe)  # none next to it, none in the data
    put(root, 'radex/data/co.dat', 'CO\n')
    assert _lvg.radex_to_run(recipe) == (str(root / 'radex/bin/radex'), str(root / 'radex/data'))
    monkeypatch.setenv('MICHI2_RADEX', str(put(tmp_path, 'elsewhere/bin/radex', 'x\n', 0o755)))
    assert _lvg.radex_to_run(recipe) == (str(tmp_path / 'elsewhere/bin/radex'), str(root / 'radex/data'))  # its data are not next to it
    put(tmp_path, 'elsewhere/data/co.dat', 'CO\n')
    executable, found = _lvg.radex_to_run(recipe)
    assert executable == str(tmp_path / 'elsewhere/bin/radex') and os.path.samefile(found, tmp_path / 'elsewhere/data')  # ../data next to it
    assert _lvg.radex_to_run(recipe, str(tmp_path / 'elsewhere/bin/radex'), str(tmp_path / 'said')) == (str(tmp_path / 'elsewhere/bin/radex'), str(tmp_path / 'said'))


def test_the_data_directory_is_not_in_the_repository():
    """`.gitignore` keeps all of `data/third_party/` out but its README."""
    root = Path(data.__file__).resolve().parents[3]
    for name, ignored in (('data/third_party/radex/bin/radex', True), ('data/third_party/dl14', True), ('data/third_party/README.md', False)):
        done = subprocess.run(['git', 'check-ignore', '-q', name], cwd=root, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        assert (done.returncode == 0) == ignored, name
