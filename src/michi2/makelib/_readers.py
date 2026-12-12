"""Reading what the models left: a spectrum of BC03, a run of FSPS, a model of Draine and Li. Each reader gives arrays,
whatever the file is called; where the file is, is for the recipe (`_assemble.Recipe.file`)."""

from pathlib import Path

import numpy as np

from ._expression import RecipeError
from ._kernel import C_UM_GHZ

def _numbers(line):
    """The words of a line as numbers; None where one is not a number."""
    try:
        return [float(word) for word in line.split()]
    except ValueError:
        return None


def _rows(path, block=False):
    """The rows of a text file of a model as numbers: the lines whose words are all numbers. With `block`, the longest
    run of such lines that have at least three numbers on them -- the spectra of Draine & Li have numbers in their
    headers too."""
    try:
        text = Path(path).read_text()
    except OSError as error:
        raise RecipeError('cannot read %s: %s' % (path, error)) from None
    lines = text.split('\n')
    rows = [(_numbers(line) if line.split() and not line.lstrip().startswith('#') else []) for line in lines]
    if not block:
        found = [row for row in rows if row]
        bad = next((line for line, row in zip(lines, rows) if row is None), None)
        if bad is not None:
            raise RecipeError('%s: a line that is not numbers: %r' % (path, bad[:80]))
        if not found:
            raise RecipeError('%s: no numbers in it' % path)
        return np.array(found, dtype=float)
    best, here = [], []
    for number, row in enumerate(rows):
        if row is not None and len(row) >= 3:
            here.append(number)
        elif here:
            best, here = (here, []) if len(here) > len(best) else (best, [])
    if len(here) > len(best):
        best = here
    if not best:
        raise RecipeError('%s: no block of lines of numbers in it' % path)
    return np.array([rows[number] for number in best], dtype=float)


def read_bc03(path):
    """A spectrum of BC03 as its two columns give it: the wavelength in Angstrom, and lambda L_lambda in Lsun per Angstrom."""
    rows = _rows(path)
    if rows.shape[1] < 2:
        raise RecipeError('%s: a spectrum of BC03 has the wavelength and the flux on a line' % path)
    return rows[:, 0], rows[:, 1]


def bc03_lnu(wave_A, llambda_A):
    """Lsun per Hz of a spectrum of BC03: lambda L_lambda / nu, with the wavelength in um and nu in Hz."""
    wave_A, llambda_A = np.asarray(wave_A, dtype=float), np.asarray(llambda_A, dtype=float)
    return wave_A * llambda_A / (C_UM_GHZ / (wave_A / 1e4) * 1e9)


def read_fsps(path):
    """What a *.out.spec of FSPS gives: the wavelength in Angstrom, and for every age of it log10 of the age in yr,
    of the mass in Msun, of Lbol in Lsun and of the SFR in Msun/yr, and the spectrum in Lsun/Hz."""
    try:
        text = Path(path).read_text()
    except OSError as error:
        raise RecipeError('cannot read %s: %s' % (path, error)) from None
    lines = [line for line in text.split('\n') if line.strip() and not line.lstrip().startswith('#')]
    if not lines:
        raise RecipeError('%s: not the output of FSPS: no data in it' % path)
    try:
        ages, channels = (int(word) for word in lines[0].split()[:2])
    except (ValueError, IndexError):
        raise RecipeError('%s: not the output of FSPS: the first line of data says how many ages and wavelengths there are' % path) from None
    try:
        words = np.array(' '.join(lines[1:]).split(), dtype=float)
    except ValueError:
        raise RecipeError('%s: not the output of FSPS: a word of it is not a number' % path) from None
    if ages < 1 or channels < 3 or words.size != channels + ages * (4 + channels):
        raise RecipeError('%s: not the output of FSPS: it says %d ages and %d wavelengths, and has %d numbers where %d were expected'
                          % (path, ages, channels, words.size, channels + ages * (4 + channels)))
    wave = words[:channels]
    table = words[channels:].reshape(ages, 4 + channels)
    if np.any(np.diff(wave) <= 0):
        raise RecipeError('%s: the wavelengths of FSPS do not climb' % path)
    return {'wave_A': wave, 'log_age': table[:, 0], 'log_mass': table[:, 1], 'log_lbol': table[:, 2], 'log_sfr': table[:, 3],
            'spec': table[:, 4:]}



def read_dl07(path):
    """The emission per H nucleon of a model of Draine and Li as a file of theirs gives it: (the wavelength in um,
    nu dP/dnu in erg/s/H), the wavelength climbing."""
    rows = _rows(path, block=True)
    order = np.argsort(rows[:, 0], kind='stable')
    return rows[order, 0], rows[order, 1]
