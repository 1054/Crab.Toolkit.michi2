"""A RADEX for the tests of michi2.makelib (tests/test_makelib.py copies it
and makes it executable): it reads the twelve lines RADEX reads, and writes
an output file in the form RADEX writes it.

What it does is told by the kinetic temperature it is given, when that is a
negative whole number: -1 it ends with the code 3; -2 it writes no output
file; -3 it does not converge; -4 it fails the first time an output file is
asked of it and works the next time; -5 it prints no line; -6 it numbers a
line with something that is not a J. Otherwise it gives lines set by what it
was given, so that two runs given the same give the same.
"""

import math
import os
import sys


def line(j_up, j_low, tkin, densities, column, width):
    """A line of the output: what it says comes from what RADEX was given."""
    excitation = tkin * (1.0 - 1.0 / (j_up + 2))
    tau = 1e-19 * column / (j_up + 1.0)
    trj = 1e-3 * tkin / (j_up + 1.0) * (1.0 - math.exp(-tau)) * densities[0] / (densities[0] + 100.0)
    return (j_up, j_low, 5.5 * j_up, 100.0 + 15.0 * j_up, 3e6 / (100.0 + 15.0 * j_up), excitation, tau, trj,
            0.5 / (j_up + 1.0), 0.4, 1.0645 * width * trj, 2e-5 * trj)


def main():
    given = sys.stdin.read().split('\n')
    data, output = given[0], given[1]
    tkin = float(given[3])
    partners = int(given[4])
    densities = [float(given[6 + 2 * i]) for i in range(partners)]
    tbg, column, width = (float(given[5 + 2 * partners + i]) for i in range(3))
    print('Welcome to the RADEX of the tests. T_kin %g, column %g' % (tkin, column))
    if not os.path.isfile(data):
        print('Error opening molecular data file')
        return 4
    wish = int(round(-tkin)) if tkin < 0 and float(tkin).is_integer() else 0
    if wish == 1:
        print('Error: something is the matter')
        return 3
    if wish == 2:
        return 0
    if wish == 4 and not os.path.exists(output + '.tried'):
        with open(output + '.tried', 'w') as stream:
            stream.write('')
        print('Error: it fails the first time')
        return 7
    levels = [(j, j - 1) for j in range(1, 17)] if os.path.basename(data).startswith('co') else [(1, 0), (2, 1), (2, 0)]
    if wish == 5:
        levels = []
    with open(output, 'w') as stream:
        stream.write('* Radex version        : 30nov2011\n')
        stream.write('* Geometry             : Expanding sphere\n')
        stream.write('* Molecular data file  : %s\n' % data)
        stream.write('* T(kin)            [K]: %8.3f\n' % tkin)
        stream.write('* Density of H2  [cm-3]: %10.3E\n' % sum(densities))
        stream.write('* Density of pH2 [cm-3]: %10.3E\n' % densities[-1])
        stream.write('* Density of oH2 [cm-3]: %10.3E\n' % densities[0])
        stream.write('* T(background)     [K]: %8.3f\n' % tbg)
        stream.write('* Column density [cm-2]: %10.3E\n' % column)
        stream.write('* Line width     [km/s]: %8.3f\n' % width)
        stream.write('Calculation finished in %s iterations\n' % ('****' if wish == 3 else '  10'))
        stream.write('      LINE         E_UP       FREQ        WAVEL     T_EX      TAU        T_R       POP        POP       FLUX        FLUX\n')
        stream.write('                   (K)        (GHz)       (um)      (K)                  (K)        UP        LOW      (K*km/s) (erg/cm2/s)\n')
        for n, (j_up, j_low) in enumerate(levels):
            if n == 0 and wish == 6:
                stream.write('2_1_0  -- 1_1_1 %10.1f %10.4f %10.4f %8.3f %10.3E %10.3E %10.3E %10.3E %10.3E %10.3E\n' % line(j_up, j_low, tkin, densities, column, width)[2:])
            else:
                stream.write('%-6d -- %-3d %10.1f %10.4f %10.4f %8.3f %10.3E %10.3E %10.3E %10.3E %10.3E %10.3E\n' % ((j_up, j_low) + line(j_up, j_low, tkin, densities, column, width)[2:]))
    print('Finished in 10 iterations.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
