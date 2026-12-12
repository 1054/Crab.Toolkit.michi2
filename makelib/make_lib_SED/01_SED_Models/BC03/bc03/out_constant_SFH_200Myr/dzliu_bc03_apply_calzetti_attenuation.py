#!/usr/bin/env python
# 
import astropy.constants as const
import astropy.units as u
import numpy as np
import os
import sys
import shutil
from astropy.table import Table

SED = np.loadtxt('out_constant_SFH_wave_flux_at_200Myr.txt', skiprows=4, dtype={
        'names': ['lambda_AA', 'flux'],
        'formats': ['f8', 'f8']
    })

w = SED['lambda_AA'] / 1e4 # um
f = SED['flux'] # f_lambda

ebminusv = 0.5

k_lambda = np.where(w<0.63, 
                    2.659*(-2.156+1.509/w-0.198/w**2+0.011/w**3)+4.05, 
                    2.659*(-1.857+1.040/w)+4.05)
k_lambda[(k_lambda<0.0)] = 0.0
A_lambda = ebminusv * k_lambda
B_lambda = 10**(-0.4*A_lambda)
f_lambda_attenuated = f * B_lambda

z = 2.125
dL = 16490.*u.Mpc
wave = w * u.um
flux_lambda = (f_lambda_attenuated * u.Lsun / u.AA / (4.0*np.pi*dL**2 / (1.+z))).to(u.Unit('erg s-1 cm-2 AA-1'))
flux_nu = (flux_lambda * ((wave.to(u.AA))*(1.+z)) * (wave.to(u.m)*(1.+z)) / const.c.to(u.m*u.Hz)).to(u.mJy)

#f_nu_attenuated = f_lambda_attenuated * (w/1e6)**2 / 2.99792458e8
#f_nu_attenuated[f_nu_attenuated<1e-30] = 1e-30 # make sure than lib.SED does not contain 0 flux!
#flux = f_nu_attenuated

SED_table = Table(SED)
SED_table['flux_attenuated'] = f_lambda_attenuated
SED_table['lambda_obs_um'] = wave.to(u.um).value * (1.+z)
SED_table['flux_attenuated_erg_s_1_cm_2_AA_1'] = flux_lambda
SED_table['flux_attenuated_mJy'] = flux_nu

SED_table.write('out_constant_SFH_wave_flux_at_200Myr_attenuated.txt', format='ascii.fixed_width', delimiter=' ', bookend=True, overwrite=True)
with open('out_constant_SFH_wave_flux_at_200Myr_attenuated.txt', 'r+') as fp:
    fp.seek(0)
    fp.write('#')
print('Output to {!r}'.format('out_constant_SFH_wave_flux_at_200Myr_attenuated.txt'))


