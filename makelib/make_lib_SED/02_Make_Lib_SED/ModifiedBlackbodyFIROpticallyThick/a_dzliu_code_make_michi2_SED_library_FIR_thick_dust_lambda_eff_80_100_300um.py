#!/usr/bin/env python

import os, sys, re, json, copy, shutil, datetime
import numpy as np

from astropy import constants as const
from astropy import units as u
from astropy.modeling.physical_models import BlackBody
from astropy.cosmology import FlatLambdaCDM
cosmo = FlatLambdaCDM(H0=70, Om0=0.3, Tcmb0=2.725)




def correct_for_CMB(wave_um, flux, z, Tdust):
    """Correct for the CMB effect.
    
    CMB effect : f_obs / f_instrinsic = 1 - ( B_nu(T_CMB) / B_nu(T_dust) )
    
    TODO: NOT SED.
    
    """
    Tcmb = cosmo.Tcmb0 * (1.+z)
    BB1 = BlackBody(temperature=Tcmb)
    BB2 = BlackBody(temperature=Tdust)
    fcorr = 1.0 - (BB1(wave_um*u.um) / BB2(wave_um*u.um)).value
    #print(fcorr)
    flux *= fcorr
    return flux



waverest = np.logspace(np.log10(1.0), np.log10(5e4), num=1000, endpoint=True) * u.um
freq = (const.c/waverest).to(u.Hz)
waveFIR = np.logical_and(waverest>=8.0*u.um, waverest<1000.0*u.um)
deltafreq = np.abs(np.concatenate([np.diff(freq), [freq[-2]-freq[-1]]])).to(u.GHz)


#lambda0 = 850.0*u.um
lambda0 = 250.0*u.um
freq0 = (const.c/lambda0).to(u.Hz)
#kappa0 = 0.7*u.cm**2/u.g # Fanciullo et al. (2020, MNRAS 499, 4666) used James et al. (2002), κ0 = 0.7 ± 0.2 cm2 g−1 at λ0 = 850μm
#kappa0 = 5.1*u.cm**2/u.g # Magdis+2012 citing Li & Draine 2001
kappa0 = 6.0*u.cm**2/u.g # Jones+2013??? -- TODO: ask Shuowen 


Mdust = 1.0 * u.Msun # Msun
dL = 1.0 * u.Mpc
#lambda_eff_grid = np.linspace(80.0, 200.0, num=10, endpoint=True) * u.um                # grid of parameter 1
#beta_grid = np.linspace(1.6, 2.4, num=9, endpoint=True)                                 # grid of parameter 2
lambda_eff_grid = np.array([80., 100., 120., 200., 300.]) * u.um                       # grid of parameter 1
beta_grid = np.array([1.8, 2.0, 2.2])                                                  # grid of parameter 2
Tdust_grid = np.logspace(np.log10(10.0), np.log10(80.0), num=15, endpoint=True) * u.K  # grid of parameter 3
NPAR3 = len(lambda_eff_grid)
NPAR2 = len(beta_grid)
NPAR1 = len(Tdust_grid)
NVAR1 = len(waverest)
NVAR2 = NPAR3*NPAR2*NPAR1
outfile = 'lib.FIR.optical.thick.graybody.dust.lambda_eff_80_100_300um.SED'
if os.path.isfile(outfile):
    shutil.move(outfile, outfile+'.backup')
with open(outfile, 'w') as fp:
    fp.write('# {} {}\n'.format(datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%Z'), 
                                datetime.datetime.now(datetime.timezone.utc).astimezone().tzname()))
    fp.write(f"""\
# NVAR  = 2     # Wave & Flux
# TVAR1 = Wave  # band wavelength (rest-frame) (lambda) [um]
# TVAR2 = Flux  # flux density in unit of mJy per dust mass in solar mass unit and Mpc^2 | (VAR2*Mdust/(dL**2)*(1+z)) makes obs flux in [mJy], dL in [Mpc], Mdust in [Msun].
# CVAR1 = 1     # the colomn number of VAR1
# CVAR2 = 2     # the colomn number of VAR2
# NVAR1 = {NVAR1:<5d} # NAXIS1 -- the number of wavelength in one spectrum
# NVAR2 = {NVAR2:<5d} # NAXIS2 -- the number of spectra -- product of all indepedent PAR
# NPAR  = 5     # 
# TPAR1 = Tdust # Dust temperature
# TPAR2 = beta  # Dust slope beta
# TPAR3 = lambda_eff # Effective wavelength where kappa (optical depth?) is unity
# TPAR4 = lgLIR # log10 LIR by integrating LIR(8-1000um)/1e10, non-indepedent
# TPAR5 = lgMdust # log10 Mdust, non-indepedent
# CPAR1 = 3     # the colomn number of PAR1, lambda_eff
# CPAR2 = 4     # the colomn number of PAR2, beta
# CPAR3 = 5     # the colomn number of PAR3, Tdust
# CPAR4 = 6     # the colomn number of PAR4, SFR, non-indepedent
# CPAR5 = 7     # the colomn number of PAR5, Mdust, non-indepedent
# NPAR1 = {NPAR1:<5d} # Number of different PAR1, Tdust
# NPAR2 = {NPAR2:<5d} # Number of different PAR2, beta
# NPAR3 = {NPAR3:<5d} # Number of different PAR3, lambda_eff
# NPAR4 = 1     # Number of different PAR4, SFR, non-indepedent
# NPAR5 = 1     # Number of different PAR4, Mdust, non-indepedent
# 
#        lambda           flux       Tdust        beta   lambda_eff       lgLIR     lgMdust
#          [um]          [mJy]         [K]       [---]         [um]   [mJy*GHz]      [Msun]
""")
    for lambda_eff_idx, lambda_eff in enumerate(lambda_eff_grid):
        for beta_idx, beta in enumerate(beta_grid):
            for Tdust_idx, Tdust in enumerate(Tdust_grid):
                freq_eff = (const.c/(lambda_eff)).to(u.Hz)
                kappa_eff = kappa0 * (freq_eff/freq0)**(beta)
                kappa = kappa_eff * (1.0 - np.exp(-(freq/freq_eff)**(beta)))
                BB = BlackBody(temperature=Tdust)
                SED = Mdust * kappa * BB(waverest) * (4*np.pi*u.sr) / (4*np.pi*dL**2) # * (1.+z)
                SED_flux = SED.to(u.mJy)
                
                #N_HI = 5e22 * u.cm**(-2)
                #tau3 = kappa * N_HI * 1.36 * const.m_p.cgs
                #print('where tau is 1: {}'.format(waverest[np.argmin(np.abs(tau3-1.0))]))
                
                #SED = Mdust * kappa * BB(waverest) * (4*np.pi*u.sr) # / (4*np.pi*dL**2) * (1.+z)
                #SED_flux = SED.to(u.Lsun/u.Hz)
                
                lgLIR = np.log10(np.sum(deltafreq[waveFIR]*SED_flux[waveFIR]).to(u.mJy*u.GHz).value)
                
                for i in range(len(waverest)):
                    fp.write(' {:14.6e} {:14.6e} {:11.3f} {:11.3f} {:11.3f} {:11.3f} {:11.3f}\n'.format(
                        waverest[i].value, SED_flux[i].value, 
                        Tdust.value, beta, lambda_eff.value, lgLIR, Mdust.value, 
                    ))

print('Output to {!r}'.format(outfile))

