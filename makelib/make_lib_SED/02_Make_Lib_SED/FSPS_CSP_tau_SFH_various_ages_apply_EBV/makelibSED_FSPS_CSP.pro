
PRO makelibSED_FSPS_CSP
    ; 
    ; 
    speclist = FILE_SEARCH('../../01_SED_Models/FSPS/fsps_csp/Z_EQ_1.0_Zsun_tau_varying/CSP*.out.spec')
    ;
    outfile = 'outputs/FSPS.CSP.tau.varying.Padova.BaSeL.Z0.0190.lib.SED'
    outdatafile = 'outputs/FSPS.CSP.tau.varying.Padova.BaSeL.Z0.0190.lib.DAT'
    ; 
    spawn, 'mkdir -p outputs 2>/dev/null'
    ; 
    OPENW, fpdatafile, outdatafile, /GET_LUN
    ; 
    Ntau = 15
    Nage = 0
    Nallpar = 0
    ; 
    ; 
    FOREACH specfile, speclist DO BEGIN
        
        ZMeta = '0.0190'
        
        tau = ''
        specfilename = FILE_BASENAME(specfile)
        IF STRPOS(specfilename,'_tau') GT 0 THEN BEGIN
            TmpPos1 = STRPOS(specfilename,'_tau')+STRLEN('_tau')
            TmpPos2 = STRPOS(specfilename,'.out.spec')
            tau = STRMID(specfilename,TmpPos1,TmpPos2-TmpPos1)
        ENDIF
        if STRTRIM(tau,2) EQ '' THEN tau = ''
        
        PRINT, "specfile: " + specfile + " (ZMeta = " + ZMeta + ", tau = " + tau + ")"
        
        libSED = read_spec1(specfile)
        Nlambda = (SIZE((libSED.lambda),/dim))[0]
        NageGyr = (SIZE((libSED.lambda),/dim))[1]
        PRINT, FORMAT='(A,I0)', "Nlambda = ", Nlambda
        PRINT, FORMAT='(A,I0)', "NageGyr = ", NageGyr
        
        ; match wave unit to [um]
        libSED.lambda = libSED.lambda * 1e-4

        ; scale flux to [1e10 L_solar/Hz] 20251211
        libSED.spec = libSED.spec * 1d10
        libSED.logmass = libSED.logmass + 10.0d
        libSED.logsfr = libSED.logsfr + 10.0d
        libSED.loglbol = libSED.loglbol + 10.0d
        
        ; select every 5 ages (previously 11) to make the library smaller
        list_iage = []
        FOR iage = 0,NageGyr-1,5 DO BEGIN
            list_iage = [list_iage, iage]
        ENDFOR
        IF list_iage[N_ELEMENTS(list_iage)-1] NE NageGyr-1 THEN BEGIN
            list_iage = [list_iage, NageGyr-1]
        ENDIF
        Nage = N_ELEMENTS(list_iage)
        PRINT, 'Looping ', Nage, ' ages: ', list_iage
        
        FOREACH iage, list_iage DO BEGIN
            
            ; PRINT, FORMAT='(A,I-5,A,F-12.5,A,F-8.5,A,F0.5,A,E0.5)', "index = ", iage, " Z = ", ZMeta, " tau = ", tau, " age = ", (libSED.ageGyr)[iage], " Gyr     Mass = ", 10^(libSED.logmass)[iage], " Msun    SFR = ", 10^(libSED.logsfr)[iage]
            
            wave = (libSED.lambda)[*,iage] ; [um]
            flux = (libSED.spec)[*,iage] ; [L_solar/Hz]
            
            ; PRINT, N_ELEMENTS(wave), N_ELEMENTS(flux)
            
            
            FOR i=0,N_ELEMENTS(flux)-1 DO BEGIN
                PRINTF, fpdatafile, FORMAT='(E15.6,E15.6,F15.5,E13.5,E13.5,E13.5,E13.5,E13.5)', wave[i], flux[i], DOUBLE(ZMeta), (libSED.ageGyr)[iage], DOUBLE(tau), 10^(libSED.logmass)[iage], 10^(libSED.logsfr)[iage], 10^(libSED.loglbol)[iage]
            ENDFOR
            
            Nallpar = Nallpar + 1
            
        ENDFOREACH
        
    ENDFOREACH
    
    CLOSE, fpdatafile & FREE_LUN, fpdatafile
    
    PRINT, 'Ntau: ', Ntau
    PRINT, 'Nage: ', Nage
    PRINT, 'Nallpar: ', Nallpar
    
    
    

    PRINT, 'outdatafile: ', outdatafile, ' --> ', 'outfile: ', outfile
    
    OPENR, fpdatafile, outdatafile, /GET_LUN
    
    POINT_LUN, fpdatafile, 0
    
    OPENW, fp, outfile, /GET_LUN
    
    POINT_LUN, fp, 0
    
    PRINTF, fp, FORMAT='(A,A)', "# ", CrabStringCurrentTime()
    PRINTF, fp, FORMAT='(A,A)', "# ", "NVAR  = 2 # Wave & Flux"
    PRINTF, fp, FORMAT='(A,A)', "# ", "TVAR1 = band wavelength (rest-frame) (lambda) [um]"
    PRINTF, fp, FORMAT='(A,A)', "# ", "TVAR2 = flux density in unit of 1e10 solar luminosity per Hz"
    PRINTF, fp, FORMAT='(A,A)', "# ", "CVAR1 = 1 # the colomn number of VAR1"
    PRINTF, fp, FORMAT='(A,A)', "# ", "CVAR2 = 2 # the colomn number of VAR2"
    PRINTF, fp, FORMAT='(A,A)', "# ", "NVAR1 = 1963 # NAXIS1 -- the number of wavelength in one spectrum"
    PRINTF, fp, FORMAT='(A,A,I-4,A)', "# ", "NVAR2 = ", N_ELEMENTS(speclist) * Nallpar, " # NAXIS2 -- the number of spectra -- should equal to NPAR1*NPAR2 (only consider non-independent PAR)"
    PRINTF, fp, FORMAT='(A,A)', "# ", "NPAR  = 6    # Metallicity, Age, Tau, Mass, SFR and Lbol"
    PRINTF, fp, FORMAT='(A,A)', "# ", "TPAR1 = Metallicity # Absolute Metallicity (note that solar metallicity is 0.0190)"
    PRINTF, fp, FORMAT='(A,A)', "# ", "TPAR2 = Age         # in unit of Gyr"
    PRINTF, fp, FORMAT='(A,A)', "# ", "TPAR3 = Tau         # in unit of Gyr"
    PRINTF, fp, FORMAT='(A,A)', "# ", "TPAR4 = Mass        # in unit of solar mass, Charbier2003 IMF (associated with Age, not independent)"
    PRINTF, fp, FORMAT='(A,A)', "# ", "TPAR5 = SFR         # in unit of solar mass per year, Charbier2003 IMF (associated with Age, not independent)"
    PRINTF, fp, FORMAT='(A,A)', "# ", "TPAR6 = Lbol        # in unit of solar luminosity (associated with Age, not independent)"
    PRINTF, fp, FORMAT='(A,A)', "# ", "CPAR1 = 3 # the colomn number of PAR1"
    PRINTF, fp, FORMAT='(A,A)', "# ", "CPAR2 = 4 # the colomn number of PAR2"
    PRINTF, fp, FORMAT='(A,A)', "# ", "CPAR3 = 5 # the colomn number of PAR3"
    PRINTF, fp, FORMAT='(A,A)', "# ", "CPAR4 = 6 # the colomn number of PAR4"
    PRINTF, fp, FORMAT='(A,A)', "# ", "CPAR5 = 7 # the colomn number of PAR5"
    PRINTF, fp, FORMAT='(A,A)', "# ", "CPAR6 = 8 # the colomn number of PAR6"
    PRINTF, fp, FORMAT='(A,A,I0,A)', "# ", "NPAR1 = ", 1,     " # Number of different PAR1"
    PRINTF, fp, FORMAT='(A,A,I0,A)', "# ", "NPAR2 = ", Nage,  " # Number of different PAR2"
    PRINTF, fp, FORMAT='(A,A,I0,A)', "# ", "NPAR3 = ", Ntau,  " # Number of different PAR3"
    PRINTF, fp, FORMAT='(A,A,I0,A)', "# ", "NPAR4 = ", 1,     " # Number of different PAR4 (non-independent)"
    PRINTF, fp, FORMAT='(A,A,I0,A)', "# ", "NPAR5 = ", 1,     " # Number of different PAR5 (non-independent)"
    PRINTF, fp, FORMAT='(A,A,I0,A)', "# ", "NPAR6 = ", 1,     " # Number of different PAR6 (non-independent)"
    PRINTF, fp, FORMAT='(A)', "# "
    PRINTF, fp, FORMAT='(A,A13,A15,A15,A13,A13,A13,A13,A13)', "# ", "lambda",    "flux",  "metallicity",   "age",   "tau",   "mass",       "SFR",   "Lbol"
    PRINTF, fp, FORMAT='(A,A13,A15,A15,A13,A13,A13,A13,A13)', "# ", "[um]", "[Lsun/Hz]", "[12+lg(O/H)]", "[Gyr]", "[Gyr]", "[Msun]", "[Msun/yr]", "[Lsun]"
    
    WHILE NOT EOF(fpdatafile) DO BEGIN
        READU, fpdatafile, dataline
        WRITEU, fp, dataline
    ENDWHILE
    
    CLOSE, fp & FREE_LUN, fp
    
    CLOSE, fpdatafile & FREE_LUN, fpdatafile
    
    
    
    PRINT, 'Done!'
    
END






