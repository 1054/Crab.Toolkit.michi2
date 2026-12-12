#!/bin/bash
#
set -e


export SPS_HOME="/Users/dzliu/Software/_SED_Fitting_/FSPS/fsps"


# src/autosps.exe
# << 
# 1 # Chabrier 2003
# 1 # CSP
# 1 # tau in Gyr
# 0 # const as fraction of mass formed in constant component
# 0.2 # age of the system in Gyr.  i.e. results span the time 0<t<age
# 0 # fburst as fraction of mass formed in an instantaneous burst
# 0 # tburst as time of burst, with tburst<age
# 20 # metallicity
# no # Include default dust model?
# CSP_1.out # output file name


out_dir=fsps_csp/Z_EQ_1.0_Zsun_tau_varying
[ ! -d ${out_dir} ] && mkdir -p ${out_dir}


for tau in 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0 1.1 1.2 1.3 1.4 1.5; do

if [[ -f ${out_dir}/CSP_tau${tau}.out.mags ]]; then
    continue
fi

${SPS_HOME}/src/autosps.exe << EOF
1
1
${tau}
0
0.0
0
0
20
no
CSP_tau${tau}.out
EOF

echo mv ${SPS_HOME}/OUTPUTS/CSP_tau${tau}.out.mags ${out_dir}/CSP_tau${tau}.out.mags
mv ${SPS_HOME}/OUTPUTS/CSP_tau${tau}.out.mags ${out_dir}/CSP_tau${tau}.out.mags

echo mv ${SPS_HOME}/OUTPUTS/CSP_tau${tau}.out.spec ${out_dir}/CSP_tau${tau}.out.spec
mv ${SPS_HOME}/OUTPUTS/CSP_tau${tau}.out.spec ${out_dir}/CSP_tau${tau}.out.spec

done



