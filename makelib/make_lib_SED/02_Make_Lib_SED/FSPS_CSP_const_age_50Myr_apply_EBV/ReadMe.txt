First make sure you have FSPS code
    ~/Software/FSPS/fsps-master

mkdir /Users/dzliu/Cloud/Github/Crab.Toolkit.michi2.make.libs/make_lib_SED/01_SED_Models/FSPS/fsps_csp/Z_EQ_0.5_Zsun_tau_EQ_0.5_const_EQ_1.0_age_EQ_0.050_fburst_EQ_0.0_tburst_EQ_0.0/
cd /Users/dzliu/Cloud/Github/Crab.Toolkit.michi2.make.libs/make_lib_SED/01_SED_Models/FSPS/fsps_csp/Z_EQ_0.5_Zsun_tau_EQ_0.5_const_EQ_1.0_age_EQ_0.050_fburst_EQ_0.0_tburst_EQ_0.0/
cp -i ../"Z_EQ_1.0_Zsun"/ReadMe.txt .
vi ReadMe.txt

modify "src/autosps.f90", set library choices, and compile it (make clean & make).

then set PATH, SPS_HOME and run "autosps.exe"

the output will "$SPS_HOME/OUTPUTS/*.out.*"

copy to current folder, then use IDL code "$SPS_HOME/pro/read_spec.pro" to read the output file. 



mkdir /Users/dzliu/Cloud/Github/Crab.Toolkit.michi2.make.libs/make_lib_SED/02_Make_Lib_SED/FSPS_CSP_const_age_50Myr_apply_EBV/
cd /Users/dzliu/Cloud/Github/Crab.Toolkit.michi2.make.libs/make_lib_SED/02_Make_Lib_SED/FSPS_CSP_const_age_50Myr_apply_EBV/
cp -i ../"FSPS_CSP_tau_SFH_various_ages_apply_EBV"/* .
vi "make_Calzetti2000law.sh" 
# change FSPS.CSP.const.50Myr.Padova.BaSeL.Z0.0096.lib.SED
vi make_Calzetti2000law.sm
# change FSPS.CSP.const.50Myr.Padova.BaSeL.Z0.0096.lib.SED
vi makelibSED_FSPS_CSP.pro
# change FSPS.CSP.const.50Myr.Padova.BaSeL.Z0.0096.lib.SED
vi makelibSED_FSPS_CSP.sh
# check IDL_PATH


then

./makelibSED_FSPS_CSP.sh

./make_Calzetti2000law.sh



the output will be

./outputs/lib*





