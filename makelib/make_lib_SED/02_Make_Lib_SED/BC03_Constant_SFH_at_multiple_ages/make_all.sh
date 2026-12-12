#!/bin/bash
# 

set -e


# First read BC03 output files
# these have to be done with BC03 in advance.
if [[ ! -f "out_constant_SFH_age_and_mass_tot.txt" ]]; then
    unzip "BC03_output_files.zip"
fi

if [[ ! -f "out_constant_SFH_age_and_mass_tot.txt" ]]; then
    cp "$HOME/Softwares/BC03/bc03_Updated_version_2016/bc03/out/out_constant_SFH_wave_flux_at_"*".txt" \
       "$HOME/Softwares/BC03/bc03_Updated_version_2016/bc03/out/out_constant_SFH_age_and_mass_tot.txt" \
        ./
fi


# make BC03 CSP SED library
./makelibSED_BC03.sh



# add attenuation to BC03 CSP SED library
./make_Calzetti2000law.sh



old_file_name="lib.BC03.Padova1994.BaSeL.Z0.0190.EBV.SED"
new_file_name="lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED"
mv "$old_file_name" "$new_file_name"

if [[ $(uname) == Darwin ]]; then
    greadlink -f "$new_file_name" > "$new_file_name".readme
else
    readlink -f "$new_file_name" > "$new_file_name".readme
fi

zip "$new_file_name.zip" \
    "$new_file_name" \
    "$new_file_name".readme



if [[ ! -f "BC03_output_files.zip" ]]; then
    zip "BC03_output_files.zip" out_constant_SFH_*
fi

if [[ -f "BC03_output_files.zip" ]] && [[ -f "out_constant_SFH_age_and_mass_tot.txt" ]]; then
    rm out_constant_SFH_*
fi




