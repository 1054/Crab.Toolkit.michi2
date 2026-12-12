#!/bin/bash
# 


# Prepare DL07 single SED library
if [[ ! -f "../../01_SED_Models/DL07_2014_updates/dl2014.tar.gz" ]]; then
    echo "Error! DL07_2014_updates library not found! Please copy \"dl2014\" from \"CIGALE\" "
    echo "and put it under \"$(pwd)/../../01_SED_Models/DL07_2014_updates/dl2014.tar.gz\"."
    exit 255
fi

if [[ ! -d "DL07spec" ]]; then
    echo mkdir "DL07spec"
    mkdir "DL07spec"
    echo tar -xzf ../../01_SED_Models/DL07_2014_updates/dl2014.tar.gz -C DL07spec
    tar -xzf ../../01_SED_Models/DL07_2014_updates/dl2014.tar.gz -C DL07spec
    mv DL07spec/dl2014/* DL07spec/
fi



# Run our code to make our michi2 SED library file
echo "Running \"macro read makelibSED_DL07_2014_updates.sm makelibSED_DL07\" in sm"

sm << EOF
macro read makelibSED_DL07_2014_updates.sm makelibSED_DL07
quit
EOF



# Check output
if [[ ! -f "lib.DL07.2010.03.18.spec.2.0.HiExCom.SED" ]] || [[ ! -f "lib.DL07.2010.03.18.spec.2.0.LoExCom.SED" ]]; then
    echo "Error! Failed to produce \"lib.DL07.2010.03.18.spec.2.0.HiExCom.SED\" and/or \"lib.DL07.2010.03.18.spec.2.0.LoExCom.SED\"!"
    exit 255
else
    echo "Output to \"lib.DL07.HiExCom.SED\" and \"lib.DL07.LoExCom.SED\"!"
fi


echo zip -Tm "lib.DL07UPD2010.DuoCom.SED.zip" "lib.DL07.2010.03.18.spec.2.0.HiExCom.SED.zip" "lib.DL07.2010.03.18.spec.2.0.HiExCom.SED"
zip -Tm "lib.DL07UPD2010.DuoCom.SED.zip" \
        "lib.DL07.2010.03.18.spec.2.0.HiExCom.SED" \
        "lib.DL07.2010.03.18.spec.2.0.LoExCom.SED"



# Clean up (if we have the original tar ball)
if [[ -f "../../01_SED_Models/DL07_2014_updates/dl2014.tar.gz" ]] && [[ -d "DL07spec" ]]; then
    echo rm -r "DL07spec"
    rm -r "DL07spec"
fi





