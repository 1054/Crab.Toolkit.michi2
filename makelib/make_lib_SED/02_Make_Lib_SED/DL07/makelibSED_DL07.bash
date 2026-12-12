#!/bin/bash
# 


# Prepare DL07 single SED library
if [[ ! -f "../../01_SED_Models/DL07/DL07spec.tgz" ]]; then
    echo "Error! DL07 library not found! Please download \"DL07spec.tgz\" from \"https://www.astro.princeton.edu/~draine/dust/irem.html\" "
    echo "and put it under \"$(pwd)/../../01_SED_Models/DL07/DL07spec.tgz\"."
    exit 255
fi

if [[ ! -d "DL07spec" ]]; then
    echo mkdir "DL07spec"
    mkdir "DL07spec"
    echo tar -xzf ../../01_SED_Models/DL07/DL07spec.tgz -C DL07spec
    tar -xzf ../../01_SED_Models/DL07/DL07spec.tgz -C DL07spec
fi

#ln -s ../../01_SED_Models/DL07/DL07spec



# Run our code to make our michi2 SED library file
echo "Running \"macro read makelibSED_DL07.sm makelibSED_DL07\" in sm"

sm << EOF
macro read makelibSED_DL07.sm makelibSED_DL07
1
quit
EOF



# Check output
if [[ ! -f "lib.DL07.HiExCom.SED" ]] || [[ ! -f "lib.DL07.LoExCom.SED" ]]; then
    echo "Error! Failed to produce \"lib.DL07.HiExCom.SED\" and/or \"lib.DL07.LoExCom.SED\"!"
    exit 255
else
    echo "Output to \"lib.DL07.HiExCom.SED\" and \"lib.DL07.LoExCom.SED\"!"
fi


echo zip -Tm "lib.DL07.HiExCom.SED.zip" "lib.DL07.HiExCom.SED"
echo zip -Tm "lib.DL07.LoExCom.SED.zip" "lib.DL07.LoExCom.SED"
zip -Tm "lib.DL07.HiExCom.SED.zip" "lib.DL07.HiExCom.SED"
zip -Tm "lib.DL07.LoExCom.SED.zip" "lib.DL07.LoExCom.SED"



# Clean up (if we have the original tar ball)
if [[ -f "../../01_SED_Models/DL07/DL07spec.tgz" ]] && [[ -d "DL07spec" ]]; then
    echo rm -r "DL07spec"
    rm -r "DL07spec"
fi





