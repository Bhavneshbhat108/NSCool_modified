#!/bin/bash

## Choose your EOS !! ##
EOSdir='Y+K_EOS-300'
## Choose your setting file of NS cooling parameters !! ##
INPUT="Cool_Y+K"

#loop sentences
#for I in 100 110 120 130 140 150 160 170 180 190 200 210; do
for I in 110 120 130 140 150 160 170 180; do
mass=`echo "scale=2; ${I}/100.0" | bc`
echo "M_NS/M_sun = ${mass}"
rm ./Model_1/${EOSdir}/*Y+K_${mass}.dat
## Check that the linenumber accurately corresponds to the correct ones in Model_1/${INPUT}.in !! (otherwise, some lines would be vanished !!) ## 
sed -i -e 5d Model_1/${INPUT}.in
sed -i -e "5s#^# 'TOV/Profile/${EOSdir}/Prof_${mass}.dat'\n#g" ./Model_1/${INPUT}.in
sed -i -e 17d Model_1/${INPUT}.in
sed -i -e "17s#^# 'Model_1/${EOSdir}/Teff_Y+K_${mass}.dat'\n#g" ./Model_1/${INPUT}.in
sed -i -e 18d Model_1/${INPUT}.in
sed -i -e "18s#^# 'Model_1/${EOSdir}/Temp_Y+K_${mass}.dat'\n#g" ./Model_1/${INPUT}.in
sed -i -e 19d Model_1/${INPUT}.in
sed -i -e "19s#^# 'Model_1/${EOSdir}/Star_Y+K_${mass}.dat'\n#g" ./Model_1/${INPUT}.in

## Check the model parameters for the model you will calculate.
sleep 2
## Run Cooling Calc.
expect -c "                                                                                                    
set timeout 10
spawn ./NSCool.out
expect \" Input master file =\"
send \"${INPUT}.in\n\"
expect \"$\"
"

## If you want to do a test/single calculation, turn off the below comment out !!
#exit 0

done
