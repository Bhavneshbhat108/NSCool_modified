#!/bin/bash

cd Code
make distclean;make
cd ../
cp Code/NSCool.out ./
INPUT="Cool_Y+K"

#loop sentences
for I in  110 120 130 140 150 160 170 180 190 200 210; do
#for I in 200; do

mass=`echo "scale=2; ${I}/100.0" | bc`

Directory="$1"

mkdir Model_1/$Directory

#rm ./Model_1/Y+K_EOS-300-L65/*Y+K_${mass}.dat
#Model_1/Y+K_EOS-300/Star_Y+K_2.00.dat
rm Model_1/$Directory/*Y+K_${mass}.dat

sed -i -e 5d Model_1/${INPUT}.in
sed -i -e "5s#^#   'TOV/Profile/$2/Prof_${mass}.dat'\n#g" ./Model_1/${INPUT}.in
sed -i -e 17d Model_1/${INPUT}.in
sed -i -e "17s#^#  'Model_1/$Directory/Teff_Y+K_${mass}.dat'\n#g"  ./Model_1/${INPUT}.in
sed -i -e 18d Model_1/${INPUT}.in
sed -i -e "18s#^#  'Model_1/$Directory/Temp_Y+K_${mass}.dat'\n#g" ./Model_1/${INPUT}.in
sed -i -e 19d Model_1/${INPUT}.in
sed -i -e "19s#^#  'Model_1/$Directory/Star_Y+K_${mass}.dat'\n#g" ./Model_1/${INPUT}.in

expect -c "
log_user 1
set timeout 10
spawn ./NSCool.out
expect \" Input master file =\"
send \"${INPUT}.in\n\"
expect \"$\"
"
#exit 0
done

exit 0
