#!/bin/bash

cd Code
make distclean;make
cd ../
cp Code/NSCool.out ./
INPUT="Cool_Y+K"

#loop sentences
for I in 110 120 130 140 150 160 170 172 174 178 180 182 184 186 188 190 192 194 196 198 200 202 204 206 208  210; do
#for I in 200; do

mass=`echo "scale=2; ${I}/100.0" | bc`

Directory="$1"

mkdir Model_1/$Directory

#rm ./Model_1/Y+K_EOS-300-L65/*Y+K_${mass}.dat
#Model_1/Y+K_EOS-300/Star_Y+K_2.00.dat
rm Model_1/$Directory/*Y+K_${mass}.dat

sed -i -e 5d Model_1/${INPUT}.in
sed -i -e "5s#^#   '$2/Prof_${mass}.dat'\n#g" ./Model_1/${INPUT}.in
sed -i -e 17d Model_1/${INPUT}.in
sed -i -e "17s#^#  'Model_1/$Directory/Teff_Y+K_${mass}.dat'\n#g"  ./Model_1/${INPUT}.in
sed -i -e 18d Model_1/${INPUT}.in
sed -i -e "18s#^#  'Model_1/$Directory/Temp_Y+K_${mass}.dat'\n#g" ./Model_1/${INPUT}.in
sed -i -e 19d Model_1/${INPUT}.in
sed -i -e "19s#^#  'Model_1/$Directory/Star_Y+K_${mass}.dat'\n#g" ./Model_1/${INPUT}.in

expect -c "
set timeout -1
spawn ./NSCool.out
expect \" Input master file =\"
send \"${INPUT}.in\n\"
expect eof
"

done

exit 0
