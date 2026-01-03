#find ./ -name "*.su*" -type f -print -exec rm -rf {} \;

#paths=$(ls ./)
paths="."
for spath in ${paths}
do
folder1="${spath}/*.segy"
folder2="./pngfile/"
folder=""
softfiles=$(ls $folder1)
for sfile in ${softfiles}
do 
    echo "${sfile}"
:<<!
    segyread tape=${folder}${sfile} verbose=0 endian=0>"${folder}${sfile}.su"
    susort <"${folder}${sfile}.su">"${folder}${sfile}.su.sort" tracf
    #sustrip <"${sfile}.su.sort">"${sfile}.bin"

    filename="${sfile}.bin"
    epsname="${filename}.eps"

    figure="psimage"
    $figure< $filename \
    n1=4096 wbox=100 hbox=50 axeswidth=9 labelfont=Times-Roman \
    legend=0 lwidth=1 lheight=20 lstyle=vertright lx=22.0 \
    f1=0 d1=0.002 f2=0 d2=1 x2beg=9690 x2end=11628\
    label1='Time (s)' label2=${sfile} \
    labelsize=75 \
    perc=98>$epsname

    convert $epsname "${sfile}.png"
    cp "${sfile}.png" $folder2
    rm -f "${filename}.eps"

    rm -f "${sfile}.bin"
    rm -f "${folder}${sfile}.su"    

    ./code/step2.out "${folder}${sfile}.su.sort" "${folder}${sfile}.su" 32 20672
    rm -f "${folder}${sfile}.su.sort"
!
    susort <"${folder}${sfile}.su">"${folder}${sfile}.su.sort" tracl tracf
    rm -f "${folder}${sfile}.su"

done
done