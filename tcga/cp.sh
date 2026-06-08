cat w.sh |grep Rscript|cut -d ' ' -f 2|sed 's#$scriptdir/##'|sort |uniq|while read a;do echo "cp scripts.bak/$a scripts";done
