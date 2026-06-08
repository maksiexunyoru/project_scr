#!/bin/bash

cpu_usage=$(awk '/cpu /{printf "%.2f", ($2+$4)*100/($2+$4+$5+$6+$7+$8)}' /proc/stat)
mem_usage=$(free | awk '/Mem/{printf "%.2f", $3/$2*100}')
disk_usage=$(df -P "$(pwd)" | tail -1 | awk '{print $5}' | sed 's/%//')

function get_color {
  usage=$1
  if (( $(echo "$usage < 10" | bc -l) )); then
    echo "\e[1;96m"
  elif (( $(echo "$usage < 50" | bc -l) )); then
    echo "\e[1;32m"
  elif (( $(echo "$usage < 80" | bc -l) )); then
    echo "\e[1;33m"
  elif (( $(echo "$usage < 90" | bc -l) )); then
    echo "\e[1;31m"
  else
    echo "\e[1;30m"
  fi
}

cpu_color=$(get_color $cpu_usage)
mem_color=$(get_color $mem_usage)
disk_color=$(get_color $disk_usage)

echo -e "CPU: \[\e[0;${cpu_color}m\]${cpu_usage}% Memory: \[\e[0;${mem_color}m\]${mem_usage}% Disk: \[\e[0;${disk_color}m\]${disk_usage}%"



















export PS1='\[\e[1;36m\]╭─[\[\e[1;93m\]\u\[\e[1;32m\]@\[\e[1;97m\]\h \[\e[m\]\[\e[1;95m\]$(date "+%T") \
\[\e[m\]\[\e[1;96m\]CPU: \[\e[$(awk "/cpu /{printf (\$2+\$4)*100/(\$2+\$4+\$5+\$6+\$7+\$8) < 10 ? \"1;96\" : (\$2+\$4)*100/(\$2+\$4+\$5+\$6+\$7+\$8) < 50 ? \"1;32\" : (\$2+\$4)*100/(\$2+\$4+\$5+\$6+\$7+\$8) < 80 ? \"1;33\" : (\$2+\$4)*100/(\$2+\$4+\$5+\$6+\$7+\$8) < 90 ? \"1;31\" : \"1;30\"}" /proc/stat)m\]$(awk "/cpu /{printf \"%.2f%%\", (\$2+\$4)*100/(\$2+\$4+\$5+\$6+\$7+\$8)}" /proc/stat)\
\[\e[m\]\[\e[1;94m\]Memory: \[\e[$(free | awk "/Mem/{printf \$3/\$2*100 < 10 ? \"1;96\" : \$3/\$2*100 < 50 ? \"1;32\" : \$3/\$2*100 < 80 ? \"1;33\" : \$3/\$2*100 < 90 ? \"1;31\" : \"1;30\"}")m\]$(free | awk "/Mem/{printf \"%.2f%%\", \$3/\$2*100}")\[\e[m\] \[\e[1;32m\]Disk: \[\e[$(df -P "$(pwd)" | tail -1 | awk "{print \$5}" | sed "s/%//" | awk "{printf \$1 < 10 ? \"1;96\" : \$1 < 50 ? \"1;32\" : \$1 < 80 ? \"1;33\" : \$1 < 90 ? \"1;31\" : \"1;30\"}")m\]$(df -P "$(pwd)" | tail -1 | awk "{print \$5}")\[\e[m\] \[\e[1;33m\]▶]\n╰─[\[\e[1;96m\]\w \[\e[1;91m\]❤ \[\e[1;36m\]▶\[\e[m\] '