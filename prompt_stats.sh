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


