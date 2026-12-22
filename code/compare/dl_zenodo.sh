#!/bin/bash
# dl.sh dir record file ...   (md5 printed; data only, nothing executed)
d=$1; r=$2; shift 2; mkdir -p $d
for f in "$@"; do for k in 1 2 3 4; do curl -s -f -L -m 100 -o "$d/$f" "https://zenodo.org/api/records/$r/files/$f/content" && break; sleep 5; done; md5sum "$d/$f"; done
