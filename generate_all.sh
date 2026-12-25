#!/usr/bin/env bash
set -euo pipefail

MG5="/home/azhen/MG5_aMC_v3_8_1/bin/mg5_aMC"
PROC_DIR="/home/azhen/projects/psi--lgw/psi_pair_scan"
NEVENTS=10000
MG5_SCRIPT="generate_all.mg5"

: > "$MG5_SCRIPT"
for m in $(seq 500 500 5000); do
cat << EOB >> "$MG5_SCRIPT"
launch ${PROC_DIR} -n psi_${m}
shower=Pythia8
detector=Delphes
done
set nevents ${NEVENTS}
set mpsi1 ${m}
set mpsi2 ${m}
set width 9910001 1.0
set width 9910002 1.0
done
EOB
done

"$MG5" "$MG5_SCRIPT"
