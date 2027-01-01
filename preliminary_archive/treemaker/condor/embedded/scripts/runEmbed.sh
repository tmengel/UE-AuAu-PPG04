#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/UE-AuAu-PPG04/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read arguments 
PROCESS=$1
OUTPUTFILE="\"$2\""
DST1="\"$3\""
DST2="\"$4\""
DST3="\"$5\""

cd /sphenix/user/tmengel/UE-AuAu-PPG04/macros

root -b -l -q 'Fun4All_PPG04_Embedded.C(-1, '${OUTPUTFILE}', '${DST1}', '${DST2}', '${DST3}')'

ROOT_EXIT_CODE=$?
if [ $ROOT_EXIT_CODE -ne 0 ]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit $ROOT_EXIT_CODE
else
    echo "ROOT macro executed successfully."
fi

