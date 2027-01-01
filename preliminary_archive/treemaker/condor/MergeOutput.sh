#!/bin/bash

### Set up the environment for the job
INSTA=/sphenix/user/tmengel/UE-AuAu-PPG04/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTA

### Read arguments from the command line
PROCESS=$1
TYPE=$2
MANIP=$3
PROD=$4
TAG=$5
OUTPUTDIR=/sphenix/user/tmengel/UE-AuAu-PPG04/rootfiles/FEB5

echo "PROCESS: ${PROCESS}"
echo "TYPE: ${TYPE}"
echo "MANIP: ${MANIP}"
echo "PROD: ${PROD}"
echo "TAG: ${TAG}"
echo "OUTPUTDIR: ${OUTPUTDIR}"

mkdir -p $OUTPUTDIR
mkdir -p $OUTPUTDIR/$TYPE
mkdir -p $OUTPUTDIR/$TYPE/$MANIP

OUTFILEBASE=${TYPE}-${PROD}-${MANIP}-${TAG}.root
OUTPUTFILE=${OUTPUTDIR}/${TYPE}/${MANIP}/${OUTFILEBASE}
# CALOOUTPUTFILE=${OUTPUTDIR}/${TYPE}/${MANIP}/CALOSPY-${OUTFILEBASE}

if [ -f $OUTPUTFILE ]; then
    rm $OUTPUTFILE
fi


if [ ${MANIP} == "BASIC" ]; then
    hadd -k $OUTPUTFILE /sphenix/user/tmengel/UE-AuAu-PPG04/condor/rootfiles/$TYPE/$MANIP/${TYPE}-${PROD}-${TAG}*.root
    # hadd $CALOOUTPUTFILE /sphenix/user/tmengel/UE-AuAu-PPG04/condor/rootfiles/$TYPE/$MANIP/CALOSPY-${TYPE}-${PROD}-${TAG}*.root
fi

if [ ${MANIP} == "RANDOM" ]; then
    hadd -k $OUTPUTFILE /sphenix/user/tmengel/UE-AuAu-PPG04/condor/rootfiles/$TYPE/$MANIP/${TYPE}-RandEtaPhi-${PROD}-${TAG}*.root
    # hadd $CALOOUTPUTFILE /sphenix/user/tmengel/UE-AuAu-PPG04/condor/rootfiles/$TYPE/$MANIP/CALOSPY-${TYPE}-RandEtaPhi-${PROD}-${TAG}*.root
fi

echo "Output file: $OUTPUTFILE"
echo "Calo output file: $CALOOUTPUTFILE"