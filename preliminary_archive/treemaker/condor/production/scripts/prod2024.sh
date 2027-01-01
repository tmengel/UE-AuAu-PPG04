#!/bin/bash

OUTPUT_DIR_BASE=/sphenix/user/tmengel/UE-AuAu-PPG04/condor/production/dsts-new
TMP_FILELIST_DIR=/sphenix/user/tmengel/UE-AuAu-PPG04/condor/production/filelist

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/UE-AuAu-PPG04/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.460
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read arguments 
PROCESS=$1
INPUT_TYPE=$2
CALO_MANIP_FLAG=$3
PROD_TAG=$4
ZBIN=$5

#make sure there are 5 arguments
if [ $# -ne 5 ]; then
    echo "Usage: $0 <PROCESS> <INPUT_TYPE> <CALO_MANIP_FLAG> <PROD_TAG> <ZBIN>"
    exit 1
fi

### Constants ###
NUM_FILES_PER_JOB=1
VALID_RUN_NUMBERS=(54912)
NUM_FILES_PER_RUN=(498) # changes to 500 each if INPUT_TYPE is HIJING
if [ "$INPUT_TYPE" == "HIJING" ]; then
    NUM_FILES_PER_RUN=($(for ((i=0; i<${#VALID_RUN_NUMBERS[@]}; i++)); do echo 500; done))
fi
if [ "$INPUT_TYPE" == "PYTHIA" ]; then
    NUM_FILES_PER_JOB=50
    NUM_FILES_PER_RUN=($(for ((i=0; i<${#VALID_RUN_NUMBERS[@]}; i++)); do echo 10000; done))
fi

HIJING_FILETAG="sHijing_0_20fm"
HIJING_RUNTAG=19 # constant for all HIJING runs
HIJING_DSTS=("DST_CALO_CLUSTER" "DST_MBD_EPD" "DST_CALO_WAVEFORM")

PYTHIA_FILETAG="pythia8_Jet30"
PYTHIA_RUNTAG=19 # constant for all HIJING runs
PYTHIA_DSTS=("DST_CALO_CLUSTER" "DST_TRUTH_JET" "DST_MBD_EPD" "DST_GLOBAL")

DATA_FILETAG="ana450_2024p009"
DATA_DSTS=("DST_TRIGGERED_EVENT_run2auau")

ZBIN_STR=ZVTX_BIN${ZBIN}
if [ "$ZBIN" == "-1" ]; then
    ZBIN_STR="ZVTX_BIN_all"
fi

GetFileLists() {
    local cumsum=0
    local run_idx=0
    local run_job_num=$PROCESS

    # Find the correct run index
    for num in "${NUM_FILES_PER_RUN[@]}"; do
        local num_jobs=$(( (num + NUM_FILES_PER_JOB - 1) / NUM_FILES_PER_JOB ))
        cumsum=$((cumsum + num_jobs))

        if [ "$cumsum" -gt "$PROCESS" ]; then
            run_job_num=$((PROCESS - (cumsum - num_jobs)))
            break
        fi
        run_idx=$((run_idx + 1))
    done

    # Ensure we haven't exceeded available runs
    if [ "$run_idx" -ge "${#NUM_FILES_PER_RUN[@]}" ]; then
        echo "Done with all files"
        exit 0
    fi

    # Determine file numbers
    local max_files="${NUM_FILES_PER_RUN[run_idx]}"
    local start_file=$((run_job_num * NUM_FILES_PER_JOB))
    FILE_NUMS=()
    FILE_NUMS_EMBED=()
    if [ "$INPUT_TYPE" == "HIJING" ]; then
        max_files=$(( (run_idx + 1)*500 ))  # Corrected syntax
        start_file=$((PROCESS * NUM_FILES_PER_JOB))
    fi
    
    if [ "$INPUT_TYPE" == "PYTHIA" ]; then
        max_files=$(( (run_idx + 1)*10000 ))  # Corrected syntax
        start_file=$((PROCESS * NUM_FILES_PER_JOB))
    fi

    for ((i=0; i<NUM_FILES_PER_JOB && (start_file + i) < max_files; i++)); do
        if [ "$INPUT_TYPE" == "DATA" ]; then
            FILE_NUMS+=($(printf "%05d" $((start_file + i + 1))))
        else
            FILE_NUMS+=($(printf "%06d" $((start_file + i))))
        fi
    done

    # Assign the correct run number globally
    RUN_NUMBER=${VALID_RUN_NUMBERS[run_idx]}

    if [ "$INPUT_TYPE" == "HIJING" ]; then
        FILETAG=$HIJING_FILETAG
        DST_TYPES=("${HIJING_DSTS[@]}")
        RUNTAG=$(printf "%010d" $HIJING_RUNTAG)
    elif [ "$INPUT_TYPE" == "PYTHIA" ]; then
        FILETAG=$PYTHIA_FILETAG
        DST_TYPES=("${PYTHIA_DSTS[@]}")
        RUNTAG=$(printf "%010d" $PYTHIA_RUNTAG)
    else
        FILETAG=$DATA_FILETAG
        DST_TYPES=("${DATA_DSTS[@]}")
        RUNTAG=$(printf "%08d" $RUN_NUMBER)
    fi

    # Generate file lists 
    mkdir -p $TMP_FILELIST_DIR
    FILELISTS=()
    for DST in "${DST_TYPES[@]}"; do
        filelist="${TMP_FILELIST_DIR}/${INPUT_TYPE}_${CALO_MANIP_FLAG}_${PROD_TAG}_${DST}_${PROCESS}_${ZBIN_STR}.list"
        > "$filelist"  # truncate or create a new file
        for filenum in "${FILE_NUMS[@]}"; do
            echo "${DST}_${FILETAG}-${RUNTAG}-${filenum}.root" >> "$filelist"
        done
        FILELISTS+=("$filelist")
    done
   
}

GetFileLists

# Override RUN_NUMBER for MDC2 case
if [ "$PROD_TAG" == "MDC2" ]; then
    echo "Calo Masking : OFF"
    RUN_NUMBER=6
fi

mkdir -p "$OUTPUT_DIR_BASE/$INPUT_TYPE/${PROD_TAG}/$CALO_MANIP_FLAG/${ZBIN_STR}"
OUTPUT_DIR="$OUTPUT_DIR_BASE/$INPUT_TYPE/${PROD_TAG}/$CALO_MANIP_FLAG/${ZBIN_STR}"

# Debugging output
printf "\n=== Job Arguments ===\n"
printf "PROCESS: %s\nINPUT_TYPE: %s\nCALO_MANIP_FLAG: %s\nPROD_TAG: %s\nRUN_NUMBER: %s\nOUTPUT_DIR: %s\n" \
    "$PROCESS" "$INPUT_TYPE" "$CALO_MANIP_FLAG" "$PROD_TAG" "$RUN_NUMBER" "$OUTPUT_DIR"

for file in "${FILELISTS[@]}"; do
    printf "File list: %s\n" "$file"
done

# Move to macros directory
cd /sphenix/user/tmengel/UE-AuAu-PPG04/macros/2024 || exit 1

DST_ARG_1="\"${FILELISTS[0]}\""
DST_ARG_2="\"dummy\""
DST_ARG_3="\"dummy\""
DST_ARG_4="\"dummy\""

if [ "$INPUT_TYPE" == "HIJING" ]; then
    DST_ARG_2="\"${FILELISTS[1]}\""
    DST_ARG_3="\"${FILELISTS[2]}\""
fi

if [ "$INPUT_TYPE" == "PYTHIA" ]; then
    DST_ARG_2="\"${FILELISTS[1]}\""
    DST_ARG_3="\"${FILELISTS[2]}\""
    DST_ARG_4="\"${FILELISTS[3]}\""
fi

CALO_MAIP_ARG=0
if [ "$CALO_MANIP_FLAG" == "RANDOM" ]; then
    CALO_MAIP_ARG=1
elif [ "$CALO_MANIP_FLAG" == "EMBED" ]; then
    CALO_MAIP_ARG=2
fi

root -b -l -q 'Fun4All_PPG04_2024.C('\"${INPUT_TYPE}\"', '\"${PROD_TAG}\"', '${RUN_NUMBER}', 1000, '${CALO_MAIP_ARG}', '${ZBIN}', '\"$OUTPUT_DIR\"', '${DST_ARG_1}', '${DST_ARG_2}','${DST_ARG_3}', '${DST_ARG_4}')'

ROOT_EXIT_CODE=$?
if [ $ROOT_EXIT_CODE -ne 0 ]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    failjobs_file="/sphenix/user/tmengel/UE-AuAu-PPG04/condor/production/prodlogs/failed_jobs_${INPUT_TYPE}_${CALO_MANIP_FLAG}_${PROD_TAG}_${ZBIN}.list"
    ## append the failed job to the failed jobs list or create it if it doesn't exist
    echo "${INPUT_TYPE}_${CALO_MANIP_FLAG}_${PROD_TAG}_${ZBIN}_${PROCESS}" >> $failjobs_file
    exit $ROOT_EXIT_CODE
else
    echo "ROOT macro executed successfully."
fi
# Clean up
rm -f "${FILELISTS[@]}"

