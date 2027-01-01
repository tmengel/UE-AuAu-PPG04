#!/bin/bash

OUTPUT_DIR_BASE=/sphenix/user/tmengel/UE-AuAu-PPG04/condor/rootfiles
TMP_FILELIST_DIR=/sphenix/user/tmengel/UE-AuAu-PPG04/condor/filelist

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/UE-AuAu-PPG04/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read arguments 
PROCESS=$1
INPUT_TYPE=$2
CALO_MANIP_FLAG=$3
PROD_TAG=$4

#make sure there are 4 arguments
if [ $# -ne 4 ]; then
    echo "Usage: $0 <PROCESS> <INPUT_TYPE> <CALO_MANIP_FLAG> <PROD_TAG>"
    exit 1
fi

### Constants ###
NUM_FILES_PER_JOB=10
VALID_RUN_NUMBERS=(23727 23735 23737 23738 23739 23740 23743 23745)
NUM_FILES_PER_RUN=(231 106 104 117 100 155 223 445) # changes to 500 each if INPUT_TYPE is HIJING
if [ "$INPUT_TYPE" == "HIJING" ]; then
    NUM_FILES_PER_RUN=($(for ((i=0; i<${#VALID_RUN_NUMBERS[@]}; i++)); do echo 500; done))
fi

HIJING_FILETAG="sHijing_0_20fm"
HIJING_RUNTAG=19 # constant for all HIJING runs
HIJING_DSTS=("DST_CALO_CLUSTER" "DST_MBD_EPD" "DST_CALO_WAVEFORM")

DATA_FILETAG="ana412_2023p015"
DATA_DSTS=("DST_CALO_run1auau")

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
    if [ "$INPUT_TYPE" == "HIJING" ]; then
        max_files=$(( (run_idx + 1)*500 ))  # Corrected syntax
        start_file=$((PROCESS * NUM_FILES_PER_JOB))
    fi
    for ((i=0; i<NUM_FILES_PER_JOB && (start_file + i) < max_files; i++)); do
        if [ "$INPUT_TYPE" == "HIJING" ]; then
            FILE_NUMS+=($(printf "%06d" $((start_file + i + 1))))
        else
            FILE_NUMS+=($(printf "%04d" $((start_file + i))))
        fi
    done

    # Assign the correct run number globally
    RUN_NUMBER=${VALID_RUN_NUMBERS[run_idx]}

    if [ "$INPUT_TYPE" == "HIJING" ]; then
        FILETAG=$HIJING_FILETAG
        DST_TYPES=("${HIJING_DSTS[@]}")
        RUNTAG=$(printf "%010d" $HIJING_RUNTAG)
    else
        FILETAG=$DATA_FILETAG
        DST_TYPES=("${DATA_DSTS[@]}")
        RUNTAG=$(printf "%08d" $RUN_NUMBER)
    fi

    # Generate file lists 
    mkdir -p $TMP_FILELIST_DIR
    FILELISTS=()
    for DST in "${DST_TYPES[@]}"; do
        filelist="${TMP_FILELIST_DIR}/${INPUT_TYPE}_${CALO_MANIP_FLAG}_${PROD_TAG}_${DST}_${PROCESS}.list"
        > "$filelist"  # truncate or create a new file
        for filenum in "${FILE_NUMS[@]}"; do
            echo "${DST}_${FILETAG}-${RUNTAG}-${filenum}.root" >> "$filelist"
        done
        FILELISTS+=("$filelist")
    done
}

GetFileLists

mkdir -p "$OUTPUT_DIR_BASE/$INPUT_TYPE/$CALO_MANIP_FLAG"
OUTPUT_DIR="$OUTPUT_DIR_BASE/$INPUT_TYPE/$CALO_MANIP_FLAG"

# Override RUN_NUMBER for MDC2 case
if [ "$PROD_TAG" == "MDC2" ]; then
    echo "Calo Masking : OFF"
    RUN_NUMBER=6
fi

# Debugging output
printf "\n=== Job Arguments ===\n"
printf "PROCESS: %s\nINPUT_TYPE: %s\nCALO_MANIP_FLAG: %s\nPROD_TAG: %s\nRUN_NUMBER: %s\nOUTPUT_DIR: %s\n" \
    "$PROCESS" "$INPUT_TYPE" "$CALO_MANIP_FLAG" "$PROD_TAG" "$RUN_NUMBER" "$OUTPUT_DIR"

for file in "${FILELISTS[@]}"; do
    printf "File list: %s\n" "$file"
done

# Move to macros directory
cd /sphenix/user/tmengel/UE-AuAu-PPG04/macros || exit 1

DST_ARG_1="\"dummy\""
DST_ARG_2="\"dummy\""

if [ "$INPUT_TYPE" != "DATA" ]; then
    DST_ARG_1="\"${FILELISTS[1]}\""
    DST_ARG_2="\"${FILELISTS[2]}\""
fi

CALO_MAIP_ARG=0
if [ "$CALO_MANIP_FLAG" == "RANDOM" ]; then
    CALO_MAIP_ARG=1
fi

root -b -l -q 'Fun4All_PPG04.C('\"${INPUT_TYPE}\"', '\"${PROD_TAG}\"', '${RUN_NUMBER}', -1, '${CALO_MAIP_ARG}', '\"$OUTPUT_DIR\"', '\"${FILELISTS[0]}\"', '${DST_ARG_1}', '${DST_ARG_2}')'

ROOT_EXIT_CODE=$?
if [ $ROOT_EXIT_CODE -ne 0 ]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit $ROOT_EXIT_CODE
else
    echo "ROOT macro executed successfully."
fi

# Clean up
rm -f "${FILELISTS[@]}"
