#!/bin/bash
BASEDIR=$PWD
subdirs=(logs rootfiles filelist jobfiles args)
for dir in ${subdirs[@]}; do
    if [ -d $dir ]; then
        rm -r $dir
    fi
    mkdir -p $dir
done

SCRIPT_PATH=$BASEDIR/scripts
EXE=prod2024_zvtxcut.sh
if [ ! -f $SCRIPT_PATH/$EXE ]; then
    echo "ERROR: $SCRIPT_PATH/$EXE does not exist."
    exit 1
fi

EXE_PATH=$SCRIPT_PATH/$EXE
LOGS_PATH=$BASEDIR/logs
ROOTFILES_PATH=$BASEDIR/rootfiles
FILELIST_PATH=$BASEDIR/filelist
JOBFILES_PATH=$BASEDIR/jobfiles
ARGS_PATH=$BASEDIR/args

initalDir=$SCRIPT_PATH
initalDirStr="\$(initialDir)"
EXE_PATH_STR=$(echo $EXE_PATH | sed "s|$initalDir|$initalDirStr|g")
condorDir=$BASEDIR
condorDirStr="\$(condorDir)"
ARGS_PATH_STR=$(echo $ARGS_PATH | sed "s|$condorDir|$condorDirStr|g")
LOGS_PATH_STR=$(echo $LOGS_PATH | sed "s|$condorDir|$condorDirStr|g")
log_file="${LOGS_PATH_STR}/job-\$(datatype)-\$(calomanip)-\$(prod)-\$INT(jobnum,%05d)-\$INT(Process,%05d)"
ZBINS=(-1 0 1 2 3 4 5 6 7)

WriteCondorFile() {
    > $ARGS_FILE
    for datatype in ${DATA_TYPES[@]}; do
        for calomanip in ${CALO_MANIPS[@]}; do
            for prod in ${PRODS[@]}; do
                for i in $(seq 0 $((NJOBS-1))); do
                    for ZBIN in ${ZBINS[@]}; do
                        echo "$i, $datatype, $calomanip, $prod, $ZBIN" >> $ARGS_FILE
                    done
                    # echo "$i, $datatype, $calomanip, $prod" >> $ARGS_FILE
                done
            done
        done
    done

    # Write the Condor job submission file
    cat <<EOF > "$CONDOR_FILE"
Universe            = vanilla
initialDir          = ${initalDir}
Executable          = ${EXE_PATH_STR}
PeriodicHold        = (NumJobStarts>=1 && JobStatus == 1)
concurrency_limits  = CONCURRENCY_LIMIT_DEFAULT:1000
request_memory      = 2GB
Priority            = 20
condorDir           = ${condorDir}
Output              = ${log_file}_\$(zbin).out
Error               = ${log_file}_\$(zbin).err
Log                 = /tmp/condor-\$(datatype)-\$(calomanip)-\$(prod)-\$ENV(USER)-\$(zbin)-\$INT(Process,%05d).log
Arguments           = "\$(jobnum) \$(datatype) \$(calomanip) \$(prod) \$(zbin)"
Queue jobnum, datatype, calomanip, prod, zbin from ${ARGS_FILE_STR}
EOF
echo "Condor job file written to: $CONDOR_FILE"
}

# ARGS_FILE=$ARGS_PATH/data-job-args.list
# ARGS_FILE_STR=$(echo $ARGS_FILE | sed "s|$condorDir|$condorDirStr|g")
# DATA_TYPES=(PYTHIA)
# CALO_MANIPS=(BASIC)
# PRODS=(2024p009)
# NJOBS=200
# CONDOR_FILE=$JOBFILES_PATH/pythia-job.sub
# WriteCondorFile
# cd $SCRIPT_PATH
# condor_submit $CONDOR_FILE

ARGS_FILE=$ARGS_PATH/data-job-args.list
ARGS_FILE_STR=$(echo $ARGS_FILE | sed "s|$condorDir|$condorDirStr|g")
DATA_TYPES=(DATA)
CALO_MANIPS=(BASIC RANDOM)
PRODS=(2024p009)
NJOBS=250
CONDOR_FILE=$JOBFILES_PATH/hijing-job.sub
WriteCondorFile
cd $SCRIPT_PATH
condor_submit $CONDOR_FILE
