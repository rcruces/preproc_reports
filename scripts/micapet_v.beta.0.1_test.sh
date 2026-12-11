#!/bin/bash
# -----------------------------------------------------
# micapet v.beta.0.1 TEST
# teste by Raul R.C December 7-10, 2026
# -----------------------------------------------------
# Hippunfold v1.4.1     : COMPATIBLE
# Hippunfold v2.4.0     : FAILED NOT COMPATIBLE
# freesurfer v8.2.0     : FAILED NOT COMPATIBLE
# freesurfer v7.4.1      : COMPATIBLE
# fastsurfer cpu-v2.6.1 : COMPATIBLE

# -----------------------------------------------------
## Get micapet workflow (https://github.com/MICA-MNI/micapet)

# Define micapet container path
micapet="/host/bb-compx-03/export02/databases/BIDS_UCB-J_PET/micapet_v.beta.0.1.sif"

# Create singularity image from Docker Hub
singularity build ${micapet} docker://micalab/micapet:v.beta.0.1

## Basic test RUN help API
singularity run --writable-tmpfs --containall ${micapet} -h

# Download an Open PET repository (OpenNeuro or other)
cd /host/bb-compx-03/export02/databases/

# 1. Create a directory to store the pet dataset and the derivatives
mkdir BIDS_UCB-J_PET/derivatives
cd BIDS_UCB-J_PET

# 2. Select a repository like: https://openneuro.org/datasets/ds007561/versions/1.0.0, 
# New positron emission tomography (PET) radioligands have been developed which bind to synaptic vesicle glycoprotein 2A (SV2A)??
# UCB-J is a radioligand that binds to SV2A (Synaptic Vesicle Glycoprotein 2A).

# 3. Dowload it with datalad: 
datalad install https://github.com/OpenNeuroDatasets/ds007561.git

# 4. get the data, bypass datalab because it was generating errors
git annex get -J 4 .

# -----------------------------------------------------
# Environment setup
# -----------------------------------------------------
# Container paths
micapet="/host/bb-compx-03/export02/databases/BIDS_UCB-J_PET/micapet_v.beta.0.1.sif"
fastsurfer="/data_/mica1/01_programs/fastsurfer/fastsurfer-cpu-v2.6.1.sif"
hippunfold="/host/bb-compx-03/export02/databases/BIDS_UCB-J_PET/hippunfold_1.4.1.sif"

# Temporary directory
# currently there is no way on the API to handle different tmp? how to change the TMP directory?
export TMPDIR="/host/bb-compx-03/export02/databases/BIDS_UCB-J_PET/tmp"

# snakemake cache
snakemake_cache=${TMPDIR}/snakemake_cache
mkdir -p "${snakemake_cache}"

# Singularity cache
export SINGULARITY_TMPDIR=${TMPDIR}
export SINGULARITY_CACHEDIR=${TMPDIR}/snakemake_cache

# Directory paths
BIDS_DIR="/host/bb-compx-03/export02/databases/BIDS_UCB-J_PET"
OUTPUT_DIR="/host/bb-compx-03/export02/databases/BIDS_UCB-J_PET/derivatives"

# Set freesurfer 7.4.1
freesurfer="/data_/mica1/01_programs/freesurfer-7.4.1"
PATH=$(IFS=':';p=($PATH);unset IFS;p=(${p[@]%%*Freesurfer*});IFS=':';echo "${p[*]}";unset IFS)
unset FSFAST_HOME SUBJECTS_DIR MNI_DIR
export FREESURFER_HOME=${freesurfer} && export MNI_DIR=${FREESURFER_HOME}/mni && source ${FREESURFER_HOME}/FreeSurferEnv.sh
export PATH=${FREESURFER_HOME}/bin/:${FSLDIR}:${FSL_BIN}:${PATH}
source ${FREESURFER_HOME}/SetUpFreeSurfer.sh

# Freesurfer license
export FS_LICENSE="/data_/mica1/01_programs/freesurfer-7.3.2/license.txt"

# Processing parameters
CORES=15
psf=4.5
ref_region="WM"
pvc_method="IY"
smoothing=(5 10)

# Create directories if they don't exist
mkdir -p "${OUTPUT_DIR}/fastsurfer"
mkdir -p "${OUTPUT_DIR}/hippunfold_v1.4.1"
mkdir -p "${TMPDIR}/hippunfold_cache"
mkdir -p "${TMPDIR}/hippunfold_home"

# -----------------------------------------------------
# EXTRA: I had to curate the repository to be able to run micapet:
# -----------------------------------------------------
# Prepare one subject dynamic pet
# I did this to be able to run micapet, the ideal scenario is to incorporate 
#   - motion_correction.py.        : Performs motion correction in a 4D volume
#   - dynamic_kinetic_modeling.py  : Outputs different dynamic kinetic models fitting for dynamic PET
#   - semiovale_synthseg.py        : Generates an heuristic mask of the centrum semiovale
# Note: I was not able to select a specific pet NIFTI when multiple pet images exist under /pet
#       I had to change the BIDS structure so the PET imaged I wanted to process was correct.
#       This is not the ideal behavior.
sub=04
ses=01
# Change directory
subject_pet_dir=${BIDS_DIR}/rawdata/sub-${sub}/ses-${ses}/pet/
cd ${subject_pet_dir}

# Motion Correction (saves metadata in the json)
motion_correction.py sub-${sub}_ses-${ses}_trc-UCBJ_pet.nii.gz \
    --output-dir ${subject_pet_dir} \
    --threads ${CORES} \
    --no-save-transforms

# Make temporary .pet directory
mkdir .pet

# Move all files inside .pet
mv * .pet

# Copy the motion corrected JSON as the only JSON in the pet directory
cp -v .pet/sub-${sub}_ses-${ses}_trc-UCBJ_proc-mc_pet.json sub-${sub}_ses-${ses}_trc-UCBJ_pet.json

# Average the motion corrected NIFTI as the only NIFTI in the pet directory
fslmaths .pet/sub-${sub}_ses-${ses}_trc-UCBJ_proc-mc_pet.nii.gz -Tmean sub-${sub}_ses-${ses}_trc-UCBJ_pet.nii.gz

# -----------------------------------------------------
# Case 1: path to RUN hippunfold and fastsurfer THE micapet
# -----------------------------------------------------
sub="02"
ses="01"

# Step 1: Run FASTSURFER
singularity exec --cleanenv --containall \
    -B "${BIDS_DIR}/rawdata:/bids" \
    -B "${OUTPUT_DIR}:${OUTPUT_DIR}" \
    -B "${FS_LICENSE}:/license.txt" \
    "${fastsurfer}" \
    /fastsurfer/run_fastsurfer.sh \
        --fs_license /license.txt \
        --t1 /bids/sub-${sub}/ses-${ses}/anat/sub-${sub}_ses-${ses}_T1w.nii.gz \
        --sid sub-${sub}_ses-${ses} \
        --sd ${OUTPUT_DIR}/fastsurfer \
        --threads 15 \
        --parallel

# Step 2: Run HIPPUNFOLD (OPTIONAL)
singularity run --cleanenv --no-home \
    -B "${BIDS_DIR}/rawdata:/bids" \
    -B "${OUTPUT_DIR}:${OUTPUT_DIR}" \
    -B "${TMPDIR}:/tmp" \
    -B "${TMPDIR}/hippunfold_cache:/hippunfold_cache" \
    -B "${TMPDIR}/hippunfold_home:/home/bic" \
    --env XDG_CACHE_HOME=/hippunfold_cache \
    --env TMPDIR=/tmp \
    --env HIPPUNFOLD_CACHE_DIR=/hippunfold_cache \
    "${hippunfold}" \
    /bids ${OUTPUT_DIR}/hippunfold_v1.4.1 participant \
    --modality T1w \
    --participant-label ${sub} \
    --filter-T1w session=${ses} \
    --output-density 0p5mm \
    --force-output \
    --cores ${CORES}

# Step 3: Run micapet using --existing-freesurfer-dir AND --existing_hippunfold_dir 
# REQUIRES --hippunfold_img If I don't provide the hippunfold image even if I use --existing_hippunfold_dir there is an error:
#       Error: HippUnfold image not found at None
# REQUIRES --freesurfer_img If I don't provide the fastsurfer image even if I use --existing_freesurfer_dir there is an error:
#       Error: FastSurfer image not found at None
# I did not test a freesurfer container only fastsurfer.
singularity run --cleanenv \
    -B ${freesurfer}:/micapet/freesurfer \
    -B ${BIDS_DIR}:/bids \
    -B ${OUTPUT_DIR}:${OUTPUT_DIR} \
    -B ${FS_LICENSE}:${FS_LICENSE} \
    -B ${TMPDIR}:${TMPDIR} \
    -B ${FREESURFER_HOME}:${FREESURFER_HOME} \
    -B "${fastsurfer}":"${fastsurfer}" \
    -B "${hippunfold}":"${hippunfold}" \
    --env TMPDIR=${TMPDIR} \
    --env XDG_CACHE_HOME=${TMPDIR} \
    --env FREESURFER_HOME=/micapet/freesurfer \
    ${micapet} \
        --fastsurfer_img ${fastsurfer} \
        --hippunfold_img ${hippunfold} \
        --existing-freesurfer-dir ${OUTPUT_DIR}/fastsurfer \
        --existing_hippunfold_dir ${OUTPUT_DIR}/hippunfold_v1.4.1 \
        --fs_license ${FS_LICENSE} \
        --psf ${psf} \
        --ref_region ${ref_region} \
        --smoothing 5 10 \
        --pvc-method ${pvc_method} \
        --nonlinear-coreg \
        /bids ${OUTPUT_DIR} participant \
        --cores ${CORES} \
        --participant-label ${sub}

# -----------------------------------------------------
# CASE 2 | freesurfer and hippunfold CONTAINERS are provided
# fastsurfer cpu-v2.6.1
# hippunfold v1.4.1
# -----------------------------------------------------
sub=04
ses=01
singularity run \
    --cleanenv \
    -B ${freesurfer}:/micapet/freesurfer \
    -B ${BIDS_DIR}:/bids \
    -B ${OUTPUT_DIR}:${OUTPUT_DIR} \
    -B ${FS_LICENSE}:${FS_LICENSE} \
    -B ${TMPDIR}:${TMPDIR} \
    -B "${fastsurfer}":"${fastsurfer}" \
    -B "${hippunfold}":"${hippunfold}" \
    -B ${FREESURFER_HOME}:${FREESURFER_HOME} \
    --env TMPDIR=${TMPDIR} \
    --env XDG_CACHE_HOME=${TMPDIR} \
    --env FREESURFER_HOME=/micapet/freesurfer \
    ${micapet} \
        --fastsurfer_img ${fastsurfer} \
        --hippunfold_img ${hippunfold} \
        --fs_license ${FS_LICENSE} \
        --psf ${psf} \
        --ref_region ${ref_region} \
        --smoothing 5 10 \
        --pvc-method ${pvc_method} \
        --nonlinear-coreg \
        /bids ${OUTPUT_DIR} participant \
        --cores ${CORES} \
        --participant-label ${sub} \
        --edge_reg

# -----------------------------------------------------
# CASE 2.B | fastsurfer and hippunfold CONTAINERS are provided
# fastsurfer cpu-v2.6.1
# hippunfold v2.4.0
# -----------------------------------------------------
# ERROR: HippUnfold v2.4.0 fails with an incorrect Singularity invocation 
#        (`/bids_dir: Is a directory`, exit code 126). 
#        Version 1.4.1 works fine. Could you check compatibility with v2.4.0?

# hippunfold_240="/host/bb-compx-03/export02/databases/BIDS_UCB-J_PET/hippunfold_2.4.0.sif"
# sub=05
# ses=01
# singularity run --cleanenv \
#     -B ${freesurfer}:/micapet/freesurfer \
#     -B ${BIDS_DIR}:/bids \
#     -B ${OUTPUT_DIR}:${OUTPUT_DIR} \
#     -B ${FS_LICENSE}:${FS_LICENSE} \
#     -B ${TMPDIR}:${TMPDIR} \
#     -B "${fastsurfer}":"${fastsurfer}" \
#     -B "${hippunfold_240}":"${hippunfold_240}" \
#     -B ${FREESURFER_HOME}:${FREESURFER_HOME} \
#     --env TMPDIR=${TMPDIR} \
#     --env XDG_CACHE_HOME=${TMPDIR} \
#     --env FREESURFER_HOME=/micapet/freesurfer \
#     ${micapet} \
#         --fastsurfer_img ${fastsurfer} \
#         --hippunfold_img ${hippunfold_240} \
#         --fs_license ${FS_LICENSE} \
#         --psf ${psf} \
#         --ref_region ${ref_region} \
#         --smoothing 5 10 \
#         --pvc-method ${pvc_method} \
#         /bids ${OUTPUT_DIR} participant \
#         --cores ${CORES} \
#         --participant-label ${sub} \
#         --edge_reg

# -----------------------------------------------------
# CASE 1 | RUNNING: FASTSURFER containers is provided AND SKIP hippunfold 
# -----------------------------------------------------
sub=03
ses=01
singularity run --cleanenv \
    -B ${freesurfer}:/micapet/freesurfer \
    -B ${BIDS_DIR}:/bids \
    -B ${OUTPUT_DIR}:${OUTPUT_DIR} \
    -B ${FS_LICENSE}:${FS_LICENSE} \
    -B ${TMPDIR}:${TMPDIR} \
    -B "${fastsurfer}":"${fastsurfer}" \
    -B ${FREESURFER_HOME}:${FREESURFER_HOME} \
    --env TMPDIR=${TMPDIR} \
    --env XDG_CACHE_HOME=${TMPDIR} \
    --env FREESURFER_HOME=/micapet/freesurfer \
    ${micapet} \
        --fastsurfer_img ${fastsurfer} \
        --skip_hippunfold \
        --fs_license ${FS_LICENSE} \
        --psf ${psf} \
        --ref_region ${ref_region} \
        --smoothing 5 10 \
        --pvc-method ${pvc_method} \
        /bids ${OUTPUT_DIR} participant \
        --cores ${CORES} \
        --participant-label ${sub} \
        --edge_reg