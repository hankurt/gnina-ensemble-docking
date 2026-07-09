#!/bin/bash
#
# run.sh - Configuration wrapper for GNINA ensemble docking
# Modify the variables below and run: bash run.sh
#

# =============================================================================
# CONFIGURE YOUR RUN HERE
# =============================================================================

RECEPTOR_DIR="selected_best_structures"
LIGAND="AP5_rigid.pdbqt"
BS_RESIDUES=""

OUTPUT_DIR="gnina_results"
CONCAT="concat.pdb"
TCL_SCRIPT="calc_RMSD_lig-complex.tcl"
REFERENCE="ref.pdb"

EXHAUSTIVENESS=32
NUM_MODES=10
AUTOBOX_ADD=4
SEED=0
CPU=8    # Number of CPU cores for GNINA (leave empty for all available)

START_MODEL=0
END_MODEL=129

# Uncomment to enable minimization:
# MINIMIZE="--minimize"
MINIMIZE=""

# =============================================================================
# RUN (no need to modify below)
# =============================================================================

# Build optional flags
OPTIONAL_FLAGS="${MINIMIZE}"
[ -n "${CPU}" ] && OPTIONAL_FLAGS="${OPTIONAL_FLAGS} --cpu ${CPU}"

bash gnina_ensemble_parallel_BS.sh \
    -r "${RECEPTOR_DIR}" \
    -l "${LIGAND}" \
    -b "${BS_RESIDUES}" \
    -o "${OUTPUT_DIR}" \
    -c "${CONCAT}" \
    -t "${TCL_SCRIPT}" \
    -R "${REFERENCE}" \
    -e ${EXHAUSTIVENESS} \
    -n ${NUM_MODES} \
    -p ${AUTOBOX_ADD} \
    -s ${SEED} \
    --start ${START_MODEL} \
    --end ${END_MODEL} \
    ${OPTIONAL_FLAGS}
