#!/bin/bash
#
# GNINA ensemble docking over receptor conformations
# Description: Docks a ligand to receptor conformations using binding site
#              residues to define the search box with minimization
#

set -e  # Exit on error

# =============================================================================
# USAGE / HELP
# =============================================================================
usage() {
    cat <<EOF
Usage: $(basename "$0") [OPTIONS]

GNINA Ensemble Docking with Binding Site Box Definition

Required options:
  -r, --receptor-dir DIR       Directory containing receptor PDB files (numbered: 0.pdb, 1.pdb, ...)
  -l, --ligand FILE            Ligand file (PDBQT or MOL2 format)
  -b, --bs-residues "R1 R2.."  Binding site residues (space-separated, in quotes)

Optional options:
  -o, --output-dir DIR         Output directory (default: gnina_results)
  -c, --concat FILE            Concatenated complex output (default: concat.pdb in WORKDIR)
  -t, --tcl-script FILE        VMD TCL script for RMSD calculation
  -R, --reference FILE         Reference PDB for RMSD (e.g., ref.pdb)
  -g, --gnina-bin NAME         GNINA binary name (default: gnina.1.3.2)
  -e, --exhaustiveness INT     Exhaustiveness (default: 32)
  -n, --num-modes INT          Number of poses per receptor (default: 10)
  -p, --autobox-add FLOAT      Autobox padding in Angstrom (default: 4)
  -s, --seed INT               Random seed (default: 0)
      --start INT              Start model index (default: 0)
      --end INT                End model index (default: 129)
      --minimize               Enable GNINA minimization
      --cpu INT                Number of CPU cores for GNINA (default: all available)
  -h, --help                   Show this help message

Example:
  $(basename "$0") \\
    -r selected_best_structures \\
    -l AP5_rigid.pdbqt \\
    -b "16 17 18 19 20 21 22 38 39 42 60 64 66 91 94 98 124 125 128 138 139 141 142 161 172 200 201" \\
    -o gnina_results \\
    -c concat.pdb \\
    -t calc_RMSD_lig-complex.tcl \\
    -R ref.pdb \\
    -e 32 -n 10 --start 0 --end 129

EOF
    exit 0
}

# =============================================================================
# DEFAULT CONFIGURATION
# =============================================================================
WORKDIR="$(pwd)"
RECEPTOR_DIR=""
LIGAND=""
BS_RESIDUES=""
OUTPUT_DIR="${WORKDIR}/gnina_results"
CONCAT_FILE="${WORKDIR}/concat.pdb"
TCL_SCRIPT=""
REFERENCE=""
GNINA_BIN="gnina.1.3.2"
EXHAUSTIVENESS=32
NUM_MODES=10
AUTOBOX_ADD=4
SEED=0
START_MODEL=0
END_MODEL=129
MINIMIZE=0
CPU=""

# =============================================================================
# PARSE COMMAND-LINE ARGUMENTS
# =============================================================================
if [ $# -eq 0 ]; then
    usage
fi

while [[ $# -gt 0 ]]; do
    case "$1" in
        -r|--receptor-dir)
            RECEPTOR_DIR="$2"; shift 2 ;;
        -l|--ligand)
            LIGAND="$2"; shift 2 ;;
        -b|--bs-residues)
            BS_RESIDUES="$2"; shift 2 ;;
        -o|--output-dir)
            OUTPUT_DIR="$2"; shift 2 ;;
        -c|--concat)
            CONCAT_FILE="$2"; shift 2 ;;
        -t|--tcl-script)
            TCL_SCRIPT="$2"; shift 2 ;;
        -R|--reference)
            REFERENCE="$2"; shift 2 ;;
        -g|--gnina-bin)
            GNINA_BIN="$2"; shift 2 ;;
        -e|--exhaustiveness)
            EXHAUSTIVENESS="$2"; shift 2 ;;
        -n|--num-modes)
            NUM_MODES="$2"; shift 2 ;;
        -p|--autobox-add)
            AUTOBOX_ADD="$2"; shift 2 ;;
        -s|--seed)
            SEED="$2"; shift 2 ;;
        --start)
            START_MODEL="$2"; shift 2 ;;
        --end)
            END_MODEL="$2"; shift 2 ;;
        --minimize)
            MINIMIZE=1; shift ;;
        --cpu)
            CPU="$2"; shift 2 ;;
        -h|--help)
            usage ;;
        *)
            echo "ERROR: Unknown option: $1"
            usage ;;
    esac
done

# =============================================================================
# VALIDATE REQUIRED INPUTS
# =============================================================================
if [ -z "${RECEPTOR_DIR}" ]; then
    echo "ERROR: Receptor directory is required (-r)"
    exit 1
fi
if [ -z "${LIGAND}" ]; then
    echo "ERROR: Ligand file is required (-l)"
    exit 1
fi
if [ -z "${BS_RESIDUES}" ]; then
    echo "ERROR: Binding site residues are required (-b)"
    exit 1
fi

# Make paths absolute
[[ "${RECEPTOR_DIR}" != /* ]] && RECEPTOR_DIR="${WORKDIR}/${RECEPTOR_DIR}"
[[ "${LIGAND}" != /* ]] && LIGAND="${WORKDIR}/${LIGAND}"
[[ "${OUTPUT_DIR}" != /* ]] && OUTPUT_DIR="${WORKDIR}/${OUTPUT_DIR}"
[[ "${CONCAT_FILE}" != /* ]] && CONCAT_FILE="${WORKDIR}/${CONCAT_FILE}"
[[ -n "${TCL_SCRIPT}" && "${TCL_SCRIPT}" != /* ]] && TCL_SCRIPT="${WORKDIR}/${TCL_SCRIPT}"
[[ -n "${REFERENCE}" && "${REFERENCE}" != /* ]] && REFERENCE="${WORKDIR}/${REFERENCE}"

# Check files/dirs exist
if [ ! -d "${RECEPTOR_DIR}" ]; then
    echo "ERROR: Receptor directory not found: ${RECEPTOR_DIR}"
    exit 1
fi
if [ ! -f "${LIGAND}" ]; then
    echo "ERROR: Ligand file not found: ${LIGAND}"
    exit 1
fi
if [ -n "${TCL_SCRIPT}" ] && [ ! -f "${TCL_SCRIPT}" ]; then
    echo "ERROR: TCL script not found: ${TCL_SCRIPT}"
    exit 1
fi
if [ -n "${REFERENCE}" ] && [ ! -f "${REFERENCE}" ]; then
    echo "ERROR: Reference structure not found: ${REFERENCE}"
    exit 1
fi

# Determine output format based on ligand extension
LIGAND_EXT="${LIGAND##*.}"
if [[ "${LIGAND_EXT}" == "pdbqt" ]]; then
    OUT_EXT="pdbqt"
else
    OUT_EXT="sdf"
fi

# Load modules
source /etc/profile.d/modules.sh 2>/dev/null || true
module load gnina 2>/dev/null || true

# =============================================================================
# FIND RECEPTOR FILES
# =============================================================================
RECEPTORS=()
for i in $(seq ${START_MODEL} ${END_MODEL}); do
    if [ -f "${RECEPTOR_DIR}/${i}.pdb" ]; then
        RECEPTORS+=("$i")
    fi
done

NUM_RECEPTORS=${#RECEPTORS[@]}

if [ ${NUM_RECEPTORS} -eq 0 ]; then
    echo "ERROR: No receptor files found in range ${START_MODEL}-${END_MODEL}"
    exit 1
fi

# =============================================================================
# PRINT CONFIGURATION
# =============================================================================
echo "=============================================="
echo "GNINA ensemble docking over receptor conformations"
echo "=============================================="
echo "Working directory:    ${WORKDIR}"
echo "Receptor directory:   ${RECEPTOR_DIR}"
echo "Number of receptors:  ${NUM_RECEPTORS}"
echo "Ligand:               ${LIGAND}"
echo "Ligand format:        ${LIGAND_EXT} (output: ${OUT_EXT})"
echo "Binding site residues: ${BS_RESIDUES}"
echo "Output directory:     ${OUTPUT_DIR}"
echo "Concat output:        ${CONCAT_FILE}"
echo "Poses per receptor:   ${NUM_MODES}"
echo "Exhaustiveness:       ${EXHAUSTIVENESS}"
echo "Autobox padding:      ${AUTOBOX_ADD} A"
echo "Minimization:         $([ ${MINIMIZE} -eq 1 ] && echo 'ENABLED' || echo 'DISABLED')"
echo "Model range:          ${START_MODEL} to ${END_MODEL}"
echo "Seed:                 ${SEED}"
if [ -n "${CPU}" ]; then
    echo "CPU cores:            ${CPU}"
else
    echo "CPU cores:            all available"
fi
if [ -n "${TCL_SCRIPT}" ]; then
    echo "TCL RMSD script:      ${TCL_SCRIPT}"
fi
if [ -n "${REFERENCE}" ]; then
    echo "Reference structure:  ${REFERENCE}"
fi
echo "=============================================="
echo ""
echo "Found ${NUM_RECEPTORS} receptor structures in range ${START_MODEL}-${END_MODEL}"
echo ""

# Create output directories
mkdir -p "${OUTPUT_DIR}/${OUT_EXT}"
mkdir -p "${OUTPUT_DIR}/complexes"
mkdir -p "${OUTPUT_DIR}/logs"
mkdir -p "${OUTPUT_DIR}/bs_pdb"

cd "${WORKDIR}"

# =============================================================================
# FUNCTION: Extract binding site residues from receptor PDB
# =============================================================================
extract_binding_site() {
    local RECEPTOR_PDB=$1
    local OUTPUT_BS_PDB=$2
    local RESIDUES=$3

    > "${OUTPUT_BS_PDB}"

    for RESNUM in ${RESIDUES}; do
        awk -v resnum="${RESNUM}" '
            /^ATOM/ {
                rnum = substr($0, 23, 4) + 0
                if (rnum == resnum) print
            }
        ' "${RECEPTOR_PDB}" >> "${OUTPUT_BS_PDB}"
    done
}

# =============================================================================
# FUNCTION: Create complex PDB from PDBQT output
# =============================================================================
create_complex_from_pdbqt() {
    local RECEPTOR_PDB=$1
    local OUTPUT_PDBQT=$2
    local COMPLEX_PDB=$3

    > "${COMPLEX_PDB}"

    local MODEL_NUM=0
    local IN_MODEL=0

    while IFS= read -r line; do
        if [[ "${line}" == MODEL* ]]; then
            MODEL_NUM=$((MODEL_NUM + 1))
            IN_MODEL=1
            echo "MODEL ${MODEL_NUM}" >> "${COMPLEX_PDB}"
            grep "^ATOM\|^TER" "${RECEPTOR_PDB}" >> "${COMPLEX_PDB}"
            continue
        fi
        if [[ "${line}" == ENDMDL* ]]; then
            IN_MODEL=0
            echo "ENDMDL" >> "${COMPLEX_PDB}"
            continue
        fi
        if [ ${IN_MODEL} -eq 1 ] && [[ "${line}" == ATOM* ]]; then
            echo "HETATM${line:6}" >> "${COMPLEX_PDB}"
        fi
    done < "${OUTPUT_PDBQT}"

    echo "END" >> "${COMPLEX_PDB}"
}

# =============================================================================
# FUNCTION: Create complex PDB from SDF output (using obabel)
# =============================================================================
create_complex_from_sdf() {
    local RECEPTOR_PDB=$1
    local OUTPUT_SDF=$2
    local COMPLEX_PDB=$3
    local N_MODES=$4

    > "${COMPLEX_PDB}"

    cd "${OUTPUT_DIR}/complexes"
    obabel "${OUTPUT_SDF}" -O pose_temp.pdb -m 2>/dev/null

    for i in $(seq 1 ${N_MODES}); do
        POSE_FILE="pose_temp${i}.pdb"
        if [ -f "${POSE_FILE}" ]; then
            echo "MODEL ${i}" >> "${COMPLEX_PDB}"
            grep "^ATOM" "${RECEPTOR_PDB}" >> "${COMPLEX_PDB}"
            grep "^HETATM" "${POSE_FILE}" >> "${COMPLEX_PDB}"
            echo "ENDMDL" >> "${COMPLEX_PDB}"
            rm "${POSE_FILE}"
        fi
    done

    # Clean up any remaining temp files
    rm -f pose_temp*.pdb

    cd "${WORKDIR}"
}

# =============================================================================
# DOCKING LOOP
# =============================================================================
echo "Starting docking..."
echo ""

for RECEPTOR_ID in "${RECEPTORS[@]}"; do
    RECEPTOR_PDB="${RECEPTOR_DIR}/${RECEPTOR_ID}.pdb"
    BS_PDB="${OUTPUT_DIR}/bs_pdb/${RECEPTOR_ID}_bs.pdb"
    OUTPUT_DOCKED="${OUTPUT_DIR}/${OUT_EXT}/${RECEPTOR_ID}_docked.${OUT_EXT}"
    LOG_FILE="${OUTPUT_DIR}/logs/${RECEPTOR_ID}_docking.log"
    COMPLEX_PDB="${OUTPUT_DIR}/complexes/${RECEPTOR_ID}_complex.pdb"

    echo "Processing receptor ${RECEPTOR_ID}..."

    # Skip if already done
    if [ -f "${COMPLEX_PDB}" ]; then
        echo "  Skipping - already completed"
        continue
    fi

    # Extract binding site residues for this receptor
    echo "  Extracting binding site residues..."
    extract_binding_site "${RECEPTOR_PDB}" "${BS_PDB}" "${BS_RESIDUES}"

    # Check if BS PDB was created and has content
    if [ ! -s "${BS_PDB}" ]; then
        echo "  WARNING: Empty binding site PDB for receptor ${RECEPTOR_ID}, skipping..."
        continue
    fi

    # Build GNINA command
    GNINA_CMD="${GNINA_BIN} \
        -r ${RECEPTOR_PDB} \
        -l ${LIGAND} \
        --autobox_ligand ${BS_PDB} \
        --autobox_add ${AUTOBOX_ADD} \
        --exhaustiveness ${EXHAUSTIVENESS} \
        --num_modes ${NUM_MODES} \
        --seed ${SEED} \
        -o ${OUTPUT_DOCKED} \
        --log ${LOG_FILE}"

    if [ ${MINIMIZE} -eq 1 ]; then
        GNINA_CMD="${GNINA_CMD} --minimize"
    fi

    if [ -n "${CPU}" ]; then
        GNINA_CMD="${GNINA_CMD} --cpu ${CPU}"
    fi

    # Run GNINA
    eval ${GNINA_CMD}

    # Create complex PDB based on output format
    if [[ "${OUT_EXT}" == "pdbqt" ]]; then
        create_complex_from_pdbqt "${RECEPTOR_PDB}" "${OUTPUT_DOCKED}" "${COMPLEX_PDB}"
    else
        create_complex_from_sdf "${RECEPTOR_PDB}" "${OUTPUT_DOCKED}" "${COMPLEX_PDB}" "${NUM_MODES}"
    fi

    echo "  Done - poses saved to ${COMPLEX_PDB}"
done

echo ""
echo "=============================================="
echo "Docking complete!"
echo "=============================================="

# =============================================================================
# CONCATENATE ALL COMPLEXES
# =============================================================================
echo ""
echo "Concatenating all complexes in numerical order..."

> "${CONCAT_FILE}"
MODEL_COUNT=0

for RECEPTOR_ID in "${RECEPTORS[@]}"; do
    COMPLEX_PDB="${OUTPUT_DIR}/complexes/${RECEPTOR_ID}_complex.pdb"

    if [ ! -f "${COMPLEX_PDB}" ]; then
        echo "WARNING: Missing complex file for receptor ${RECEPTOR_ID}"
        continue
    fi

    # Read each model from the complex and renumber globally
    while IFS= read -r line; do
        if [[ "${line}" == MODEL* ]]; then
            MODEL_COUNT=$((MODEL_COUNT + 1))
            echo "MODEL     ${MODEL_COUNT}" >> "${CONCAT_FILE}"
        elif [[ "${line}" == END ]]; then
            # Skip individual END lines; we add one at the very end
            continue
        else
            echo "${line}" >> "${CONCAT_FILE}"
        fi
    done < "${COMPLEX_PDB}"
done

echo "END" >> "${CONCAT_FILE}"

echo ""
echo "Total models in concatenated file: ${MODEL_COUNT}"
echo "Expected: $((NUM_RECEPTORS * NUM_MODES)) (${NUM_RECEPTORS} receptors x ${NUM_MODES} poses)"

# =============================================================================
# RMSD CALCULATION (if TCL script provided)
# =============================================================================
if [ -n "${TCL_SCRIPT}" ]; then
    echo ""
    echo "=============================================="
    echo "Running RMSD calculation..."
    echo "=============================================="

    export CONCAT_FILE
    if [ -n "${REFERENCE}" ]; then
        export REF_FILE="${REFERENCE}"
    fi

    vmd -dispdev text -e "${TCL_SCRIPT}" || {
        echo "WARNING: VMD RMSD calculation failed or VMD not available."
        echo "You can run it manually: vmd -dispdev text -e ${TCL_SCRIPT}"
    }

    # Sort RMSD results if output file exists
    if [ -f "${WORKDIR}/rmsd_lig.txt" ]; then
        echo ""
        echo "Sorting RMSD results..."
        sort -nk2 "${WORKDIR}/rmsd_lig.txt" > "${WORKDIR}/sorted_rmsd_lig.txt"
        echo "Sorted RMSD saved to: ${WORKDIR}/sorted_rmsd_lig.txt"
    fi
fi

# =============================================================================
# SUMMARY
# =============================================================================
echo ""
echo "=============================================="
echo "ENSEMBLE DOCKING COMPLETE!"
echo "=============================================="
echo ""
echo "Output files:"
echo "  - Docked poses (${OUT_EXT}):  ${OUTPUT_DIR}/${OUT_EXT}/"
echo "  - Individual complexes:   ${OUTPUT_DIR}/complexes/"
echo "  - Docking logs:           ${OUTPUT_DIR}/logs/"
echo "  - Binding site PDBs:      ${OUTPUT_DIR}/bs_pdb/"
echo "  - Concatenated complex:   ${CONCAT_FILE}"
echo "  - Total models:           ${MODEL_COUNT}"
echo ""
echo "To view in VMD:"
echo "  vmd ${CONCAT_FILE}"
echo ""
echo "To view in PyMOL:"
echo "  pymol ${CONCAT_FILE}"
echo ""

# =============================================================================
# SCORE SUMMARY TABLE
# =============================================================================
echo "=============================================="
echo "Summary of all docking scores:"
echo "=============================================="

if [[ "${OUT_EXT}" == "pdbqt" ]]; then
    printf "%-12s %-6s %-12s %-10s %-12s\n" "Receptor" "Pose" "Affinity" "CNNscore" "CNNaffinity"
    echo "--------------------------------------------------------------"
    for RECEPTOR_ID in "${RECEPTORS[@]}"; do
        DOCKED="${OUTPUT_DIR}/${OUT_EXT}/${RECEPTOR_ID}_docked.pdbqt"
        [ ! -f "${DOCKED}" ] && continue
        grep -E "^(MODEL|REMARK (minimized|CNN))" "${DOCKED}" | \
            awk -v rec="${RECEPTOR_ID}" '
                /^MODEL/{model=$2}
                /minimizedAffinity/{aff=$3}
                /CNNscore/{cnn=$3}
                /CNNaffinity/{printf "%-12s %-6s %-12s %-10s %-12s\n", rec, model, aff, cnn, $3}
            '
    done
else
    echo "(Score parsing for SDF output: check individual log files in ${OUTPUT_DIR}/logs/)"
    echo ""
    echo "Top scores from log files:"
    echo "--------------------------------------------------------------"
    for RECEPTOR_ID in "${RECEPTORS[@]}"; do
        LOG="${OUTPUT_DIR}/logs/${RECEPTOR_ID}_docking.log"
        [ ! -f "${LOG}" ] && continue
        echo "--- Receptor ${RECEPTOR_ID} ---"
        grep -A ${NUM_MODES} "mode" "${LOG}" | head -$((NUM_MODES + 2)) 2>/dev/null || true
        echo ""
    done
fi

echo ""