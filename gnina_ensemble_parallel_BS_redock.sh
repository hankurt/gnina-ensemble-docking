#!/bin/bash
#
# GNINA Redocking Script for Single Receptor
# Description: Redocks a ligand to a single receptor structure using binding site
#              residues to define the search box
#

set -e  # Exit on error

source /etc/profile.d/modules.sh 2>/dev/null || true
module load gnina

# =============================================================================
# CONFIGURATION - Modify these as needed
# =============================================================================
WORKDIR="$(pwd)"
RECEPTOR_PDB="${WORKDIR}/_nolig.pdb"               # Single receptor file
LIGAND="${WORKDIR}/AP5_rigid.pdbqt"                # Your ligand file
OUTPUT_DIR="${WORKDIR}/gnina_results_redock"
GNINA_BIN="gnina.1.3.2"                         # or just "gnina" if in PATH

# Binding site residues (space-separated)
BS_RESIDUES=""

# Docking parameters
EXHAUSTIVENESS=32   # Higher for better sampling
NUM_MODES=10        # 10 poses
AUTOBOX_ADD=4       # Default padding
SEED=0

# =============================================================================
# SETUP
# =============================================================================
echo "=============================================="
echo "GNINA Redocking for Single Receptor"
echo "=============================================="
echo "Working directory: ${WORKDIR}"
echo "Receptor: ${RECEPTOR_PDB}"
echo "Ligand: ${LIGAND}"
echo "Binding site residues: ${BS_RESIDUES}"
echo "Output directory: ${OUTPUT_DIR}"
echo "Poses: ${NUM_MODES}"
echo "Exhaustiveness: ${EXHAUSTIVENESS}"
echo "Autobox padding: ${AUTOBOX_ADD} A"
echo "=============================================="

# Create output directory
mkdir -p "${OUTPUT_DIR}"

cd "${WORKDIR}"

# Verify inputs exist
if [ ! -f "${LIGAND}" ]; then
    echo "ERROR: Ligand file not found: ${LIGAND}"
    exit 1
fi

if [ ! -f "${RECEPTOR_PDB}" ]; then
    echo "ERROR: Receptor file not found: ${RECEPTOR_PDB}"
    exit 1
fi

# =============================================================================
# EXTRACT BINDING SITE RESIDUES
# =============================================================================
echo ""
echo "Extracting binding site residues..."

BS_PDB="${OUTPUT_DIR}/binding_site.pdb"
> "${BS_PDB}"

for RESNUM in ${BS_RESIDUES}; do
    awk -v resnum="${RESNUM}" '
        /^ATOM/ {
            rnum = substr($0, 23, 4) + 0
            if (rnum == resnum) print
        }
    ' "${RECEPTOR_PDB}" >> "${BS_PDB}"
done

# Check if BS PDB was created and has content
if [ ! -s "${BS_PDB}" ]; then
    echo "ERROR: Could not extract binding site residues"
    exit 1
fi

NUM_BS_ATOMS=$(wc -l < "${BS_PDB}")
echo "Extracted ${NUM_BS_ATOMS} atoms from binding site"

# =============================================================================
# RUN GNINA DOCKING (output to PDBQT to preserve atom names)
# =============================================================================
echo ""
echo "Running GNINA docking..."

OUTPUT_PDBQT="${OUTPUT_DIR}/redocked.pdbqt"
LOG_FILE="${OUTPUT_DIR}/docking.log"

${GNINA_BIN} \
    -r "${RECEPTOR_PDB}" \
    -l "${LIGAND}" \
    --autobox_ligand "${BS_PDB}" \
    --autobox_add ${AUTOBOX_ADD} \
    --exhaustiveness ${EXHAUSTIVENESS} \
    --num_modes ${NUM_MODES} \
    --seed ${SEED} \
    -o "${OUTPUT_PDBQT}" \
    --log "${LOG_FILE}"

echo "Docking complete!"

# =============================================================================
# CREATE COMPLEX PDB WITH ALL POSES FROM PDBQT OUTPUT
# =============================================================================
echo ""
echo "Creating complex PDB with all poses..."

COMPLEX_PDB="${OUTPUT_DIR}/redocked_complex.pdb"
> "${COMPLEX_PDB}"

MODEL_NUM=0
IN_MODEL=0

while IFS= read -r line; do
    # Detect start of a new model
    if [[ "${line}" == MODEL* ]]; then
        MODEL_NUM=$((MODEL_NUM + 1))
        IN_MODEL=1
        echo "MODEL ${MODEL_NUM}" >> "${COMPLEX_PDB}"
        # Write receptor ATOM lines
        grep "^ATOM\|^TER" "${RECEPTOR_PDB}" >> "${COMPLEX_PDB}"
        continue
    fi

    # Detect end of a model
    if [[ "${line}" == ENDMDL* ]]; then
        IN_MODEL=0
        echo "ENDMDL" >> "${COMPLEX_PDB}"
        continue
    fi

    # Inside a model: write ligand ATOM lines as HETATM
    if [ ${IN_MODEL} -eq 1 ] && [[ "${line}" == ATOM* ]]; then
        # Replace "ATOM  " with "HETATM" (preserving the rest of the PDB columns)
        echo "HETATM${line:6}" >> "${COMPLEX_PDB}"
    fi

done < "${OUTPUT_PDBQT}"

echo "END" >> "${COMPLEX_PDB}"

echo "Created complex with ${MODEL_NUM} models"

# =============================================================================
# ALSO EXTRACT INDIVIDUAL POSE PDB FILES (optional, useful for RMSD)
# =============================================================================
echo ""
echo "Extracting individual pose PDB files..."

MODEL_NUM=0
POSE_FILE=""

while IFS= read -r line; do
    if [[ "${line}" == MODEL* ]]; then
        MODEL_NUM=$((MODEL_NUM + 1))
        POSE_FILE="${OUTPUT_DIR}/pose_${MODEL_NUM}.pdb"
        > "${POSE_FILE}"
        continue
    fi
    if [[ "${line}" == ENDMDL* ]]; then
        POSE_FILE=""
        continue
    fi
    if [ -n "${POSE_FILE}" ] && [[ "${line}" == ATOM* ]]; then
        echo "HETATM${line:6}" >> "${POSE_FILE}"
    fi
done < "${OUTPUT_PDBQT}"

echo "Extracted ${MODEL_NUM} individual pose files"

cd "${WORKDIR}"

# =============================================================================
# PRINT RESULTS
# =============================================================================
echo ""
echo "=============================================="
echo "REDOCKING COMPLETE!"
echo "=============================================="
echo ""
echo "Output files:"
echo "  - Docked poses (PDBQT):  ${OUTPUT_PDBQT}"
echo "  - Complex (PDB):         ${COMPLEX_PDB}"
echo "  - Individual poses:      ${OUTPUT_DIR}/pose_*.pdb"
echo "  - Binding site (PDB):    ${BS_PDB}"
echo "  - Docking log:           ${LOG_FILE}"
echo ""
echo "To view in VMD:"
echo "  vmd ${COMPLEX_PDB}"
echo ""
echo "To view in PyMOL:"
echo "  pymol ${COMPLEX_PDB}"
echo ""

# Print scores from log
echo "Docking scores:"
echo "----------------------------------------"
grep -A ${NUM_MODES} "mode" "${LOG_FILE}" | head -$((NUM_MODES + 2)) || true
echo ""

# Print scores from PDBQT REMARK lines
echo ""
echo "Detailed scores per pose:"
echo "----------------------------------------"
grep -E "^(MODEL|REMARK (minimized|CNN))" "${OUTPUT_PDBQT}" | \
    awk '/^MODEL/{model=$2} /minimizedAffinity/{aff=$3} /CNNscore/{cnn=$3} /CNNaffinity/{print "Pose " model ": Affinity=" aff " CNNscore=" cnn " CNNaffinity=" $3}'
echo ""
