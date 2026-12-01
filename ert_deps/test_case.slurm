#!/bin/bash
# Cas test de ElectricalResistivity sur le cluster MESO@LR, apres compilation par ert_deps/compile_meso.sh.
# A soumettre depuis la racine du depot :
#
#   sbatch ert_deps/test_case.slurm                 (cas par defaut : testDFN_CS)
#   sbatch ert_deps/test_case.slurm testDFN_EIGEN   (n'importe quel dossier de src/input)
#   sbatch --cpus-per-task=32 ert_deps/test_case.slurm testDFN_CS
#
# La methode (DDP, DDP_EIGEN, DDP_CS) et le maillage sont ceux de src/input/<cas>/Simu.txt.
# Chaque job tourne dans son propre dossier runs/<cas>_<job> a la racine du depot (copie du cas, sorties propres
# au job) : plusieurs personnes peuvent lancer des jobs en meme temps, y compris sur le meme cas.
# Resultats : runs/<cas>_<job>/output/<cas>/ ; log : test_case_<job>.log a la racine du depot.
#
# Meme partition que la compilation : le binaire est compile en -march=native.
#SBATCH --job-name=ert_test
#SBATCH --partition=cpu-dedicated
#SBATCH --qos=dedicated
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=test_case_%j.log
##SBATCH --account=dedicated-cpu@gm_hydro   # optionnel : sans cette ligne, compte par defaut
set -euo pipefail

# Dossier partage : fichiers crees lisibles et modifiables par le groupe
umask 002

cd "$SLURM_SUBMIT_DIR"
CASE=${1:-testDFN_CS}
if [ ! -d "src/input/$CASE" ]; then
    echo "ERREUR : src/input/$CASE n'existe pas (lancer depuis la racine du depot)" >&2
    exit 1
fi
EXE=$SLURM_SUBMIT_DIR/src/electrical_resistivity/Release/ElectricalResistivity
[ -x "$EXE" ] || { echo "ERREUR : $EXE introuvable (compiler avec bash ert_deps/compile_meso.sh)" >&2; exit 1; }

# Modules avec lesquels le binaire a ete compile (libstdc++/libgomp de GCC 14, FlexiBLAS)
module purge
module load io-local
module load GCC/14.3.0 FlexiBLAS/3.4.5-GCC-14.3.0
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Verification des bibliotheques (SuiteSparse de ert_deps/install, effacee si le scratch a ete purge)
if ldd "$EXE" | grep -q "not found"; then
    ldd "$EXE" | grep "not found" >&2
    echo "ERREUR : bibliotheque introuvable, relancer bash ert_deps/compile_meso.sh" >&2
    exit 1
fi

# Dossier de travail propre au job (le code lit ./input/SimuType.txt et ecrit dans ./output/<cas>/)
RUN_DIR=$SLURM_SUBMIT_DIR/runs/${CASE}_${SLURM_JOB_ID}
mkdir -p "$RUN_DIR/input" "$RUN_DIR/output/$CASE"
cp -r "src/input/$CASE" "$RUN_DIR/input/"
printf '%s' "$CASE" > "$RUN_DIR/input/SimuType.txt"

echo "Cas : $CASE ($(sed -n 2p "src/input/$CASE/Simu.txt"), $(sed -n 3p "src/input/$CASE/Simu.txt") x $(sed -n 4p "src/input/$CASE/Simu.txt"))"
echo "Noeud : $(hostname), $OMP_NUM_THREADS threads, utilisateur $USER"
echo "Binaire : $EXE ($(date -r "$EXE" '+%Y-%m-%d %H:%M'))"
echo "Dossier de travail : $RUN_DIR"

cd "$RUN_DIR"
START=$(date +%s.%N)
"$EXE"
END=$(date +%s.%N)
echo "Termine en $(awk "BEGIN{printf \"%.2f\", $END - $START}") s. $(ls output/"$CASE" | wc -l) fichiers dans $RUN_DIR/output/$CASE"
