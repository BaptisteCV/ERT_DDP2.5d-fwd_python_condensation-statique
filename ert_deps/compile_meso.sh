#!/bin/bash
# Compilation de ElectricalResistivity sur le cluster MESO@LR, en une commande, depuis le noeud de connexion :
#
#   bash ert_deps/compile_meso.sh [CHEMIN_DU_CODE]
#
# CHEMIN_DU_CODE : racine du depot ert_ddp2.5d-fwd_python (par defaut : le dossier qui contient ert_deps).
#
# 1) Sur le noeud de connexion (internet) : telecharge Boost, CGAL et SuiteSparse dans ert_deps/install/src.
# 2) Se soumet lui-meme en job SLURM (les noeuds de calcul n'ont pas internet, et on ne compile pas sur le
#    noeud de connexion) : modules, install.sh (SuiteSparse + METIS compiles, makefile.init ecrit), make exec.
# Log du job : ert_deps/compile_meso_<job>.log, qui finit par "Compilation terminee" si tout va bien.
# Une fois les dependances installees, relancer le script ne recompile que le code (quelques minutes).
#
# Variables reglables : PARTITION (cpu-dedicated), QOS (dedicated), ACCOUNT (vide = compte par defaut), JOBS (8),
# MARCH (native : optimise pour le processeur du noeud de compilation ; MARCH= pour du x86-64 generique).
# Si le job est refuse (partition/QOS non autorisee pour ce compte), essayer par exemple : QOS=normal bash ...
set -euo pipefail

SS_VERSION=5.10.1
BOOST_VERSION=1.84.0
CGAL_VERSION=5.5.2

# ---------- Etape 2 : dans le job SLURM ----------
if [ -n "${SLURM_JOB_ID:-}" ]; then
    DEPS_DIR=$1
    CODE_DIR=$2
    JOBS=${SLURM_CPUS_PER_TASK:-8}
    echo "Noeud : $(hostname), $(lscpu | grep 'Model name' | sed 's/ \+/ /g')"

    # Chaine de compilation EasyBuild du cluster (Eigen et Boost viennent de ert_deps, pas des modules)
    module purge
    module load io-local
    module load GCC/14.3.0 \
                FlexiBLAS/3.4.5-GCC-14.3.0 \
                CMake/4.2.3-GCCcore-14.3.0 \
                make/4.4.1-GCCcore-14.3.0
    # Le makefile appelle $(CXX) : un CXX herite de l'environnement (conda, .bashrc) prendrait le pas sur le
    # g++ du module, et module purge ne le reinitialise pas
    [ -n "${CXX:-}" ] && echo "ATTENTION : CXX=$CXX herite de l'environnement, ignore"
    unset CXX CC CXXFLAGS CPPFLAGS CPATH CPLUS_INCLUDE_PATH
    export CXX=g++
    echo "Compilateur : $(command -v g++), $(g++ --version | head -1)"

    # Un SuiteSparse compile contre libblas/liblapack (install.sh lance sans BLAS_LIBS=-lflexiblas) n'est pas
    # recompile par install.sh, et donne a l'edition de liens "libblas.so.3 ... not found" : on le supprime
    SS_PREFIX=${DEPS_PREFIX:-$DEPS_DIR/install}/suitesparse-$SS_VERSION
    if [ -e "$SS_PREFIX/lib/libumfpack.so" ] && ! readelf -d "$SS_PREFIX/lib/libumfpack.so" | grep -q flexiblas; then
        echo "SuiteSparse compile sans FlexiBLAS dans $SS_PREFIX : suppression et recompilation"
        rm -rf "$SS_PREFIX" "${DEPS_PREFIX:-$DEPS_DIR/install}/src/SuiteSparse-$SS_VERSION"
    fi

    # Pas de libblas/liblapack sur le cluster : FlexiBLAS fournit les deux
    BLAS_LIBS=-lflexiblas LAPACK_LIBS=-lflexiblas JOBS=$JOBS bash "$DEPS_DIR/install.sh" "$CODE_DIR"

    # Optimisation pour le processeur du noeud de compilation (comme la compilation de reference sur MESO).
    # Le binaire peut alors planter ("Illegal instruction") sur un noeud plus ancien : MARCH= pour du x86-64 generique.
    MARCH=${MARCH-native}
    if [ -n "$MARCH" ]; then
        sed -i "s|^EXTRA_CXXFLAGS :=.*|EXTRA_CXXFLAGS := -march=$MARCH|" "$CODE_DIR/src/electrical_resistivity/makefile.init"
    fi
    grep '^EXTRA_CXXFLAGS' "$CODE_DIR/src/electrical_resistivity/makefile.init"

    cd "$CODE_DIR/src/electrical_resistivity/Release"
    make clean
    make -j "$JOBS" exec

    echo
    echo "Bibliotheques liees :"
    ldd ElectricalResistivity | grep -E "not found|umfpack|cholmod|metis|flexiblas|gomp|stdc"
    if ldd ElectricalResistivity | grep -q "not found"; then
        echo "ERREUR : bibliotheque introuvable" >&2
        exit 1
    fi
    echo "Compilation terminee : $(pwd)/ElectricalResistivity"
    exit 0
fi

# ---------- Etape 1 : sur le noeud de connexion ----------
# (pwd -P : chemin reel, sans lien symbolique, car il est grave dans le binaire par -rpath ; un lien vers le
# scratch place dans un $HOME rendrait les bibliotheques introuvables pour les autres utilisateurs du dossier)
DEPS_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
CODE_DIR=$(cd "${1:-$DEPS_DIR/..}" && pwd -P)
if [ ! -d "$CODE_DIR/src/electrical_resistivity/Release" ]; then
    echo "ERREUR : $CODE_DIR n'est pas la racine du depot ert_ddp2.5d-fwd_python" >&2
    echo "Usage : bash $0 [CHEMIN_DU_CODE]" >&2
    exit 1
fi
command -v sbatch > /dev/null || { echo "ERREUR : sbatch introuvable (a lancer sur le noeud de connexion MESO)" >&2; exit 1; }

# Memes noms de fichiers que install.sh, qui reutilise ces archives au lieu de les telecharger
SRC=${DEPS_PREFIX:-$DEPS_DIR/install}/src
mkdir -p "$SRC"
cd "$SRC"
# (telechargement dans un .part : une archive interrompue n'est jamais prise pour une archive complete)
download() {
    [ -f "$1" ] && return 0
    echo "=== Telechargement de $1"
    curl -fL -o "$1.part" "$2"
    mv "$1.part" "$1"
}
B=boost_${BOOST_VERSION//./_}
download $B.tar.gz https://archives.boost.io/release/$BOOST_VERSION/source/$B.tar.gz
download CGAL-$CGAL_VERSION.tar.xz https://github.com/CGAL/cgal/releases/download/v$CGAL_VERSION/CGAL-$CGAL_VERSION.tar.xz
download SuiteSparse-$SS_VERSION.tar.gz \
    https://github.com/DrTimothyAldenDavis/SuiteSparse/archive/refs/tags/v$SS_VERSION.tar.gz
echo "Archives pretes dans $SRC"

SBATCH_OPTS=(--job-name=ert_compile
             --partition="${PARTITION:-cpu-dedicated}"
             --cpus-per-task="${JOBS:-8}"
             --mem=8G
             --time=01:00:00
             --output="$DEPS_DIR/compile_meso_%j.log")
[ -n "${QOS-dedicated}" ] && SBATCH_OPTS+=(--qos="${QOS-dedicated}")
[ -n "${ACCOUNT:-}" ] && SBATCH_OPTS+=(--account="$ACCOUNT")
[ -n "${DEPS_PREFIX:-}" ] && SBATCH_OPTS+=(--export=ALL,DEPS_PREFIX="$DEPS_PREFIX")

JOB=$(sbatch --parsable "${SBATCH_OPTS[@]}" "$DEPS_DIR/compile_meso.sh" "$DEPS_DIR" "$CODE_DIR")
echo
echo "Job de compilation soumis : $JOB"
echo "  suivi : squeue -u \$USER     log : $DEPS_DIR/compile_meso_$JOB.log"
echo "  premiere fois ~10-15 min (SuiteSparse), ensuite quelques minutes"
