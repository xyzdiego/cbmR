#!/usr/bin/env bash
# Local verification pipeline (unit tests, Valgrind, and ASan/UBSan) for cbmR

set -euo pipefail

RUN_VALGRIND=false
RUN_ASAN=false

for arg in "$@"; do
  case "$arg" in
    --valgrind)
      RUN_VALGRIND=true
      ;;
    --asan)
      RUN_ASAN=true
      ;;
    --full)
      RUN_VALGRIND=true
      RUN_ASAN=true
      ;;
    *)
      echo "Usage: $0 [--valgrind] [--asan] [--full]"
      exit 1
      ;;
  esac
done

# Locate system HiGHS or build a local scratch copy for fast repeated checks
SCRATCH_HIGHS="${CBMR_HIGHS_DIR:-/tmp/cbmr_highs_scratch}"
HAS_SYS_HIGHS=false
if [[ -n "${HIGHS_INC:-}" && -n "${HIGHS_LIB:-}" ]]; then
  HAS_SYS_HIGHS=true
elif command -v pkg-config >/dev/null 2>&1 && pkg-config --exists highs; then
  HAS_SYS_HIGHS=true
elif [[ -f "/usr/include/highs/Highs.h" || \
        -f "/usr/local/include/highs/Highs.h" || \
        -f "/opt/homebrew/include/highs/Highs.h" ]]; then
  HAS_SYS_HIGHS=true
fi

if [[ "$HAS_SYS_HIGHS" == false ]]; then
  if [[ ! -f "${SCRATCH_HIGHS}/include/highs/Highs.h" ]]; then
    echo "System HiGHS not found; building scratch copy in ${SCRATCH_HIGHS}..."
    if ! command -v git >/dev/null 2>&1 ||
       ! command -v cmake >/dev/null 2>&1; then
      echo "ERROR: Install HiGHS (or git + cmake for a local build)." >&2
      exit 1
    fi
    HIGHS_SRC="${SCRATCH_HIGHS}/src"
    rm -rf "$HIGHS_SRC"
    mkdir -p "$SCRATCH_HIGHS"
    git clone --depth 1 --branch v1.16.0 \
      https://github.com/ERGO-Code/HiGHS.git "$HIGHS_SRC"
    cmake -S "$HIGHS_SRC" -B "${HIGHS_SRC}/build" \
      -DCMAKE_BUILD_TYPE=Release \
      -DBUILD_SHARED_LIBS=ON \
      -DFORTRAN=OFF \
      -DBUILD_TESTING=OFF \
      -DCMAKE_INSTALL_LIBDIR=lib \
      -DCMAKE_INSTALL_PREFIX="$SCRATCH_HIGHS"
    cmake --build "${HIGHS_SRC}/build" --parallel
    cmake --install "${HIGHS_SRC}/build"
    rm -rf "$HIGHS_SRC"
  fi
  INC_H="${SCRATCH_HIGHS}/include:${SCRATCH_HIGHS}/include/highs"
  export HIGHS_INC="${SCRATCH_HIGHS}/include/highs"
  export HIGHS_LIB="${SCRATCH_HIGHS}/lib"
  export CPLUS_INCLUDE_PATH="${INC_H}:${CPLUS_INCLUDE_PATH:-}"
  export LIBRARY_PATH="${SCRATCH_HIGHS}/lib:${LIBRARY_PATH:-}"
  export LD_LIBRARY_PATH="${SCRATCH_HIGHS}/lib:${LD_LIBRARY_PATH:-}"
elif [[ -d "/usr/include/highs" ]]; then
  export CPLUS_INCLUDE_PATH="/usr/include/highs:${CPLUS_INCLUDE_PATH:-}"
fi
export PKG_BUILD_EXTRA_FLAGS="false"

echo "[1/4] Regenerating Rcpp exports and roxygen2 documentation..."
Rscript --vanilla -e '
  Rcpp::compileAttributes()
  roxygen2::roxygenise()
'

echo "[2/4] Running testthat unit test suite..."
Rscript --vanilla -e '
  devtools::test(stop_on_failure = TRUE)
'

if [[ "$RUN_VALGRIND" == true ]]; then
  echo "[3/4] Running Valgrind memcheck over unit tests..."
  if ! command -v valgrind >/dev/null 2>&1; then
    echo "ERROR: valgrind is not installed." >&2
    exit 1
  fi

  Rscript --vanilla -e 'pkgbuild::compile_dll(force = TRUE, debug = FALSE)'

  SCRATCH_DBG="${CBMR_DEBUGINFO_DIR:-/tmp/cbmr_debuginfo}"
  VG_OPTS="--tool=memcheck --leak-check=full"
  VG_OPTS="${VG_OPTS} --show-leak-kinds=definite"
  VG_OPTS="${VG_OPTS} --errors-for-leak-kinds=definite --error-exitcode=1"
  if [[ -d "$SCRATCH_DBG" ]]; then
    VG_OPTS="${VG_OPTS} --extra-debuginfo-path=${SCRATCH_DBG}"
  fi

  R --vanilla -d "valgrind ${VG_OPTS}" \
    -e 'devtools::load_all(); testthat::test_local(stop_on_failure = TRUE)'
else
  echo "[3/4] Skipping Valgrind (pass --valgrind or --full to enable)."
fi

if [[ "$RUN_ASAN" == true ]]; then
  echo "[4/4] Building and testing under ASan and UBSan..."
  TMP_MAKEVARS=$(mktemp /tmp/Makevars_asan.XXXXXX)
  trap 'rm -f "$TMP_MAKEVARS"' EXIT

  cat << 'EOF' > "$TMP_MAKEVARS"
SAN_FLAGS = -fsanitize=address,undefined -fno-omit-frame-pointer -O1 -g -fno-lto
CXX17FLAGS = $(SAN_FLAGS) -fpic
CXX20FLAGS = $(SAN_FLAGS) -fpic
CXXFLAGS = $(SAN_FLAGS) -fpic
CFLAGS = $(SAN_FLAGS) -fpic
SHLIB_CXX17LDFLAGS = -shared $(SAN_FLAGS)
SHLIB_CXX20LDFLAGS = -shared $(SAN_FLAGS)
SHLIB_CXXLDFLAGS = -shared $(SAN_FLAGS)
LDFLAGS = $(SAN_FLAGS)
EOF

  ASAN_LIB=$(readlink -f "$(g++ -print-file-name=libasan.so)")
  UBSAN_LIB=$(readlink -f "$(g++ -print-file-name=libubsan.so)")
  export ASAN_OPTIONS="detect_leaks=0:alloc_dealloc_mismatch=0"
  export UBSAN_OPTIONS="print_stacktrace=1:halt_on_error=1"
  export R_MAKEVARS_USER="$TMP_MAKEVARS"
  rm -f src/*.o src/*.so

  LD_PRELOAD="${ASAN_LIB}:${UBSAN_LIB}" Rscript --vanilla -e '
    pkgbuild::compile_dll(force = TRUE)
    devtools::load_all()
    testthat::test_local(stop_on_failure = TRUE)
  '

  unset R_MAKEVARS_USER ASAN_OPTIONS UBSAN_OPTIONS
  rm -f src/*.o src/*.so
  echo "Rebuilding non-instrumented shared library..."
  Rscript --vanilla -e 'pkgbuild::compile_dll(force = TRUE, debug = FALSE)'
else
  echo "[4/4] Skipping ASan/UBSan (pass --asan or --full to enable)."
fi

echo "Verification pipeline completed successfully."
