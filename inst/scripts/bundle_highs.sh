#!/usr/bin/env bash
# Package a trimmed C++ source archive of HiGHS v1.16.0 into src/

set -euo pipefail

HIGHS_TAG="${HIGHS_TAG:-v1.16.0}"
OUT_TAR="src/highs_src.tar.gz"
SCRATCH_BASE="${CBMR_HIGHS_DIR:-/tmp/cbmr_highs_scratch}"
STAGE_DIR=$(mktemp -d /tmp/cbmr_highs_bundle.XXXXXX)
trap 'rm -rf "$STAGE_DIR"' EXIT

SRC_CAND=""
if [[ -f "${SCRATCH_BASE}/CMakeLists.txt" && -d "${SCRATCH_BASE}/highs" ]]; then
  SRC_CAND="${SCRATCH_BASE}"
fi

if [[ -n "$SRC_CAND" ]]; then
  echo "Copying HiGHS sources from ${SRC_CAND}..."
  cp -a "$SRC_CAND" "${STAGE_DIR}/highs"
else
  echo "Cloning HiGHS ${HIGHS_TAG} from GitHub..."
  git clone --depth 1 --branch "$HIGHS_TAG" \
    https://github.com/ERGO-Code/HiGHS.git "${STAGE_DIR}/highs"
fi

# Strip non-C++ bindings, tests, CLI, docs, and unused build files
rm -rf \
  "${STAGE_DIR}/highs/check" \
  "${STAGE_DIR}/highs/docs" \
  "${STAGE_DIR}/highs/examples" \
  "${STAGE_DIR}/highs/scipy" \
  "${STAGE_DIR}/highs/nuget" \
  "${STAGE_DIR}/highs/app" \
  "${STAGE_DIR}/highs/tests" \
  "${STAGE_DIR}/highs/subprojects" \
  "${STAGE_DIR}/highs/highspy" \
  "${STAGE_DIR}/highs/highspy-extras" \
  "${STAGE_DIR}/highs/extern/catch" \
  "${STAGE_DIR}/highs/extern/catch.hpp" \
  "${STAGE_DIR}/highs/extern/cli11" \
  "${STAGE_DIR}/highs/.git" \
  "${STAGE_DIR}/highs/.github" \
  "${STAGE_DIR}/highs/.coin-or" \
  "${STAGE_DIR}/highs/highs/interfaces/highs_csharp_api.cs" \
  "${STAGE_DIR}/highs/highs/interfaces/highs_fortran_api.f90" \
  "${STAGE_DIR}/highs/.bazelrc" \
  "${STAGE_DIR}/highs/.clang-format" \
  "${STAGE_DIR}/highs/.envrc" \
  "${STAGE_DIR}/highs/.gitattributes" \
  "${STAGE_DIR}/highs/.gitignore" \
  "${STAGE_DIR}/highs/BUILD.bazel" \
  "${STAGE_DIR}/highs/MODULE.bazel" \
  "${STAGE_DIR}/highs/WORKSPACE" \
  "${STAGE_DIR}/highs/meson.build" \
  "${STAGE_DIR}/highs/meson_options.txt" \
  "${STAGE_DIR}/highs/highs/meson.build" \
  "${STAGE_DIR}/highs/flake.nix" \
  "${STAGE_DIR}/highs/flake.lock" \
  "${STAGE_DIR}/highs/pyproject.toml" \
  "${STAGE_DIR}/highs/build_webdemo.sh"

# Guard subdirs, normalize LF endings, and strip stdout/stderr for CRAN
python3 - "${STAGE_DIR}/highs" << 'PY'
import re
import sys
from pathlib import Path

root = Path(sys.argv[1])

cmake_top = root / "CMakeLists.txt"
txt = cmake_top.read_text(encoding="utf-8")
for indent in ("  ", "    "):
  for sub in ("app", "examples", "check", "highspy"):
    old = f"{indent}add_subdirectory({sub})\n"
    new = (
      f'{indent}if(EXISTS "${{CMAKE_CURRENT_SOURCE_DIR}}/{sub}")\n'
      f"{indent}  add_subdirectory({sub})\n"
      f"{indent}endif()\n"
    )
    txt = txt.replace(old, new)
cmake_top.write_text(txt, encoding="utf-8")

shim_path = root / "highs" / "util" / "HighsCranShim.h"
shim_code = (
  "#ifndef HIGHS_CRAN_SHIM_H_\n"
  "#define HIGHS_CRAN_SHIM_H_\n"
  "#include <stdarg.h>\n"
  "#include <stdio.h>\n"
  "static inline int cbmr_highs_printf(const char* fmt, ...) {\n"
  "  (void)fmt;\n"
  "  return 0;\n"
  "}\n"
  "static inline int cbmr_highs_vprintf(const char* fmt, va_list ap) {\n"
  "  (void)fmt;\n"
  "  (void)ap;\n"
  "  return 0;\n"
  "}\n"
  "#ifdef __cplusplus\n"
  "#include <ostream>\n"
  "#include <stdexcept>\n"
  "static inline std::ostream& cbmr_highs_null_cout() {\n"
  "  static std::ostream null_out(nullptr);\n"
  "  return null_out;\n"
  "}\n"
  "[[noreturn]] static inline void cbmr_highs_abort(int code) {\n"
  "  (void)code;\n"
  "  throw std::runtime_error(\"HiGHS internal error\");\n"
  "}\n"
  "#else\n"
  "static inline void cbmr_highs_abort(int code) {\n"
  "  (void)code;\n"
  "}\n"
  "#endif\n"
  "#endif\n"
)
shim_path.write_text(shim_code, encoding="utf-8")

src_cmake = root / "cmake" / "sources.cmake"
sc_txt = src_cmake.read_text(encoding="utf-8")
sc_txt = sc_txt.replace(
  "    util/stringutil.h\n",
  "    util/HighsCranShim.h\n    util/stringutil.h\n",
)
src_cmake.write_text(sc_txt, encoding="utf-8")

io_cpp = root / "highs" / "io" / "HighsIO.cpp"
io_txt = io_cpp.read_text(encoding="utf-8")
io_txt = io_txt.replace(
  "  if (log_to_console) {\n"
  "    if (prefix) fprintf(stdout, \"%-9s\", HighsLogTypeTag[int(type)]);\n"
  "    vfprintf(stdout, format, argptr);\n"
  "    if (flush_streams) fflush(stdout);\n"
  "    va_end(argptr);\n"
  "    va_start(argptr, format);\n"
  "  }\n",
  "  (void)log_to_console;\n  (void)prefix;\n  (void)flush_streams;\n",
)
io_txt = io_txt.replace(
  "  if (log_to_console) {\n"
  "    vfprintf(stdout, format, argptr);\n"
  "    if (flush_streams) fflush(stdout);\n"
  "    va_end(argptr);\n"
  "    va_start(argptr, format);\n"
  "  }\n",
  "  (void)log_to_console;\n  (void)flush_streams;\n",
)
io_txt = io_txt.replace(
  "  if (file == stdout) {\n"
  "    highsLogUser(log_options_, HighsLogType::kInfo, \"%s\", s.c_str());\n"
  "  } else {\n"
  "    fprintf(file, \"%s\", s.c_str());\n"
  "  }\n",
  "  fprintf(file, \"%s\", s.c_str());\n",
)
io_txt = io_txt.replace(
  "log_options_.log_stream && log_options_.log_stream != stdout;",
  "log_options_.log_stream != nullptr;",
)
io_cpp.write_text(io_txt, encoding="utf-8")

text_exts = {".h", ".hpp", ".c", ".cc", ".cpp", ".cmake", ".in", ".txt"}
code_exts = {".h", ".hpp", ".c", ".cc", ".cpp"}
printf_re = re.compile(r"(?<![A-Za-z0-9_.:>])printf\s*\(")
vprintf_re = re.compile(r"(?<![A-Za-z0-9_.:>])vprintf\s*\(")
exit_re = re.compile(r"(?<![A-Za-z0-9_.:>])exit\s*\(")
abort_re = re.compile(r"(?<![A-Za-z0-9_.:>])abort\s*\(\s*\)")
cout_re = re.compile(r"\bstd::(cout|cerr)\b")

for p in sorted(root.rglob("*")):
  if not p.is_file() or p == shim_path:
    continue
  if p.suffix not in text_exts:
    continue
  raw = p.read_bytes()
  fixed = raw.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
  if fixed and not fixed.endswith(b"\n"):
    fixed += b"\n"
  if fixed != raw:
    raw = fixed
    p.write_bytes(raw)
  if p.suffix not in code_exts:
    continue

  content = raw.decode("utf-8", errors="ignore")
  orig = content
  needs_shim = False

  content = re.sub(
      r"^\s*using\s+std::(cout|cerr);\s*$", "", content, flags=re.M
  )
  if "#define cupdlp_printf printf" in content:
    content = content.replace(
      "#define cupdlp_printf printf",
      "#define cupdlp_printf cbmr_highs_printf",
    )
    needs_shim = True

  content = content.replace("assert(log_stream != stdout);", "/* CRAN */")
  content = content.replace("fflush(stdout);", "((void)0);")
  content = content.replace("fflush(stderr);", "((void)0);")
  content = content.replace("if (file != stdout)", "if (file != nullptr)")
  content = content.replace("if (file == stdout)", "if (false)")
  content = content.replace("file = stdout;", "file = nullptr;")
  content = content.replace(
    "log_options.log_stream = stdout;",
    "log_options.log_stream = nullptr;",
  )
  content = content.replace(
    "writeRangingFile(stdout,",
    "if (false) writeRangingFile(nullptr,",
  )
  content = content.replace(
    "writeOptionsToFile(stdout,",
    "if (false) writeOptionsToFile(nullptr,",
  )
  content = content.replace("fprintf(stderr,", "cbmr_highs_printf(")
  content = content.replace("fprintf(stdout,", "cbmr_highs_printf(")

  out_lines = []
  for line in content.splitlines(keepends=True):
    stripped = line.lstrip()
    if stripped.startswith("//") or stripped.startswith("*"):
      out_lines.append(line)
      continue
    new_line = cout_re.sub("cbmr_highs_null_cout()", line)
    new_line = vprintf_re.sub("cbmr_highs_vprintf(", new_line)
    new_line = printf_re.sub("cbmr_highs_printf(", new_line)
    new_line = exit_re.sub("cbmr_highs_abort(", new_line)
    new_line = abort_re.sub("cbmr_highs_abort(1)", new_line)
    if new_line != line:
      needs_shim = True
    out_lines.append(new_line)
  content = "".join(out_lines)

  if ("cbmr_highs_printf(" in content or
      "cbmr_highs_vprintf(" in content or
      "cbmr_highs_abort(" in content or
      "cbmr_highs_null_cout()" in content):
    needs_shim = True

  if needs_shim and "util/HighsCranShim.h" not in content:
    if p.is_relative_to(root / "extern"):
      inc = "#include \"../highs/util/HighsCranShim.h\"\n"
      if p.is_relative_to(root / "extern" / "metis" / "GKlib"):
        inc = "#include \"../../../highs/util/HighsCranShim.h\"\n"
    else:
      inc = "#include \"util/HighsCranShim.h\"\n"
    m = re.search(r"^\s*#\s*include\b[^\n]*\n", content, flags=re.M)
    if m:
      content = content[:m.end()] + inc + content[m.end():]
    else:
      content = inc + content

  if content != orig:
    p.write_text(content, encoding="utf-8")
PY

mkdir -p "$(dirname "$OUT_TAR")"
tar -C "$STAGE_DIR" -cf - highs | gzip -9 > "$OUT_TAR"

SIZE_BYTES=$(wc -c < "$OUT_TAR")
SIZE_MB=$(awk "BEGIN {printf \"%.2f\", ${SIZE_BYTES} / 1048576}")
echo "Built ${OUT_TAR}: ${SIZE_BYTES} bytes (${SIZE_MB} MB)"

if [ "$SIZE_BYTES" -ge 1887436 ]; then
  echo "ERROR: ${OUT_TAR} exceeds the 1.8 MB target." >&2
  exit 1
fi
