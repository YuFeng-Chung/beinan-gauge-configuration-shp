#!/usr/bin/env bash
# RGNS 分析環境（個人 Mac）
# 用法：在終端機執行  bash "<專案資料夾>/analysis/env/setup_mac.sh"
# 會做的事：
#   1. 用 Homebrew 安裝 gcc（含 gfortran）、cmake、python@3.12
#   2. 下載 SWAT+ 原始碼（預設 61.0.2，可用 SWAT_TAG=61.0.2.x 指定小版本）並編譯
#   3. 在 ~/RGNS_tools 建 Python 虛擬環境、安裝套件
#   4. 跑工具包自我測試（含 SWAT+ 官方範例）
# 大量檔案（原始碼、編譯、虛擬環境、模擬暫存）都放在 ~/RGNS_tools 與 ~/RGNS_runs，不放雲端硬碟。
set -euo pipefail
SWAT_TAG="${SWAT_TAG:-61.0.2}"
HERE="$(cd "$(dirname "$0")/.." && pwd)"          # analysis/
TOOLS="$HOME/RGNS_tools"
mkdir -p "$TOOLS" "$HOME/RGNS_runs" "$HERE/tools"

if ! command -v brew >/dev/null; then
  echo "需要先安裝 Homebrew：https://brew.sh" ; exit 1
fi
brew install gcc cmake python@3.12 git

# 可用 FC=<編譯器> 指定（例如 FC=$(brew --prefix)/bin/gfortran-14；GCC 15 的執行庫對輸出格式較嚴，SWAT+ 會在收尾時中斷）
FC="${FC:-$(ls "$(brew --prefix)"/bin/gfortran-* 2>/dev/null | sort -V | tail -1)}"
[ -z "$FC" ] && FC="$(brew --prefix)/bin/gfortran"
echo "Fortran 編譯器：$FC"

SRC="$TOOLS/swatplus-$SWAT_TAG"
[ -d "$SRC" ] || git clone --depth 1 --branch "$SWAT_TAG" https://github.com/swat-model/swatplus "$SRC"
BUILD="$SRC/build-$(basename "$FC")"
cmake -S "$SRC" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_COMPILER="$FC" -DTAG="$SWAT_TAG"
cmake --build "$BUILD" -j "$(sysctl -n hw.ncpu)"
EXE="$(ls "$BUILD"/swatplus-"$SWAT_TAG"-*-Rel | head -1)"
cp "$EXE" "$HERE/tools/swatplus-$SWAT_TAG"
mkdir -p "$TOOLS/bin" && cp "$EXE" "$TOOLS/bin/swatplus-$SWAT_TAG"   # 實際執行用本機這份（雲端硬碟內的檔可能無法執行）
echo "SWAT+ 執行檔：$HERE/tools/swatplus-$SWAT_TAG"

PY="$(brew --prefix)/bin/python3.12"
[ -d "$TOOLS/venv" ] || "$PY" -m venv "$TOOLS/venv"
"$TOOLS/venv/bin/pip" install -q --upgrade pip
"$TOOLS/venv/bin/pip" install -q -r "$HERE/env/requirements.txt"

"$TOOLS/venv/bin/python" "$HERE/tests/test_toolkit.py" "$TOOLS/bin/swatplus-$SWAT_TAG" "$SRC/data/Ames_sub1"

cat <<MSG

✅ 環境完成。之後每次使用：
  cd "$HERE"
  source ~/RGNS_tools/venv/bin/activate
  cp -n config.example.toml config.toml   # 第一次才需要，再改裡面的站名檔名
  python scripts/00_check_data.py
MSG
