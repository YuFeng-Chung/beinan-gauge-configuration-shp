#!/usr/bin/env bash
# 向陽(2) 修正的影響檢查（在個人 Mac 跑，約 10 分鐘）
# 同一個 SWAT+ 執行檔，各跑「原檔」與「修正版」3 組 × 2 方法，比較台東大橋流量。
# 用法：cd <專案>/analysis && source ~/RGNS_tools/venv/bin/activate && bash data_fix/run_fix_check.sh
set -euo pipefail
cd "$(dirname "$0")/.."

# 準備：第一次在這台 Mac 跑 SWAT+ 時
if [ ! -x ~/RGNS_tools/bin/swatplus-61.0.2 ]; then
  echo "找不到 ~/RGNS_tools/bin/swatplus-61.0.2，請先執行：bash env/setup_mac.sh（編譯 SWAT+，只需一次）"; exit 1
fi
[ -f config.toml ] || cp config.example.toml config.toml
BASE="$HOME/RGNS_runs/base_TxtInOut"
if [ ! -f "$BASE/file.cio" ]; then
  echo "解壓基準 TxtInOut 到 $BASE"
  mkdir -p "$BASE"; TMP=$(mktemp -d)
  unzip -q "../RawData/RawData(claude整理)/model/01_SWATplus模型_9站基準_TxtInOut.zip" -d "$TMP"
  SRC=$(dirname "$(find "$TMP" -name file.cio | head -1)"); cp -R "$SRC"/. "$BASE"/; rm -rf "$TMP"
fi
chmod -R u+w "$BASE"   # zip 解出的檔可能是唯讀，SWAT+ 要改 print.prt

TX=$(python - <<'EOF'
from rgns.config import Config; print(Config().path("txtinout"))
EOF
)
FIXTX="${TX}_fix"
python data_fix/make_xiangyang_fix.py --txtinout "$TX" --out "$FIXTX" > /dev/null
chmod -R u+w "$FIXTX"
echo "修正版 TxtInOut：$FIXTX"

# config_fix.toml：只改 txtinout 與 results
python - "$FIXTX" <<'EOF'
import re, sys
s = open("config.toml", encoding="utf-8").read()
s = re.sub(r'(?m)^txtinout\s*=.*$', f'txtinout = "{sys.argv[1]}"', s)
s = re.sub(r'(?m)^results\s*=.*$', 'results = "results/xiangyang_fix"', s)
open("data_fix/config_fix.toml", "w", encoding="utf-8").write(s)
EOF

# 9 站全開、缺霧鹿、只留台東＋向陽（向陽代表範圍最大）
COMBOS="111111111 111111011 000010010"
for m in nearest idw; do
  python scripts/02_run_experiments.py --method $m --design list --combos $COMBOS --tag fixchk_$m --jobs 3
  RGNS_CONFIG=data_fix/config_fix.toml \
  python scripts/02_run_experiments.py --method $m --design list --combos $COMBOS --tag fixchk_$m --jobs 3
done
python data_fix/compare_fix.py
