#!/usr/bin/env bash
# 一次性环境准备（在 WSL 的 Ubuntu 里跑）
#   用法： bash setup.sh
set -euo pipefail

cd "$(dirname "$0")"

echo "== 1/4  创建虚拟环境（uv 管理的 CPython 3.12）=="
if [ -d .venv ]; then
  echo "   .venv 已存在，跳过创建"
else
  uv venv .venv
fi

# shellcheck disable=SC1091
source .venv/bin/activate

echo "== 2/4  安装依赖 =="
# 国内网络若太慢，改成：
#   uv pip install --index-url https://mirrors.ustc.edu.cn/pypi/simple/ pandas numpy matplotlib openpyxl
uv pip install pandas numpy matplotlib openpyxl

echo "== 3/4  中文字体（matplotlib 画中文必须）=="
if fc-list :lang=zh 2>/dev/null | grep -q .; then
  echo "   已有中文字体：" 
  fc-list :lang=zh 2>/dev/null | head -3
else
  echo "   没有中文字体，正在安装 fonts-wqy-microhei（约 5 MB）..."
  sudo apt-get install -y fonts-wqy-microhei
fi

echo "== 4/4  自检 =="
python - <<'PY'
import sys
import pandas, numpy, matplotlib, openpyxl

print("  Python     ", sys.version.split()[0], "->", sys.executable)
print("  pandas     ", pandas.__version__)
print("  numpy      ", numpy.__version__)
print("  matplotlib ", matplotlib.__version__)
print("  openpyxl   ", openpyxl.__version__)
PY

cat <<'TXT'

环境就绪。接下来：
    python make_template.py          # 生成发给导师的数据需求表
    python compute_iqi.py --demo     # 用模拟数据跑一遍，看图长什么样
    python compute_iqi.py            # 数据放进 data/ 之后，出真结果
TXT
