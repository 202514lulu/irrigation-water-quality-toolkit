#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""成因图绘制：Piper 三线图 / Gibbs 图 / Durov 图 / Stiff 图 / Schoeller 图

用途
----
给《灌溉水质分析工具包》补上「水化学成因分析」这一块的图件，
对应选题诊断文档里的「路径 B：从『评价』升级为『归因』」。

数据来源
--------
直接复用主流程的中间产物 ``out/01_指标计算结果.xlsx``（工作表「指标结果」），
里面有原始 mg/L 数据。这样不必重复读 data/ 下的原始表，口径也不会跑偏。

输出
----
    out/05_成因图/01_piper.png
    out/05_成因图/02_gibbs.png
    out/05_成因图/03_durov.png
    out/05_成因图/04_stiff.png
    out/05_成因图/05_schoeller.png

用法
----
    cd ~/development/ili_groundwater
    source .venv/bin/activate
    python plot_origin.py                 # 默认读 out/01_指标计算结果.xlsx
    python plot_origin.py 某文件.xlsx       # 也可指定

依赖
----
    wqchartpy（Piper / Gibbs / Durov / Stiff / Schoeller 等 11 种水化学图）
    —— 安装见 requirements.txt
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pandas as pd

# 复用主流程的中文字体处理，避免图里中文变方框
try:
    from compute_iqi import setup_cjk_font
    setup_cjk_font()
except Exception as exc:  # noqa: BLE001
    print(f"[警告] 未能调用主流程的中文字体设置：{exc}")

try:
    from wqchartpy import (triangle_piper, gibbs, durvo, stiff, schoeller)
except ImportError:
    sys.exit(
        "[缺少依赖] 没有找到 wqchartpy。\n"
        "请先安装：uv pip install wqchartpy --index-url https://mirrors.ustc.edu.cn/pypi/simple/"
    )

# --------------------------------------------------------------------------
# 输入 / 输出目录
# --------------------------------------------------------------------------
# 与 compute_iqi.py 保持同一套约定：结果统一出到 H 盘的项目文件夹。
# 目录不存在（换电脑、H 盘未挂载）时自动回退到脚本同级 out/，不会报错。
DEFAULT_OUT_DIR = "/mnt/h/伊犁河流域地下水灌溉适宜性评价及盐分风险识别/工具包输出"
FALLBACK_MAIN_OUT = "out"        # 主流程结果（01_指标计算结果.xlsx）所在目录


def resolve_main_out_dir(cli_value: str | None = None) -> Path:
    """确定主流程输出目录（读 01_指标计算结果.xlsx 的地方）。

    优先级：--out 参数 > 环境变量 IQI_OUT_DIR > DEFAULT_OUT_DIR > 本地 out/。
    """
    candidates = [cli_value, os.environ.get("IQI_OUT_DIR"), DEFAULT_OUT_DIR]
    for cand in candidates:
        if not cand:
            continue
        p = Path(cand).expanduser()
        if (p / "01_指标计算结果.xlsx").exists():
            return p
    return Path(FALLBACK_MAIN_OUT)


OUT_DIR = Path("out/05_成因图")   # 占位，main() 里会用真实主输出目录重设

# 本项目 schema（<离子>_mgL）→ wqchartpy 需要的列名（纯离子名）
ION_MAP = {
    "Ca": "Ca_mgL",
    "Mg": "Mg_mgL",
    "Na": "Na_mgL",
    "K": "K_mgL",
    "HCO3": "HCO3_mgL",
    "CO3": "CO3_mgL",
    "Cl": "Cl_mgL",
    "SO4": "SO4_mgL",
}


def _tds_bands(tds: pd.Series):
    """按矿化度分 4 档，返回 (颜色/图例标签列表, 样品所属档位索引)。

    ⚠ 图例文字用英文：wqchartpy 内部调用 plt.legend() 时没有传 fontproperties，
    图例文字会退回 DejaVu Sans，中文会渲染成方块（坐标轴文字不受影响，
    因为 rcParams['font.sans-serif'] 只对之后新建的文本生效）。
    这几个术语本身是国际通用写法，用英文也符合投稿习惯。
    """
    bands = [
        ("#2E7D32", "Fresh (TDS<1000)"),
        ("#F9A825", "Slightly saline (1000-3000)"),
        ("#EF6C00", "Saline (3000-10000)"),
        ("#C62828", "Highly saline (TDS>10000)"),
    ]
    zh = ["淡水 TDS<1000", "微咸水 1000-3000", "咸水 3000-10000", "高矿化 TDS>10000"]
    edges = [0, 1000, 3000, 10000, float("inf")]
    idx = pd.Series(index=tds.index, dtype="Int64")
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        idx[(tds >= lo) & (tds < hi)] = k
    idx = idx.fillna(0).astype(int)
    counts = [int((idx == k).sum()) for k in range(len(bands))]
    print("[配色] 按矿化度分 4 档着色：" +
          "，".join(f"{z} {c}" for z, c in zip(zh, counts)))
    return bands, idx


def load_data(path: Path) -> pd.DataFrame:
    """读主流程结果表，返回 wqchartpy 口径的 DataFrame（mg/L）。"""
    df = pd.read_excel(path, sheet_name="指标结果")
    print(f"[输入] {path}   共 {len(df)} 行 × {len(df.columns)} 列")

    out = pd.DataFrame(index=df.index)
    missing = []
    for std, src in ION_MAP.items():
        if src in df.columns:
            out[std] = pd.to_numeric(df[src], errors="coerce")
        else:
            missing.append(src)

    # TDS 供 Gibbs / Durov 图使用；没有实测值就用离子加和近似，并明确告知
    if "TDS_mgL" in df.columns:
        out["TDS"] = pd.to_numeric(df["TDS_mgL"], errors="coerce")
        print("[TDS] 使用实测值")
    else:
        out["TDS"] = out[[c for c in ION_MAP if c in out.columns]].sum(axis=1)
        print("[TDS] 无实测值，用八大离子质量浓度加和近似（图件解释时需说明）")

    # pH 供 Durov 图使用
    if "pH" in df.columns:
        out["pH"] = pd.to_numeric(df["pH"], errors="coerce")

    bands, band_idx = _tds_bands(out["TDS"])

    # Sample 列供 Stiff 图逐样品导出，必须是唯一样品号
    id_col = next((c for c in ("编号", "Sample", "ID", "id") if c in df.columns), None)
    if id_col:
        out["Sample"] = df[id_col].astype(str)
        print(f"[标签] 使用「{id_col}」列作为 Sample")
    else:
        out["Sample"] = [f"S{i + 1:03d}" for i in range(len(df))]
        print("[标签] 未找到编号列，自动编号 S001, S002 ...")

    # ⚠ Label 决定图例条目数：wqchartpy 为每个「不同 Label」画一个图例项。
    #   若直接用 24 个样品号，图例会有 24 项，撑出大片空白并溢出图框。
    #   所以这里按矿化度分档做 Label（图例只 2~4 项），并在图例里直接说明分档含义。
    out["Label"] = [bands[k][1] for k in band_idx]
    # wqchartpy 内部遇到重复 Label 会置空，因此每档只标注第一个点，图面更干净；
    # 想改成逐样品标注，把下一行取消注释即可（图例会变长）。
    # out["Label"] = out["Sample"]

    # wqchartpy 的绘图函数还要求以下「样式列」（少一个就 KeyError）：
    #   Label —— 图例/点标注；Sample —— Stiff 逐样品导出；Marker —— 散点形状
    #   Size —— 散点大小；Color —— 散点颜色；Alpha —— 透明度
    #
    # ⚠ Color 必须传「颜色字符串」，不能传数值：
    #   triangle_piper / hfed 能处理数值型 Color（会同屏画色标），
    #   但 gibbs / durvo 直接就是 color=df.at[i,'Color']，传 numpy 标量会抛
    #   TypeError: object of type 'numpy.float64' has no len()。
    out["Marker"] = "o"
    out["Size"] = 30
    out["Alpha"] = 0.6
    out["Color"] = [bands[k][0] for k in band_idx]

    if missing:
        print(f"[警告] 结果表里缺少这些列，相关图件会跳过：{missing}")

    # 丢弃离子全缺的行
    need = [c for c in ION_MAP if c in out.columns]
    out = out.dropna(subset=need, how="all").reset_index(drop=True)
    print(f"[清洗] 有效样品 {len(out)} 个")
    return out


def draw(name, module, df, **kwargs):
    """调用 wqchartpy 的一个图件函数并报告结果。"""
    required = kwargs.pop("required", None)
    per_sample = kwargs.pop("per_sample", False)
    if required and not set(required).issubset(df.columns):
        print(f"  跳过 {name}：缺少 {sorted(set(required) - set(df.columns))}")
        return
    target = OUT_DIR / f"{name}.png"
    base = str(target)[: -len(".png")]
    try:
        # 注意：wqchartpy 内部是 savefig(figname + '.' + figformat)，
        # 所以 figname 要传「不带扩展名」的路径，否则会出来 xxx..png。
        module.plot(df, unit="mg/L", figname=base, figformat="png", **kwargs)
        if per_sample:
            made = sorted(OUT_DIR.glob(f"{name}_*png"))
            print(f"  [出图] {name}: {len(made)} 张逐样品图 → {OUT_DIR}/")
        elif target.exists():
            print(f"  [出图] {target}")
        else:
            print(f"  [警告] {name}: 函数未报错，但 {target} 未生成")
    except Exception as exc:  # noqa: BLE001
        print(f"  [失败] {name}: {type(exc).__name__}: {exc}")


def main():
    global OUT_DIR

    # 解析 --out <目录>（可选）：显式指定主流程结果所在的输出根目录
    raw = list(sys.argv[1:])
    out_arg = None
    src_arg = None
    i = 0
    while i < len(raw):
        a = raw[i]
        if a == "--out" and i + 1 < len(raw):
            out_arg, i = raw[i + 1], i + 2
            continue
        if a.startswith("--out="):
            out_arg, i = a.split("=", 1)[1], i + 1
            continue
        if not a.startswith("--"):
            src_arg = a
        i += 1

    # 主流程结果所在目录（读 01_指标计算结果.xlsx）
    main_out = resolve_main_out_dir(out_arg)

    if src_arg:
        src = Path(src_arg)
    else:
        src = main_out / "01_指标计算结果.xlsx"
        if not src.exists():
            # 兼容：H 盘没有、但本地 out/ 有的情况
            local = Path(FALLBACK_MAIN_OUT) / "01_指标计算结果.xlsx"
            if local.exists():
                src = local
    if not src.exists():
        sys.exit(
            f"[找不到输入] {src}\n"
            "请先跑一次主流程生成结果表：python compute_iqi.py --demo"
        )

    # 成因图统一出到主输出目录下的 05_成因图/
    OUT_DIR = src.parent / "05_成因图"
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print(f"[输入] {src}")
    print(f"[输出] {OUT_DIR}")
    df = load_data(src)

    print("\n开始出图（wqchartpy）...")
    draw("01_piper", triangle_piper, df,
         required=["Ca", "Mg", "Na", "K", "HCO3", "CO3", "Cl", "SO4"])
    draw("02_gibbs", gibbs, df, required=["Na", "Ca", "HCO3", "Cl", "TDS"])
    draw("03_durov", durvo, df,
         required=["Ca", "Mg", "Na", "K", "HCO3", "CO3", "Cl", "SO4", "pH", "TDS"])
    draw("04_stiff", stiff, df, per_sample=True,
         required=["Sample", "Ca", "Mg", "Na", "K", "HCO3", "Cl", "SO4"])
    draw("05_schoeller", schoeller, df,
         required=["Ca", "Mg", "Na", "K", "Cl", "SO4", "HCO3"])

    print(f"\n完成。图件在 {OUT_DIR}/")
    print("说明：Stiff 图 wqchartpy 是逐样品出图的（每个样点一张），不生成汇总图；")
    print("      若只要少数代表样品的 Stiff 图，请先对 df 做子集再调用。")
    print("提醒：发表前请核对各图的引用出处——")
    print("      Piper(1944)、Gibbs(1970)、Durov(1948)、Stiff(1951)、Schoeller(1965)")


if __name__ == "__main__":
    main()
