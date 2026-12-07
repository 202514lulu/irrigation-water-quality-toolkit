#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""成因图绘制：Piper / Gibbs / Durov / Stiff / Schoeller + 离子比值六联图 + Gaillardet 端元图

用途
----
给《灌溉水质分析工具包》补全完整「水文地球化学成因分析」图件链，
对应选题诊断文档里的「路径 B：从『评价』升级为『归因』」与知识前提第五章。

输出
----
    out/05_成因图/01_piper.png                      （需 wqchartpy）
    out/05_成因图/02_gibbs.png                      （需 wqchartpy）
    out/05_成因图/03_durov.png                      （需 wqchartpy）
    out/05_成因图/04_stiff_*.png                    （需 wqchartpy）
    out/05_成因图/05_schoeller.png                  （需 wqchartpy）
    out/05_成因图/06_离子比值与阳离子交换成因图.png  （纯 matplotlib，内置必出）
    out/05_成因图/07_Gaillardet端元混合图.png        （纯 matplotlib，内置必出）
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from compute_iqi import setup_cjk_font
    setup_cjk_font()
except Exception as exc:  # noqa: BLE001
    print(f"[警告] 未能调用主流程的中文字体设置：{exc}")

try:
    from wqchartpy import (triangle_piper, gibbs, durvo, stiff, schoeller)
    HAS_WQCHARTPY = True
except ImportError:
    HAS_WQCHARTPY = False

import iqi_core as core

DEFAULT_OUT_DIR = ("/mnt/h/伊犁河流域地下水灌溉适宜性评价及盐分风险识别/工具包输出"
                   if os.name != "nt" else
                   "H:/伊犁河流域地下水灌溉适宜性评价及盐分风险识别/工具包输出")
FALLBACK_MAIN_OUT = "out"


def resolve_main_out_dir(cli_value: str | None = None) -> Path:
    candidates = [cli_value, os.environ.get("IQI_OUT_DIR"), DEFAULT_OUT_DIR]
    for cand in candidates:
        if not cand:
            continue
        p = Path(cand).expanduser()
        if (p / "01_指标计算结果.xlsx").exists():
            return p
    return Path(FALLBACK_MAIN_OUT)


OUT_DIR = Path("out/05_成因图")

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
    return bands, idx, zh


def load_data(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """读主流程结果表，返回 (wqchartpy_df, 完整指标表 full_df)。"""
    df = pd.read_excel(path, sheet_name="指标结果")
    print(f"[输入] {path}   共 {len(df)} 行 × {len(df.columns)} 列")
    df = core.normalize_input_columns(df)

    # 若表中尚未包含新增的成因列，自动调 core.run_all 补齐
    if "CAI_1" not in df.columns or "SI_方解石" not in df.columns:
        df = core.run_all(df)["full"]

    out = pd.DataFrame(index=df.index)
    missing = []
    for std, src in ION_MAP.items():
        if src in df.columns:
            out[std] = pd.to_numeric(df[src], errors="coerce")
        else:
            missing.append(src)

    if "TDS_mgL" in df.columns:
        out["TDS"] = pd.to_numeric(df["TDS_mgL"], errors="coerce")
        print("[TDS] 使用实测值")
    else:
        out["TDS"] = out[[c for c in ION_MAP if c in out.columns]].sum(axis=1)
        print("[TDS] 无实测值，用八大离子质量浓度加和近似（图件解释时需说明）")

    if "pH" in df.columns:
        out["pH"] = pd.to_numeric(df["pH"], errors="coerce")

    bands, band_idx, _ = _tds_bands(out["TDS"])

    id_col = next((c for c in ("编号", "Sample", "ID", "id") if c in df.columns), None)
    if id_col:
        out["Sample"] = df[id_col].astype(str)
        print(f"[标签] 使用「{id_col}」列作为 Sample")
    else:
        out["Sample"] = [f"S{i + 1:03d}" for i in range(len(df))]
        print("[标签] 未找到编号列，自动编号 S001, S002 ...")

    out["Label"] = [bands[k][1] for k in band_idx]
    out["Marker"] = "o"
    out["Size"] = 30
    out["Alpha"] = 0.6
    out["Color"] = [bands[k][0] for k in band_idx]

    if missing:
        print(f"[警告] 结果表里缺少这些列，相关图件会跳过：{missing}")

    need = [c for c in ION_MAP if c in out.columns]
    valid_mask = out[need].notna().any(axis=1)
    out = out[valid_mask].reset_index(drop=True)
    df_valid = df[valid_mask].reset_index(drop=True)
    print(f"[清洗] 有效样品 {len(out)} 个")
    return out, df_valid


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


def plot_hydrogeochem_ratios(full_df: pd.DataFrame, wq_df: pd.DataFrame, out_png: Path):
    """绘制《水文地球化学》成因指纹六联图（离子比值 + 阳离子交换 -1 斜率线 + 氯碱指数 + 饱和指数）。"""
    import matplotlib.pyplot as plt

    na = pd.to_numeric(full_df["Na_meq"], errors="coerce")
    k = pd.to_numeric(full_df["K_meq"], errors="coerce")
    ca = pd.to_numeric(full_df["Ca_meq"], errors="coerce")
    mg = pd.to_numeric(full_df["Mg_meq"], errors="coerce")
    cl = pd.to_numeric(full_df["Cl_meq"], errors="coerce")
    so4 = pd.to_numeric(full_df["SO4_meq"], errors="coerce")
    hco3 = pd.to_numeric(full_df["HCO3_meq"], errors="coerce")
    cai1 = pd.to_numeric(full_df["CAI_1"], errors="coerce")
    cai2 = pd.to_numeric(full_df["CAI_2"], errors="coerce")
    si_cal = pd.to_numeric(full_df["SI_方解石"], errors="coerce")
    si_dol = pd.to_numeric(full_df["SI_白云石"], errors="coerce")
    si_gyp = pd.to_numeric(full_df["SI_石膏"], errors="coerce")
    colors = wq_df["Color"].tolist()

    fig, axes = plt.subplots(2, 3, figsize=(18, 11.2))

    # (a) Na+ vs Cl- (meq/L)
    ax = axes[0, 0]
    lim_a = max(float(np.nanmax(np.r_[cl, na])) * 1.12, 5.0)
    ax.plot([0, lim_a], [0, lim_a], "--", color="#5F5E5A", lw=1.2, label="1:1 岩盐溶解线")
    ax.scatter(cl, na, c=colors, s=48, edgecolors="white", linewidths=0.6, zorder=3)
    ax.set_xlim(0, lim_a)
    ax.set_ylim(0, lim_a)
    ax.set_xlabel(r"$\mathrm{Cl^-}$ (meq/L)")
    ax.set_ylabel(r"$\mathrm{Na^+}$ (meq/L)")
    ax.set_title(r"(a) 钠氯比 $\gamma\mathrm{Na^+}$ vs $\gamma\mathrm{Cl^-}$（岩盐溶解 vs 硅酸盐/交换）")
    ax.text(0.05, 0.86, "1:1 上方：硅酸盐风化\n或正向阳离子交换(Ca换Na)",
            transform=ax.transAxes, fontsize=8.5, color="#1F4E79",
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
    ax.text(0.52, 0.10, "1:1 下方：反向阳离子交换",
            transform=ax.transAxes, fontsize=8.5, color="#843C0C",
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
    ax.legend(loc="lower right", fontsize=8.5)

    # (b) (Ca2+ + Mg2+) vs (HCO3- + SO42-) (meq/L)
    ax = axes[0, 1]
    x_b = hco3 + so4
    y_b = ca + mg
    lim_b = max(float(np.nanmax(np.r_[x_b, y_b])) * 1.12, 5.0)
    ax.plot([0, lim_b], [0, lim_b], "--", color="#5F5E5A", lw=1.2, label="1:1 碳酸盐+硫酸盐溶解线")
    ax.scatter(x_b, y_b, c=colors, s=48, edgecolors="white", linewidths=0.6, zorder=3)
    ax.set_xlim(0, lim_b)
    ax.set_ylim(0, lim_b)
    ax.set_xlabel(r"$\mathrm{HCO_3^- + SO_4^{2-}}$ (meq/L)")
    ax.set_ylabel(r"$\mathrm{Ca^{2+} + Mg^{2+}}$ (meq/L)")
    ax.set_title(r"(b) $(\mathrm{Ca^{2+}+Mg^{2+}})$ vs $(\mathrm{HCO_3^-+SO_4^{2-}})$（溶滤 vs 交换）")
    ax.text(0.42, 0.12, "1:1 下方：Ca+Mg 相对亏损\n（正向阳离子交换或方解石沉淀）",
            transform=ax.transAxes, fontsize=8.5, color="#1F4E79",
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
    ax.legend(loc="upper left", fontsize=8.5)

    # (c) 阳离子交换 -1 斜率验证图：(Ca+Mg)-(HCO3+SO4) vs (Na+K)-Cl
    ax = axes[0, 2]
    x_c = (na + k) - cl
    y_c = (ca + mg) - (hco3 + so4)
    lim_c = max(float(np.nanmax(np.abs(np.r_[x_c, y_c]))) * 1.2, 3.0)
    ax.axhline(0, color="#D0CECE", lw=0.8)
    ax.axvline(0, color="#D0CECE", lw=0.8)
    ax.plot([-lim_c, lim_c], [lim_c, -lim_c], "--", color="#C62828", lw=1.2, label="理论阳离子交换线 (斜率 = -1)")
    valid_c = x_c.notna() & y_c.notna()
    if valid_c.sum() >= 3 and x_c[valid_c].std() > 1e-6:
        slope, intercept = np.polyfit(x_c[valid_c], y_c[valid_c], 1)
        r_val = np.corrcoef(x_c[valid_c], y_c[valid_c])[0, 1]
        xs_fit = np.linspace(float(x_c[valid_c].min()), float(x_c[valid_c].max()), 50)
        ax.plot(xs_fit, slope * xs_fit + intercept, "-", color="#1F4E79", lw=1.3,
                label=f"实测拟合: y={slope:.2f}x+{intercept:.2f} ($R^2$={r_val**2:.2f})")
    ax.scatter(x_c, y_c, c=colors, s=48, edgecolors="white", linewidths=0.6, zorder=3)
    ax.set_xlim(-lim_c, lim_c)
    ax.set_ylim(-lim_c, lim_c)
    ax.set_xlabel(r"$(\mathrm{Na^+ + K^+}) - \mathrm{Cl^-}$ (meq/L)")
    ax.set_ylabel(r"$(\mathrm{Ca^{2+} + Mg^{2+}}) - (\mathrm{HCO_3^- + SO_4^{2-}})$ (meq/L)")
    ax.set_title("(c) 阳离子交替吸附黄金判据（斜率 -1 检验）")
    ax.legend(loc="upper right", fontsize=8)

    # (d) Ca2+ vs SO42- (meq/L) —— 石膏溶解与脱白云石化/方解石沉淀检验
    ax = axes[1, 0]
    lim_d = max(float(np.nanmax(np.r_[so4, ca])) * 1.12, 5.0)
    ax.plot([0, lim_d], [0, lim_d], "--", color="#5F5E5A", lw=1.2, label="1:1 石膏全等溶解线")
    ax.scatter(so4, ca, c=colors, s=48, edgecolors="white", linewidths=0.6, zorder=3)
    ax.set_xlim(0, lim_d)
    ax.set_ylim(0, lim_d)
    ax.set_xlabel(r"$\mathrm{SO_4^{2-}}$ (meq/L)")
    ax.set_ylabel(r"$\mathrm{Ca^{2+}}$ (meq/L)")
    ax.set_title(r"(d) 钙硫比 $\gamma\mathrm{Ca^{2+}}$ vs $\gamma\mathrm{SO_4^{2-}}$（石膏溶解 vs 脱钙）")
    ax.text(0.40, 0.12, "1:1 下方：Ca 相对 SO4 亏损\n（方解石沉淀/脱白云石化/正向交换）",
            transform=ax.transAxes, fontsize=8.5, color="#843C0C",
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
    ax.legend(loc="upper left", fontsize=8.5)

    # (e) 氯碱指数 CAI-1 vs CAI-2 (Schoeller 1965)
    ax = axes[1, 1]
    ax.axhline(0, color="#5F5E5A", lw=1.0, ls="--")
    ax.axvline(0, color="#5F5E5A", lw=1.0, ls="--")
    ax.scatter(cai1, cai2, c=colors, s=48, edgecolors="white", linewidths=0.6, zorder=3)
    ax.set_xlabel(r"$\mathrm{CAI\text{-}1 = [Cl^- - (Na^+ + K^+)] / Cl^-}$")
    ax.set_ylabel(r"$\mathrm{CAI\text{-}2 = [Cl^- - (Na^+ + K^+)] / (SO_4^{2-} + HCO_3^- + CO_3^{2-} + NO_3^-)}$")
    ax.set_title("(e) Schoeller 氯碱指数（CAI-1 vs CAI-2）")
    ax.text(0.05, 0.10, "左下象限 (CAI<0)：\n正向交换（水Ca/Mg换出土壤Na）",
            transform=ax.transAxes, fontsize=8.5, color="#1F4E79",
            bbox=dict(facecolor="#E8F1F5", alpha=0.85, edgecolor="none"))
    ax.text(0.48, 0.82, "右上象限 (CAI>0)：\n反向交换（水Na换出土壤Ca/Mg）",
            transform=ax.transAxes, fontsize=8.5, color="#843C0C",
            bbox=dict(facecolor="#FCE4D6", alpha=0.85, edgecolor="none"))

    # (f) 矿物饱和指数耦合：SI_石膏 vs SI_方解石 & SI_白云石（脱白云石化检验）
    ax = axes[1, 2]
    ax.axhspan(-0.3, 0.3, color="#5DCAA5", alpha=0.15, label="平衡带 (|SI| ≤ 0.3)")
    ax.axhline(0, color="#2E7D32", lw=1.0, ls="--")
    ax.axvline(0, color="#5F5E5A", lw=0.8, ls=":")
    ax.scatter(si_gyp, si_cal, c="#1F77B4", s=46, marker="o", alpha=0.85, label="SI_方解石 (Calcite)")
    ax.scatter(si_gyp, si_dol, c="#FF7F0E", s=46, marker="^", alpha=0.85, label="SI_白云石 (Dolomite)")
    ax.set_xlabel("SI_石膏 (Gypsum)")
    ax.set_ylabel("碳酸盐矿物饱和指数 SI")
    ax.set_title("(f) 矿物饱和指数（方解石/白云石 vs 石膏）")
    ax.legend(loc="best", fontsize=8.5)

    fig.suptitle(f"地下水《水文地球化学》成因指纹与水—岩相互作用六联图（n={len(full_df)}）", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out_png, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"  [出图] {out_png}")


def plot_gaillardet(full_df: pd.DataFrame, wq_df: pd.DataFrame, out_png: Path):
    """绘制 Gaillardet et al. (1999) 端元混合双对数图（摩尔比 mmol/mmol）。"""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Ellipse

    ca_na = pd.to_numeric(full_df["Gaillardet_Ca_Na_mol"], errors="coerce")
    hco3_na = pd.to_numeric(full_df["Gaillardet_HCO3_Na_mol"], errors="coerce")
    mg_na = pd.to_numeric(full_df["Gaillardet_Mg_Na_mol"], errors="coerce")
    colors = wq_df["Color"].tolist()

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # (a) Ca/Na vs HCO3/Na (molar ratio)
    ax = axes[0]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-2, 1e2)
    ax.set_ylim(1e-2, 1e3)
    # 三大端元典型范围框 (Gaillardet et al., 1999)
    ax.add_patch(Ellipse((0.15, 0.05), width=0.22, height=0.08, facecolor="#FCE4D6", edgecolor="#C65911", ls="--", alpha=0.6))
    ax.text(0.15, 0.025, "蒸发岩端元\n(Evaporites)", ha="center", va="top", fontsize=8.5, color="#843C0C")
    ax.add_patch(Ellipse((0.35, 2.0), width=0.45, height=3.0, facecolor="#E2EFDA", edgecolor="#375623", ls="--", alpha=0.6))
    ax.text(0.35, 2.0, "硅酸盐岩端元\n(Silicates)", ha="center", va="center", fontsize=8.5, color="#274E13")
    ax.add_patch(Ellipse((30.0, 90.0), width=45.0, height=120.0, facecolor="#D9E1F2", edgecolor="#1F4E79", ls="--", alpha=0.6))
    ax.text(28.0, 90.0, "碳酸盐岩端元\n(Carbonates)", ha="center", va="center", fontsize=8.5, color="#1F4E79")

    ax.scatter(ca_na, hco3_na, c=colors, s=52, edgecolors="white", linewidths=0.7, zorder=4)
    ax.set_xlabel(r"$\mathrm{Ca^{2+} / Na^+}$ (mmol/L 摩尔比)")
    ax.set_ylabel(r"$\mathrm{HCO_3^- / Na^+}$ (mmol/L 摩尔比)")
    ax.set_title(r"(a) Gaillardet 端元图：$\mathrm{HCO_3^-/Na^+}$ vs $\mathrm{Ca^{2+}/Na^+}$")

    # (b) Ca/Na vs Mg/Na (molar ratio)
    ax = axes[1]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-2, 1e2)
    ax.set_ylim(1e-3, 1e2)
    ax.add_patch(Ellipse((0.15, 0.015), width=0.20, height=0.02, facecolor="#FCE4D6", edgecolor="#C65911", ls="--", alpha=0.6))
    ax.text(0.15, 0.006, "蒸发岩端元\n(Evaporites)", ha="center", va="top", fontsize=8.5, color="#843C0C")
    ax.add_patch(Ellipse((0.35, 0.24), width=0.45, height=0.30, facecolor="#E2EFDA", edgecolor="#375623", ls="--", alpha=0.6))
    ax.text(0.35, 0.24, "硅酸盐岩端元\n(Silicates)", ha="center", va="center", fontsize=8.5, color="#274E13")
    ax.add_patch(Ellipse((30.0, 12.0), width=45.0, height=16.0, facecolor="#D9E1F2", edgecolor="#1F4E79", ls="--", alpha=0.6))
    ax.text(28.0, 12.0, "碳酸盐岩端元\n(Carbonates)", ha="center", va="center", fontsize=8.5, color="#1F4E79")

    ax.scatter(ca_na, mg_na, c=colors, s=52, edgecolors="white", linewidths=0.7, zorder=4)
    ax.set_xlabel(r"$\mathrm{Ca^{2+} / Na^+}$ (mmol/L 摩尔比)")
    ax.set_ylabel(r"$\mathrm{Mg^{2+} / Na^+}$ (mmol/L 摩尔比)")
    ax.set_title(r"(b) Gaillardet 端元图：$\mathrm{Mg^{2+}/Na^+}$ vs $\mathrm{Ca^{2+}/Na^+}$")

    fig.suptitle(f"Gaillardet 水文地球化学岩石风化端元混合图（摩尔比，n={len(full_df)}）", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(out_png, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"  [出图] {out_png}")


def main():
    global OUT_DIR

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

    main_out = resolve_main_out_dir(out_arg)

    if src_arg:
        src = Path(src_arg)
    else:
        src = main_out / "01_指标计算结果.xlsx"
        if not src.exists():
            local = Path(FALLBACK_MAIN_OUT) / "01_指标计算结果.xlsx"
            if local.exists():
                src = local
    if not src.exists():
        sys.exit(
            f"[找不到输入] {src}\n"
            "请先跑一次主流程生成结果表：python compute_iqi.py --demo"
        )

    OUT_DIR = src.parent / "05_成因图"
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print(f"[输入] {src}")
    print(f"[输出] {OUT_DIR}")
    wq_df, full_df = load_data(src)

    # 1. 绘制纯 matplotlib 内置的《水文地球化学》成因六联图与 Gaillardet 端元图
    print("\n开始绘制《水文地球化学》离子比值、阳离子交换与 Gaillardet 端元图...")
    plot_hydrogeochem_ratios(full_df, wq_df, OUT_DIR / "06_离子比值与阳离子交换成因图.png")
    plot_gaillardet(full_df, wq_df, OUT_DIR / "07_Gaillardet端元混合图.png")

    # 2. 若环境中已安装 wqchartpy，继续绘制 Piper / Gibbs / Durov / Stiff / Schoeller
    if HAS_WQCHARTPY:
        print("\n开始出图（wqchartpy：Piper / Gibbs / Durov / Stiff / Schoeller）...")
        draw("01_piper", triangle_piper, wq_df,
             required=["Ca", "Mg", "Na", "K", "HCO3", "CO3", "Cl", "SO4"])
        draw("02_gibbs", gibbs, wq_df, required=["Na", "Ca", "HCO3", "Cl", "TDS"])
        draw("03_durov", durvo, wq_df,
             required=["Ca", "Mg", "Na", "K", "HCO3", "CO3", "Cl", "SO4", "pH", "TDS"])
        draw("04_stiff", stiff, wq_df, per_sample=True,
             required=["Sample", "Ca", "Mg", "Na", "K", "HCO3", "Cl", "SO4"])
        draw("05_schoeller", schoeller, wq_df,
             required=["Ca", "Mg", "Na", "K", "Cl", "SO4", "HCO3"])
    else:
        print("\n[提示] 当前 Python 环境未安装 wqchartpy，已跳过 01~05 图（WSL 环境可跑）；06、07 成因大图已生成。")

    print(f"\n完成。成因图件均保存在 {OUT_DIR}/")


if __name__ == "__main__":
    main()
