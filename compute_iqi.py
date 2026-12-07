#!/usr/bin/env python3
"""灌溉水质指标批量计算 + 经典判别图绘制

用法（在 WSL 里）
-----------------
    python compute_iqi.py                    # 读 data/ 下的 xlsx/csv
    python compute_iqi.py 某文件.xlsx         # 指定文件
    python compute_iqi.py --demo             # 用模拟数据跑通流程（没有数据也能试）

输出目录（默认 out/，可用环境变量或命令行参数覆盖）
    01_指标计算结果.xlsx      全部中间量与指标、等级、IWQI、饱和指数
    02_离子平衡校核.xlsx      单独一张，附超标清单
    03_判别图.png             USSL / Wilcox / Doneen 三联图
    04_风险热图.png           各样品 × 各指标的适宜性等级

改输出目录的三种方式（优先级从低到高）
----------------------------------------
1. 不改代码：直接设环境变量
       export IQI_OUT_DIR="/mnt/h/伊犁河流域.../工具包输出"   # WSL
       set IQI_OUT_DIR=H:\伊犁河流域...\工具包输出            # Windows
2. 命令行临时指定：
       python compute_iqi.py --out "输出目录"
成因图另算：python plot_origin.py（Piper/Gibbs/Durov/Stiff/Schoeller，需 wqchartpy）
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import iqi_core as core

# --------------------------------------------------------------------------
# 结果输出目录
# --------------------------------------------------------------------------
# 本项目约定：结果统一出到 H 盘的项目文件夹里，方便直接在 Windows 里打开。
# 按运行平台自动选默认值；目标不可写（H 盘未挂载等）时回退到脚本同级 out/。
DEFAULT_OUT_DIR = ("/mnt/h/伊犁河流域地下水灌溉适宜性评价及盐分风险识别/工具包输出"
                   if os.name != "nt" else
                   "H:/伊犁河流域地下水灌溉适宜性评价及盐分风险识别/工具包输出")
FALLBACK_OUT_DIR = "out"


def resolve_out_dir(cli_value: str | None = None) -> Path:
    """确定输出目录，优先级：--out 参数 > 环境变量 IQI_OUT_DIR > DEFAULT_OUT_DIR。

    目标目录不可写（如 H 盘未挂载）时自动回退到脚本同级 out/，并打印提示。
    """
    candidates = [cli_value, os.environ.get("IQI_OUT_DIR"), DEFAULT_OUT_DIR]
    for cand in candidates:
        if not cand:
            continue
        p = Path(cand).expanduser()
        try:
            p.mkdir(parents=True, exist_ok=True)
            return p
        except OSError as exc:
            print(f"[提示] 输出目录不可用，跳过：{p}  ({exc})")
    p = Path(FALLBACK_OUT_DIR)
    p.mkdir(parents=True, exist_ok=True)
    print(f"[提示] 已回退到本地目录：{p.resolve()}")
    return p


# --------------------------------------------------------------------------
# 中文字体：自动在多个候选位置里找第一个可用的
# --------------------------------------------------------------------------
CJK_CANDIDATES = [
    "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
    "/usr/share/fonts/opentype/noto/NotoSansCJKsc-Regular.otf",
    "/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc",
    "/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc",
    "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc",
    "/usr/share/fonts/truetype/arphic/uming.ttc",
    "/mnt/c/Windows/Fonts/msyh.ttc",
    "/mnt/c/Windows/Fonts/simhei.ttf",
    "/mnt/c/Windows/Fonts/simsun.ttc",
]


CJK_FAMILIES = [
    "Noto Sans CJK SC", "Noto Sans CJK JP", "Source Han Sans SC",
    "WenQuanYi Micro Hei", "WenQuanYi Zen Hei", "AR PL UMing CN",
    "Noto Sans SC", "Microsoft YaHei", "SimHei", "SimSun",
]


def setup_cjk_font():
    """让 matplotlib 能显示中文。返回实际用上的字体名（没找到则 None）。

    策略：先按字体族名找（Windows / 多数 Linux 桌面都命中），
    再退回到逐个文件路径注册（WSL 无桌面环境的常见情形）。
    """
    import matplotlib
    from matplotlib import font_manager

    matplotlib.rcParams["axes.unicode_minus"] = False

    installed = {f.name for f in font_manager.fontManager.ttflist}
    for fam in CJK_FAMILIES:
        if fam in installed:
            matplotlib.rcParams["font.sans-serif"] = [fam, "DejaVu Sans"]
            print(f"[字体] 使用 {fam}")
            return fam

    for path in CJK_CANDIDATES:
        p = Path(path)
        if p.exists():
            try:
                font_manager.fontManager.addfont(str(p))
                name = font_manager.FontProperties(fname=str(p)).get_name()
                matplotlib.rcParams["font.sans-serif"] = [name, "DejaVu Sans"]
                matplotlib.rcParams["axes.unicode_minus"] = False
                print(f"[字体] 使用 {name}  ({path})")
                return path
            except Exception as e:  # noqa: BLE001
                print(f"[字体] {path} 加载失败：{e}")
    print("[字体] 未找到中文字体，图内中文会显示成方块。")
    print("       解决：sudo apt install -y fonts-wqy-microhei  然后重新运行")
    matplotlib.rcParams["axes.unicode_minus"] = False
    return None


# 等级 → 颜色（0 良好 / 1 边缘 / 2 不宜）
GRADE_COLOR = {0: "#5DCAA5", 1: "#EF9F27", 2: "#E24B4A"}
COLOR_MAP = {
    "S1 低": 0, "S2 中": 0, "S3 高": 1, "S4 极高": 2,
    "C1 低": 0, "C2 中": 0, "C3 高": 1, "C4 极高": 2,
    "优良": 0, "良好": 0, "允许": 1, "可疑": 1, "不宜": 2,
    "安全": 0, "边缘": 1, "不适宜": 2, "有害": 2,
    "适宜": 0, "Class I 适宜": 0, "Class II 良好": 1, "Class III 不适宜": 2,
    "低盐 好": 0, "中盐 边缘": 1, "高盐 不宜": 2,
    "软": 0, "中等": 0, "硬": 1, "极硬": 2,
}


def grade_number(series: pd.Series) -> np.ndarray:
    return series.astype(str).map(COLOR_MAP).fillna(0).to_numpy()


# --------------------------------------------------------------------------
# USSL 图钠害分界线
# --------------------------------------------------------------------------
# 原图依据：Wilcox L V. *Classification and Use of Irrigation Waters*,
#           USDA Circular 969, 1955, Figure 2。
#           原版 PDF：ars.usda.gov/arsuserfiles/20360500/pdf_pubs/P0192.pdf（第 10 页）
#
# 标定方法（可复核，不是凭印象画）：
#   1. 从原版 PDF 抽出内嵌位图（2552×3494 px，扫描件，无矢量层）；
#   2. 按暗像素投影定位绘图区边框 → x: 492—1484 px，y: 311—1749 px；
#   3. 横轴 EC 100→5000 µS/cm 为对数刻度，得 583.88 px/decade；
#      纵轴 SAR 0→30 为线性刻度，得 47.93 px/(单位 SAR)；
#   4. 对绘图区 48636 个暗像素做 (斜率 m, 截距 c) 投票，
#      三条斜线以 2887 / 2403 / 2795 票清晰分离，且三者互相平行；
#   5. 换算回数据坐标，端点与整数阈值吻合（见下表）。
#
#   斜线（以 log10(EC) 为自变量，每+1 个数量级 SAR 下降的幅度）：
#       分界        EC=100     EC=250750   EC=2250    EC=5000
#       S1/S2       10.0  →8.2    6.0     3.8       2.2
#       S2/S3       18.0       15.3       12.1       8.8       6.5
#       S3/S4       26.0       22.3       17.8       13.3      10.0
#
# ⚠ 重要更正：斜线属于**USSL 图（SAR ~ EC）**，不属于 Wilcox 图（Na% ~ EC）。
#   Wilcox 图是独立的 Na% 分级图，纵轴等分 20/40/60/80 —— 即水平分带，没有斜线。
#   早期把两者混为一谈，会把 USSL 的斜线安到 Wilcox 图头上。
USSL_SLOPED_BREAKS = {
    #分界名: (EC=100 时的 SAR, 每 decade 下降量)
    "S1/S2": (10.0, 4.591),
    "S2/S3": (18.0, 6.769),
    "S3/S4": (26.0, 9.417),
}
USSL_FLAT_BREAKS = (10.0, 18.0, 26.0)   # 简化版：水平线


def _ussl_sar_at(break_name: str, ec: float) -> float:
    """给定 EC（µS/cm），返回该分界线上对应的 SAR。"""
    s100, drop = USSL_SLOPED_BREAKS[break_name]
    return max(0.0, s100 - drop * (np.log10(max(ec, 100.0)) - 2.0))


def _draw_ussl_sodium(ax, slope_mode: str = "sloped"):
    """在 USSL 子图上画钠害分区（斜线版或水平简化版）。

    slope_mode
    ----------
    "sloped"（默认）——忠实 USDA Circular 969 Fig. 2 原图的倾斜分界 + 分区淡色填充
    "flat"           —— SAR=10/18/26 水平线，二次文献常见的简化画法
    "both"           —— 两者都画（斜线实线、水平线细点线），便于对照说明差异

    分区颜色沿用 GRADE_COLOR：低=绿、中=橙、高=红。
    """
    x_lo, x_hi = 100.0, 5000.0
    xs_dense = np.logspace(2.0, np.log10(x_hi), 300)

    if slope_mode == "flat":
        edges = list(USSL_FLAT_BREAKS)
        get_y = lambda e: e  # noqa: E731  （直接返回常量阈值）
        draw_fill = False
    else:
        order = ["S1/S2", "S2/S3", "S3/S4"]
        get_y = lambda e, n=order: [_ussl_sar_at(nm, e) for nm in n]  # noqa: E731
        edges = order
        draw_fill = True

    if draw_fill:
        # 斜线边界不能用 axhspan，用梯形填充近似：
        # y_lows[:, i] 是第 i 条分界线的SAR 值序列
        y_lows = np.array([get_y(e) for e in xs_dense])   # shape (300, 3)
        bands = [(0, 0, 0), (0, 1, 0), (1, 2, 1), (2, 3, 2)]
        for i0, i1, lv in bands:
            lo = np.zeros_like(xs_dense) if i0 == 0 else y_lows[:, i0 - 1]
            hi = np.full_like(xs_dense, 30.0) if i1 == 3 else y_lows[:, i1 - 1]
            ax.fill_between(xs_dense, lo, np.maximum(hi, lo),
                            color=GRADE_COLOR[lv], alpha=0.10, zorder=0,
                            linewidth=0)

    # 分界线本体
    if slope_mode == "flat":
        for y in USSL_FLAT_BREAKS:
            ax.axhline(y, color="#888780", lw=1.0, ls="--", zorder=2)
    else:
        for name in edges:
            ys = np.array([_ussl_sar_at(name, e) for e in xs_dense])
            ax.plot(xs_dense, ys, color="#5F5E5A", lw=1.1, zorder=2)
        if slope_mode == "both":
            for y in USSL_FLAT_BREAKS:
                ax.axhline(y, color="#B4A7D6", lw=0.8, ls=":", zorder=2)

    # S1—S4 标签：斜线版贴左边界的分带中部，水平版按0/10/18/26/30 的中点
    if slope_mode == "flat":
        ys = [0.0] + list(USSL_FLAT_BREAKS) + [30.0]
        for i, lab in enumerate(["S1", "S2", "S3", "S4"]):
            ax.text(105, (ys[i] + ys[i + 1]) / 2, lab, ha="left",
                    va="center", fontsize=9, color="#5F5E5A")
    else:
        order = ["S1/S2", "S2/S3", "S3/S4"]
        lows = [0.0] + [_ussl_sar_at(n, x_lo) for n in order]
        highs = [_ussl_sar_at(n, x_lo) for n in order] + [30.0]
        for i, lab in enumerate(["S1", "S2", "S3", "S4"]):
            ax.text(105, (lows[i] + highs[i]) / 2, lab, ha="left",
                    va="center", fontsize=9, color="#5F5E5A")


# --------------------------------------------------------------------------
# 绘图
# --------------------------------------------------------------------------
def plot_classic(summary: pd.DataFrame, out_png: Path, ec: pd.Series, ids: list,
                  slope_mode: str = "sloped"):
    import matplotlib.pyplot as plt

    sar = summary["SAR"].to_numpy()
    napct = summary["Na_pct"].to_numpy()
    pi = summary["PI"].to_numpy()
    ecv = pd.to_numeric(ec, errors="coerce").to_numpy()
    total_ion = pd.to_numeric(summary["阳离子合计_meq"], errors="coerce").to_numpy()

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))

    # ---------- (a) USSL：EC ~ SAR ----------
    #
    # ⚠ 分区边界用的是**原图的斜线**，不是常见的水平虚线。
    #   依据：Wilcox L V. Classification and Use of Irrigation Waters.
    #   USDA Circular 969, 1955, Figure 2（原版 PDF 第 10 页）。
    #   该图的钠害分区 LOW/MEDIUM/HIGH/VERY HIGH 由三条**自左上向右下倾斜**的直线界定，
    #   横轴 EC 越往右（盐分越高），同等钠害程度对应的 SAR 阈值越低——
    #   因为高盐环境下即便 SAR 不高，钠也会随灌溉水累积。
    #   二次文献常简化成 SAR=10/18/26 三条水平线（USSL 简化版）。
    #   本函数两种都支持，由 slope_mode 切换，默认 "sloped"（忠实原图）。
    ax = axes[0]
    ax.set_xscale("log")
    ax.set_xlim(100, 5000)
    ax.set_ylim(0, 30)
    for x in (250, 750, 2250):
        ax.axvline(x, color="#888780", lw=0.8, ls="--")
    _draw_ussl_sodium(ax, slope_mode)
    for i, lab in enumerate(["C1", "C2", "C3", "C4"]):
        xs = [100, 250, 750, 2250, 5000]
        ax.text(np.sqrt(xs[i] * xs[i + 1]), 28.8, lab, ha="center",
                va="top", fontsize=9, color="#5F5E5A")
    ax.scatter(ecv, sar, s=42, c="#378ADD", edgecolors="white",
               linewidths=0.6, zorder=3)
    ax.set_xlabel("EC (µS/cm, 25℃)")
    ax.set_ylabel("SAR")
    ax.set_title("(a) USSL 图 — 盐分与钠害风险")
    if slope_mode == "sloped":
        ax.text(0.5, -0.185, "钠害分界为原图斜线（USDA Circular 969, Fig. 2）",
                transform=ax.transAxes, ha="center", va="top",
                fontsize=8, color="#888780")

    # ---------- (b) Wilcox：EC ~ Na% ----------
    #
    # ✅ 这里用水平分带是**正确的**，不要改成斜线。
    #   Wilcox 图与 USSL 图是两回事：
    #     - USSL 图   ：纵轴 SAR，边界在原图里是斜线（见 (a) 面板 _draw_ussl_sodium）
    #     - Wilcox 图 ：纵轴 Na%，边界就是Na% = 20/40/60/80 四条水平线
    #   依据：USDA Circular 969 第 4 页 SSP 分级表（Excellent <20 / Good 20—40 /
    #   Permissible 40—60 / Doubtful 60—80 / Unsuitable >80），
    #   该分级只按 Na% 划档，与 EC 无关，故无斜线。
    #   修正记录：早期版本曾把 USSL 的斜线误记为「Wilcox 原图是斜线楔形」，属错记。
    ax = axes[1]
    ax.set_xscale("log")
    ax.set_xlim(100, 5000)
    ax.set_ylim(0, 100)
    bands = [(0, 20, "优良", 0), (20, 40, "良好", 0),
             (40, 60, "允许", 1), (60, 80, "可疑", 1), (80, 100, "不宜", 2)]
    for lo, hi, lab, lv in bands:
        ax.axhspan(lo, hi, color=GRADE_COLOR[lv], alpha=0.12, zorder=0)
        ax.text(4900, (lo + hi) / 2, lab, ha="right", va="center",
                fontsize=9, color="#5F5E5A",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.5))
    ax.scatter(ecv, napct, s=42, c="#534AB7", edgecolors="white",
               linewidths=0.6, zorder=3)
    ax.set_xlabel("EC (µS/cm, 25℃)")
    ax.set_ylabel("Na+ (%)")
    ax.set_title("(b) Wilcox 图 — 钠百分比")

    # ---------- (c) Doneen：总离子 ~ PI ----------
    ax = axes[2]
    ax.set_xlim(0, max(40, np.nanmax(total_ion) * 1.15 if np.isfinite(total_ion).any() else 40))
    ax.set_ylim(0, 100)
    ax.axhspan(75, 100, color=GRADE_COLOR[0], alpha=0.12, zorder=0)
    ax.axhspan(25, 75, color=GRADE_COLOR[1], alpha=0.12, zorder=0)
    ax.axhspan(0, 25, color=GRADE_COLOR[2], alpha=0.12, zorder=0)
    ax.axhline(75, color="#888780", lw=0.8, ls="--")
    ax.axhline(25, color="#888780", lw=0.8, ls="--")
    for y, lab in [(87, "Class I 适宜"), (50, "Class II 良好"),
                   (12, "Class III 不适宜")]:
        ax.text(ax.get_xlim()[1] * 0.98, y, lab, ha="right",
                va="center", fontsize=9, color="#5F5E5A",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.5))
    ax.scatter(total_ion, pi, s=42, c="#D85A30", edgecolors="white",
               linewidths=0.6, zorder=3)
    ax.set_xlabel("总离子浓度 (meq/L)")
    ax.set_ylabel("PI (%)")
    ax.set_title("(c) Doneen 图 — 渗透指数")

    fig.suptitle("地下水灌溉水质判别图（n=%d）" % len(summary), fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"[出图] {out_png}")


def plot_risk_heatmap(summary: pd.DataFrame, grades: pd.DataFrame,
                      out_png: Path, ids: list):
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm

    cols = [c for c in grades.columns]
    mat = np.column_stack([grade_number(grades[c]) for c in cols])
    cmap = ListedColormap([GRADE_COLOR[0], GRADE_COLOR[1], GRADE_COLOR[2]])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5], cmap.N)

    h = max(3.0, 0.32 * len(summary) + 1.8)
    fig, ax = plt.subplots(figsize=(8.2, h))
    ax.imshow(mat, cmap=cmap, norm=norm, aspect="auto")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([c.replace("_等级", "") for c in cols],
                       rotation=30, ha="right")
    ax.set_yticks(range(len(summary)))
    ax.set_yticklabels([str(i) for i in ids], fontsize=8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            txt = ["适", "边", "险"][int(mat[i, j])]
            ax.text(j, i, txt, ha="center", va="center",
                    fontsize=8, color="white")
    ax.set_title("各样点 × 各指标适宜性（适=符合 边=边缘 险=超限）")
    handles = [plt.Rectangle((0, 0), 1, 1, color=GRADE_COLOR[k])
               for k in (0, 1, 2)]
    ax.legend(handles, ["符合", "边缘", "超限"], loc="upper left",
              bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"[出图] {out_png}")


# --------------------------------------------------------------------------
# 模拟数据（用于在拿到真实数据前跑通流程）
# --------------------------------------------------------------------------
def demo_data(n: int = 24, seed: int = 7) -> pd.DataFrame:
    """构造一份**电荷基本平衡**的模拟数据，用于在拿到真实数据前跑通流程。

    做法：先定阳离子当量总量，按比例拆成 Na/K/Ca/Mg；
    阴离子当量总量与之相等，再拆成 HCO3/Cl/SO4/CO3；最后按当量质量折算回 mg/L。
    另加 ±2% 的随机不平衡，模拟真实实验室误差。
    """
    rng = np.random.default_rng(seed)

    tc = rng.lognormal(mean=np.log(14.0), sigma=0.75, size=n)   # 阳离子总当量 meq/L

    # 阳离子比例：钠占比用 beta 分布放宽，覆盖从优质淡水到高钠水的范围
    f_na = rng.beta(1.8, 2.6, size=n)
    f_k = rng.uniform(0.005, 0.04, size=n)
    rest = 1.0 - f_na - f_k
    f_ca = rng.beta(2.5, 2.5, size=n) * rest
    f_mg = rest - f_ca
    w_cat = np.column_stack([f_na, f_k, f_ca, f_mg])            # Na K Ca Mg

    w_an = rng.dirichlet([3.2, 2.2, 1.8, 0.30], size=n)         # HCO3 Cl SO4 CO3

    cat = tc[:, None] * w_cat
    an = tc[:, None] * w_an * rng.uniform(0.98, 1.02, n)[:, None]
    an[:, 3] = np.where(rng.random(n) < 0.45, 0.0, an[:, 3])     # 部分样品 CO3 未检出

    def mg(meq: np.ndarray, ion: str) -> np.ndarray:
        return np.round(meq * core.EQUIV_WEIGHT[ion], 2)

    K, Na, Ca, Mg = mg(cat[:, 1], "K"), mg(cat[:, 0], "Na"), \
        mg(cat[:, 2], "Ca"), mg(cat[:, 3], "Mg")
    HCO3, Cl, SO4, CO3 = mg(an[:, 0], "HCO3"), mg(an[:, 1], "Cl"), \
        mg(an[:, 2], "SO4"), mg(an[:, 3], "CO3")

    tds = np.round(K + Na + Ca + Mg + 0.5 * HCO3 + Cl + SO4 + CO3, 1)
    depths = np.round(rng.uniform(1.2, 8.5, n), 2)
    aquifers = np.where(depths < 4.5, "潜水", "承压水")
    landforms = np.where(tds < 800, "山前砾质洪积扇",
                         np.where(tds < 1800, "扇缘溢出带", "冲洪积细土平原"))
    textures = np.where(tds < 800, "砂砾", "粉质壤土(亚粘土)")
    no3 = np.round(rng.uniform(1.5, 35.0, n), 2)

    return pd.DataFrame({
        "编号": [f"S{i:02d}" for i in range(1, n + 1)],
        "经度": np.round(rng.uniform(80.5, 82.5, n), 4),
        "纬度": np.round(rng.uniform(43.0, 44.2, n), 4),
        "含水层类型": aquifers,
        "地貌单元": landforms,
        "水位埋深": depths,
        "包气带或表层土壤质地": textures,
        "pH": np.round(rng.normal(7.7, 0.35, n), 2),
        "EC_uScm": np.round(tds / 0.64, 0),
        "TDS_mgL": tds,
        "K_mgL": K, "Na_mgL": Na, "Ca_mgL": Ca, "Mg_mgL": Mg,
        "CO3_mgL": CO3, "HCO3_mgL": HCO3, "Cl_mgL": Cl, "SO4_mgL": SO4,
        "NO3_mgL": no3,
    })


# --------------------------------------------------------------------------
# 主流程
# --------------------------------------------------------------------------
def find_input() -> Path | None:
    for folder in (Path("data"), Path(".")):
        if not folder.exists():
            continue
        for pat in ("*.xlsx", "*.xls", "*.csv"):
            hits = sorted(folder.glob(pat))
            if hits:
                return hits[0]
    return None


def load_any(path: Path) -> pd.DataFrame:
    if path.suffix.lower() == ".csv":
        for enc in ("utf-8-sig", "gbk", "utf-8"):
            try:
                return pd.read_csv(path, encoding=enc)
            except UnicodeDecodeError:
                continue
        raise RuntimeError(f"无法识别 CSV 编码：{path}")
    return pd.read_excel(path, sheet_name=0)


def check_columns(df: pd.DataFrame) -> list[str]:
    df_norm = core.normalize_input_columns(df)
    missing = [f"{i}_mgL" for i in core.REQUIRED_IONS if f"{i}_mgL" not in df_norm.columns]
    return missing


def main() -> int:
    args = [a for a in sys.argv[1:]]
    demo = "--demo" in args

    # 解析 --out <目录>（可选）
    out_arg = None
    slope_mode = "sloped"
    rest = []
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--out" and i + 1 < len(args):
            out_arg, i = args[i + 1], i + 2
            continue
        if a.startswith("--out="):
            out_arg, i = a.split("=", 1)[1], i + 1
            continue
        if a in ("--flat-ussl", "--ussl-flat"):
            # 临时切回水平简化版USSL 分界（对照用）
            slope_mode = "flat"
            i += 1
            continue
        if a == "--ussl-both":
            slope_mode = "both"
            i += 1
            continue
        if a == "--sloped-ussl":
            slope_mode = "sloped"
            i += 1
            continue
        rest.append(a)
        i += 1
    args = [a for a in rest if not a.startswith("--")]

    out_dir = resolve_out_dir(out_arg)

    if demo:
        print("== 演示模式：使用模拟数据 ==")
        df = demo_data()
        src = "模拟数据"
    elif args:
        src_path = Path(args[0])
        if not src_path.exists():
            print(f"找不到文件：{src_path}")
            return 1
        df = load_any(src_path)
        src = str(src_path)
    else:
        src_path = find_input()
        if src_path is None:
            print("data/ 目录下没有 xlsx 或 csv 文件。")
            print("→ 先用 make_template.py 建模板，把数据填进去；")
            print("→ 或者先跑 `python compute_iqi.py --demo` 看效果。")
            return 1
        df = load_any(src_path)
        src = str(src_path)

    print(f"[输入] {src}   共 {len(df)} 行 × {len(df.columns)} 列")

    missing = check_columns(df)
    if missing:
        print("\n[缺少必要的列] " + ", ".join(missing))
        print("请核对列名——列名支持 `<离子>_mgL`（如 Na_mgL）或简写 `<离子>`（如 Na）。")
        print("可用 `python make_template.py` 生成标准模板。")
        return 1

    need_font = setup_cjk_font()
    result = core.run_all(df, ec_col="EC_uScm")
    full, bal, summary = result["full"], result["balance"], result["summary"]
    pca_w = result.get("pca_weights", pd.DataFrame())
    iwqi_limits = result.get("iwqi_limits", pd.DataFrame())
    diag = result.get("diagnosis", pd.DataFrame())
    agro = result.get("agronomic", pd.DataFrame())
    fa_tab = result.get("factor_table", pd.DataFrame())

    # ---- 写结果 ----
    f1 = out_dir / "01_指标计算结果.xlsx"
    id_s = df["编号"] if "编号" in df.columns else pd.Series(range(1, len(df) + 1), name="编号")
    with pd.ExcelWriter(f1, engine="openpyxl") as w:
        full.to_excel(w, sheet_name="指标结果", index=False)
        bal.to_excel(w, sheet_name="离子平衡校核", index=False)
        summary.to_excel(w, sheet_name="指标与分级", index=False)
        if len(pca_w):
            pca_w.to_excel(w, sheet_name="PCA本地权重对照", index=False)
        if len(iwqi_limits):
            iwqi_limits.to_excel(w, sheet_name="IWQI赋分端点", index=False)
        if len(diag):
            diag_out = pd.concat([id_s.reset_index(drop=True),
                                  summary[["水化学类型", "阿列金分类", "SAR", "Na_pct", "RSC", "PI", "IWQI", "IWQI_PCA本地"]].reset_index(drop=True),
                                  diag.reset_index(drop=True)], axis=1)
            diag_out.to_excel(w, sheet_name="多指标冲突与风险诊断", index=False)
        if len(agro):
            agro_out = pd.concat([id_s.reset_index(drop=True),
                                  summary[["水化学类型"]].reset_index(drop=True),
                                  agro.reset_index(drop=True)], axis=1)
            agro_out.to_excel(w, sheet_name="农艺淋洗与滴灌堵塞", index=False)
        if len(fa_tab):
            fa_tab.to_excel(w, sheet_name="R型因子分析载荷表", index=False)
    print(f"[结果] {f1}")

    # ---- 离子平衡单独一张 + 超标清单 ----
    ibe = pd.to_numeric(bal["IBE_pct"], errors="coerce")
    bad = bal[ibe.abs() > 10]
    f2 = out_dir / "02_离子平衡校核.xlsx"
    with pd.ExcelWriter(f2, engine="openpyxl") as w:
        bal.to_excel(w, sheet_name="全部样品", index=False)
        if len(bad):
            bad.to_excel(w, sheet_name="超限样品(需复核)", index=False)
    print(f"[结果] {f2}")

    # ---- 控制台摘要 ----
    print("\n================ 摘要 ================")
    print(f"|IBE| 最大 {ibe.abs().max():.2f}% ，"
          f"合格(<5%) {(ibe.abs() < 5).sum()} 个，"
          f"超限(>10%) {(ibe.abs() > 10).sum()} 个")
    if (ibe.abs() > 10).any():
        print("  ⚠ 超限样品：" +
              ", ".join(str(x) for x in bal.index[ibe.abs() > 10]))

    print("\n--- 各指标分级统计 ---")
    for col in [c for c in summary.columns if c.endswith("_等级")]:
        vc = summary[col].astype(str).value_counts()
        print(f"  {col.replace('_等级', ''):8s} " +
              "  ".join(f"{k}:{v}" for k, v in vc.items()))
    if "EC来源" in summary.columns:
        print(f"\nEC 数据来源：{summary['EC来源'].iloc[0]}")
        if "估算" in str(summary["EC来源"].iloc[0]):
            print("  ⚠ 盐分分级用的是 TDS 估算值，正式发表前请用实测 EC 复核。")
    print("======================================\n")

    # ---- 出图 ----
    try:
        ids = (df["编号"] if "编号" in df.columns
               else pd.Series(range(1, len(df) + 1))).astype(str).tolist()
        if need_font is not None:
            plot_classic(summary, out_dir / "03_判别图.png",
                         summary["EC_uScm_用于分级"], ids,
                         slope_mode=slope_mode)
            plot_risk_heatmap(summary, result["grades"],
                              out_dir / "04_风险热图.png", ids)
        else:
            print("[跳过出图] 没有中文字体，先装了再跑；计算结果是好的。")
    except Exception as e:  # noqa: BLE001
        print(f"[出图失败] {e}\n计算结果已正常写出，不影响数据部分。")

    print("完成。去输出目录看结果。")
    print("→ 成因图（Piper/Gibbs/Durov/Stiff/Schoeller）：python plot_origin.py"
          "   （需 wqchartpy，见 requirements.txt）")
    if slope_mode == "sloped":
        print("→ USSL 分界：斜线版（USDA Circular 969 Fig. 2 原图）。"
              "若要与旧文献图对齐，加 --flat-ussl 切水平版。")
    else:
        print(f"→ USSL 分界：{slope_mode} 模式。去掉开关即回斜线版。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
