"""灌溉水质指标计算核心库

用途：伊犁河流域地下水灌溉适宜性评价中，由常规水化学数据计算
      12 项指标并分级——
      钠害组：SAR / SARadj / Na% / SSP
      渗透组：PI / PS
      碱害组：RSC / RSBC
      其他  ：KR / SCAR / MH(MAR) / TH

约定
----
1. 输入：各离子浓度一律以 **mg/L** 为单位（水化学报告的常规单位）。
2. 内部：先换算成 **meq/L**（毫克当量），再计算所有指标。
3. 输出：每个指标同时给出**数值**与**等级文字**，便于直接进表格/成图。

阈值出处（务必在论文方法章节引用原文，不要只引二手文献）
----------------------------------------------------------
- SAR、EC 分级 ：Richards L A. Diagnosis and Improvement of Saline and
                 Alkali Soils. USDA Handbook 60, 1954.
- Na%          ：Wilcox L V. Classification and Use of Irrigation Waters.
                 USDA Circular 969, 1955.
- RSC          ：Eaton F M. Soil Science, 1950, 69(2): 123-133.
- SARadj       ：Eaton F M. 1950（pHc 校正式）；Ayers R S, Westcot D W.
                 Water Quality for Agriculture. FAO Irrig & Drain Paper 29, 1985
                 （adj.SAR = SAR × [1 + (8.4 − pHc)]，pHc 查表值取 FAO 29 Table 25,
                 Nakayama 1982）。
- KR           ：Kelly W P. 1940 / 1963.
- PI           ：Doneen L D. Notes on Water Quality in Agriculture. 1964.
- PS           ：Doneen L D. 1964（PS = Cl + ½SO₄）。
- MH (MAR)     ：Szabolcs I, Darab C. 1964.
- TH           ：Durfor C N, Becker E. 1964（<75 软 / 75-150 中 / 150-300 硬 / >300 极硬）。
- RSBC         ：Eaton F M. 1950；分级参照 Gupta R D. 1986（<5 适宜 / 5-10 边缘 / >10 不宜）。
- SCAR         ：Gupta R D. 1986（高矿化度、Mg/Ca>1 时以 SCAR 代替 SAR；数值界与 SAR 一致）。
- SSP          ：Wilcox L V. 1955（与 Na% 同为五级：20/40/60/80 分档）。
"""

from __future__ import annotations

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------
# 一、常量：相对原子质量 与 离子当量质量
# --------------------------------------------------------------------------
_ATOMIC = {
    "H": 1.00794, "C": 12.0107, "O": 15.9994,
    "N": 14.0067, "S": 32.065, "Cl": 35.453,
    "K": 39.0983, "Na": 22.98977, "Ca": 40.078, "Mg": 24.305,
}

# 各离子的摩尔质量 (g/mol)
MOLAR_MASS = {
    "K":    _ATOMIC["K"],
    "Na":   _ATOMIC["Na"],
    "Ca":   _ATOMIC["Ca"],
    "Mg":   _ATOMIC["Mg"],
    "Cl":   _ATOMIC["Cl"],
    "SO4":  _ATOMIC["S"] + 4 * _ATOMIC["O"],
    "HCO3": _ATOMIC["H"] + _ATOMIC["C"] + 3 * _ATOMIC["O"],
    "CO3":  _ATOMIC["C"] + 3 * _ATOMIC["O"],
    "NO3":  _ATOMIC["N"] + 3 * _ATOMIC["O"],
}

# 电荷数
CHARGE = {"K": 1, "Na": 1, "Ca": 2, "Mg": 2,
          "Cl": 1, "SO4": 2, "HCO3": 1, "CO3": 2, "NO3": 1}

# 当量质量 (g/eq) = 摩尔质量 / 电荷数
EQUIV_WEIGHT = {k: MOLAR_MASS[k] / CHARGE[k] for k in MOLAR_MASS}

# 参与计算的阳离子 / 阴离子（NO3 只参与离子平衡，不参与指标）
CATIONS = ["K", "Na", "Ca", "Mg"]
ANIONS = ["Cl", "SO4", "HCO3", "CO3", "NO3"]

# 输入表里应当存在的列名（顺序即建议顺序）
REQUIRED_IONS = ["K", "Na", "Ca", "Mg", "CO3", "HCO3", "Cl", "SO4"]


# --------------------------------------------------------------------------
# 二、单位换算与数据校核
# --------------------------------------------------------------------------
def to_meq(df: pd.DataFrame, ions: list[str] | None = None) -> pd.DataFrame:
    """把 mg/L 换算成 meq/L，返回新的列 `<离子>_meq`。

    meq/L = (mg/L) / 当量质量
    """
    ions = ions or REQUIRED_IONS
    out = df.copy()
    for ion in ions:
        col = f"{ion}_mgL"
        if col not in out.columns:
            raise KeyError(f"输入表缺少列：{col}")
        out[f"{ion}_meq"] = pd.to_numeric(out[col], errors="coerce") / EQUIV_WEIGHT[ion]
    return out


def ion_balance(df_meq: pd.DataFrame) -> pd.DataFrame:
    """离子平衡校核（IBE）。

    IBE(%) = (Σ阳离子 - Σ阴离子) / (Σ阳离子 + Σ阴离子) × 100     （单位 meq/L）

    判据：|IBE| < 5% 为严格合格；< 10% 为宽松合格；超出应复核或剔除。
    """
    cat = sum(df_meq[f"{i}_meq"] for i in CATIONS)
    an = sum(df_meq[f"{i}_meq"] for i in ANIONS if f"{i}_meq" in df_meq.columns)
    ibe = (cat - an) / (cat + an) * 100

    out = pd.DataFrame({
        "阳离子合计_meq": cat,
        "阴离子合计_meq": an,
        "IBE_pct": ibe,
    })
    out["IBE_判定"] = pd.cut(
        ibe.abs(),
        bins=[-np.inf, 5, 10, np.inf],
        labels=["合格(<5%)", "可接受(5~10%)", "超限(>10%)"],
    )
    return out


# --------------------------------------------------------------------------
# 三、指标计算
# --------------------------------------------------------------------------
# SARadj 用：pK2'−pKc' 查表（FAO 29 号 Table 25，Nakayama 1982）。
# 自变量 = (Ca+Mg+Na) 合计 meq/L；表值经线性插值后使用。
_PK2PKC_X = np.array([0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.75,
                      1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0,
                      10.0, 12.5, 15.0, 20.0, 30.0, 50.0, 80.0])
_PK2PKC_Y = np.array([2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.1, 2.1,
                      2.1, 2.1, 2.1, 2.2, 2.2, 2.2, 2.2, 2.2, 2.2, 2.3,
                      2.3, 2.3, 2.3, 2.4, 2.4, 2.5, 2.5])


def compute_indices(df_meq: pd.DataFrame) -> pd.DataFrame:
    """计算灌溉水质指标。输入必须是已换算为 meq/L 的表。"""
    d = df_meq
    na, k = d["Na_meq"], d["K_meq"]
    ca, mg = d["Ca_meq"], d["Mg_meq"]
    hco3, co3 = d["HCO3_meq"], d["CO3_meq"]

    res = pd.DataFrame(index=d.index)

    # SAR = Na / sqrt((Ca+Mg)/2)
    res["SAR"] = na / np.sqrt((ca + mg) / 2)

    # Na% = (Na+K)/(Ca+Mg+Na+K) × 100
    res["Na_pct"] = (na + k) / (ca + mg + na + k) * 100

    # RSC = (CO3+HCO3) - (Ca+Mg)   （meq/L）
    res["RSC"] = (co3 + hco3) - (ca + mg)

    # KR = Na / (Ca+Mg)
    res["KR"] = na / (ca + mg)

    # PI = (Na + sqrt(HCO3)) / (Ca+Mg+Na) × 100
    res["PI"] = (na + np.sqrt(hco3)) / (ca + mg + na) * 100

    # MH (镁危害) = Mg/(Ca+Mg) × 100
    res["MH"] = mg / (ca + mg) * 100

    # SSP = Na/(Ca+Mg+Na) × 100
    res["SSP"] = na / (ca + mg + na) * 100

    # SARadj（调整钠吸附比）= SAR × [1 + (8.4 − pHc)]
    #   pHc = (pK2'−pKc') + pCa + pAlk（FAO 29 号 Table 25 / Nakayama 1982）
    #   pCa  = −lg(Ca 的 mol/L 浓度)   = −lg(Ca_meq / 2000)
    #   pAlk = −lg(碱度 mol/L：HCO₃ + ½CO₃) = −lg((HCO₃_meq + CO₃_meq/2) / 1000)
    #   pK2'−pKc' 由 (Ca+Mg+Na) 合计 meq/L 查表（上表线性插值）
    with np.errstate(divide="ignore", invalid="ignore"):
        pk2_pkc = pd.Series(np.interp(na + ca + mg, _PK2PKC_X, _PK2PKC_Y),
                            index=d.index)
        p_ca = -np.log10(ca / 2000.0)
        p_alk = -np.log10((hco3 + co3 / 2) / 1000.0)
        phc = pk2_pkc + p_ca + p_alk
        res["SARadj"] = (res["SAR"] * (1 + (8.4 - phc))).clip(lower=0)

    # PS（潜在盐度，Doneen 1964）= Cl + ½SO₄    （meq/L）
    res["PS"] = d["Cl_meq"] + d["SO4_meq"] / 2

    # TH（总硬度）= (Ca + Mg) × 50 → mg/L CaCO₃   （meq/L × 50 = mg/L CaCO₃）
    res["TH"] = (ca + mg) * 50

    # RSBC（残余碳酸氢钠，Eaton 1950）= HCO₃ − Ca   （meq/L）
    res["RSBC"] = hco3 - ca

    # SCAR（钠钙活度比，Gupta 1986）= Na / √Ca   （meq/L）
    #   适用：EC > 5 dS/m 且 Mg/Ca > 1 的水——此时 SAR 用 (Ca+Mg) 均值会低估钠害。
    res["SCAR"] = na / np.sqrt(ca)

    return res


# --------------------------------------------------------------------------
# 四、分级
# --------------------------------------------------------------------------
def classify(idx: pd.DataFrame, ec_uscm: pd.Series | None = None) -> pd.DataFrame:
    """按文献阈值给出每个指标的等级文字。

    ec_uscm：电导率（µS/cm, 25℃）。若为 None，则跳过盐分危害分级。
    """
    g = pd.DataFrame(index=idx.index)

    # --- SAR（钠害风险，USSL S1~S4）
    g["SAR_等级"] = pd.cut(
        idx["SAR"], bins=[-np.inf, 10, 18, 26, np.inf],
        labels=["S1 低", "S2 中", "S3 高", "S4 极高"], right=False,
    )

    # --- EC（盐分危害，USSL C1~C4）
    if ec_uscm is not None:
        g["EC_等级"] = pd.cut(
            ec_uscm, bins=[-np.inf, 250, 750, 2250, np.inf],
            labels=["C1 低", "C2 中", "C3 高", "C4 极高"], right=False,
        )

    # --- Na%（Wilcox）
    g["Na_pct_等级"] = pd.cut(
        idx["Na_pct"], bins=[-np.inf, 20, 40, 60, 80, np.inf],
        labels=["优良", "良好", "允许", "可疑", "不宜"], right=False,
    )

    # --- RSC（Eaton）
    g["RSC_等级"] = pd.cut(
        idx["RSC"], bins=[-np.inf, 1.25, 2.5, np.inf],
        labels=["安全", "边缘", "不宜"], right=False,
    )

    # --- KR（Kelly）
    g["KR_等级"] = pd.cut(
        idx["KR"], bins=[-np.inf, 1, np.inf],
        labels=["适宜", "不适宜"], right=False,
    )

    # --- PI（Doneen）
    g["PI_等级"] = pd.cut(
        idx["PI"], bins=[-np.inf, 25, 75, np.inf],
        labels=["Class III 不适宜", "Class II 良好", "Class I 适宜"], right=False,
    )

    # --- MH / MAR
    g["MH_等级"] = pd.cut(
        idx["MH"], bins=[-np.inf, 50, np.inf],
        labels=["安全", "有害"], right=False,
    )

    # --- SARadj（调整钠吸附比，Eaton 1950；数值界与 SAR 一致）
    g["SARadj_等级"] = pd.cut(
        idx["SARadj"], bins=[-np.inf, 10, 18, 26, np.inf],
        labels=["S1 低", "S2 中", "S3 高", "S4 极高"], right=False,
    )

    # --- SSP（可溶钠百分数，Wilcox 1955 五级，与 Na% 一致）
    g["SSP_等级"] = pd.cut(
        idx["SSP"], bins=[-np.inf, 20, 40, 60, 80, np.inf],
        labels=["优良", "良好", "允许", "可疑", "不宜"], right=False,
    )

    # --- PS（潜在盐度，Doneen 1964）
    g["PS_等级"] = pd.cut(
        idx["PS"], bins=[-np.inf, 3, 15, np.inf],
        labels=["低盐 好", "中盐 边缘", "高盐 不宜"], right=False,
    )

    # --- TH（总硬度，Durfor & Becker 1964；A5 文献：>300 极硬）
    g["TH_等级"] = pd.cut(
        idx["TH"], bins=[-np.inf, 75, 150, 300, np.inf],
        labels=["软", "中等", "硬", "极硬"], right=False,
    )

    # --- RSBC（残余碳酸氢钠，Eaton 1950；分级参照 Gupta 1986）
    g["RSBC_等级"] = pd.cut(
        idx["RSBC"], bins=[-np.inf, 5, 10, np.inf],
        labels=["适宜", "边缘", "不宜"], right=False,
    )

    # --- SCAR（钠钙活度比，Gupta 1986；数值界与 SAR 一致）
    g["SCAR_等级"] = pd.cut(
        idx["SCAR"], bins=[-np.inf, 10, 18, 26, np.inf],
        labels=["S1 低", "S2 中", "S3 高", "S4 极高"], right=False,
    )

    return g


# 每个指标的"风险权重"：2=不宜 / 1=边缘 / 0=良好。用于快速统计风险样品数。
RISK_LEVEL = {
    "SAR_等级":  {"S3 高": 1, "S4 极高": 2},
    "SARadj_等级": {"S3 高": 1, "S4 极高": 2},
    "EC_等级":   {"C3 高": 1, "C4 极高": 2},
    "Na_pct_等级": {"可疑": 1, "不宜": 2},
    "SSP_等级":  {"可疑": 1, "不宜": 2},
    "RSC_等级":  {"边缘": 1, "不宜": 2},
    "RSBC_等级": {"边缘": 1, "不宜": 2},
    "KR_等级":   {"不适宜": 2},
    "SCAR_等级": {"S3 高": 1, "S4 极高": 2},
    "PI_等级":   {"Class II 良好": 1, "Class III 不适宜": 2},
    "PS_等级":   {"中盐 边缘": 1, "高盐 不宜": 2},
    "MH_等级":   {"有害": 2},
    "TH_等级":   {"硬": 1, "极硬": 2},
}


def risk_score(grade: pd.DataFrame) -> pd.Series:
    """把各指标等级折算成一个 0~N 的风险分，用于排序与制图。"""
    total = pd.Series(0.0, index=grade.index)
    for col, mapping in RISK_LEVEL.items():
        if col in grade.columns:
            total += grade[col].astype(str).map(mapping).fillna(0)
    return total


# --------------------------------------------------------------------------
# 五、一步到位：从原始 mg/L 表算出全部结果
# --------------------------------------------------------------------------
def run_all(df_raw: pd.DataFrame, ec_col: str | None = "EC_uScm",
            id_col: str | None = None) -> dict[str, pd.DataFrame]:
    """输入原始表（离子浓度 mg/L），返回 {原始+换算, 校核, 指标, 分级, 汇总}。

    若 ec_col 为 None 或该列不存在，会自动用 TDS 估算 EC（EC ≈ TDS/0.64），
    并在结果里标注来源，**正式发表前请用实测 EC 复核**。
    """
    df_meq = to_meq(df_raw)
    bal = ion_balance(df_meq)
    idx = compute_indices(df_meq)

    ec = None
    ec_source = "无"
    if ec_col and ec_col in df_raw.columns and df_raw[ec_col].notna().any():
        ec = pd.to_numeric(df_raw[ec_col], errors="coerce")
        ec_source = "实测"
    elif "TDS_mgL" in df_raw.columns and df_raw["TDS_mgL"].notna().any():
        ec = pd.to_numeric(df_raw["TDS_mgL"], errors="coerce") / 0.64
        ec_source = "由TDS估算(TDS/0.64)"

    grade = classify(idx, ec)
    score = risk_score(grade)

    summary = pd.concat([idx, grade,
                         bal[["阳离子合计_meq", "阴离子合计_meq", "IBE_pct"]]],
                        axis=1)
    summary["风险分"] = score
    summary["EC_uScm_用于分级"] = ec if ec is not None else np.nan
    summary["EC来源"] = ec_source

    full = pd.concat([df_raw.reset_index(drop=True),
                      df_meq[[c for c in df_meq.columns if c.endswith("_meq")]],
                      bal.reset_index(drop=True),
                      summary.reset_index(drop=True)], axis=1)

    return {"full": full, "balance": bal, "indices": idx,
            "grades": grade, "summary": summary}
