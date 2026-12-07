"""灌溉水质指标与《水文地球化学》成因计算核心库

用途：伊犁河流域地下水灌溉适宜性评价及盐分风险识别中，由常规水化学数据计算：
      1. 12 项灌溉水质评价指标并分级：
         - 钠害组：SAR / SARadj / Na% / SSP / KR / SCAR
         - 渗透组：ECw / PI / PS
         - 碱害组：RSC / RSBC
         - 其他组：MH(MAR) / TH
      2. 《水文地球化学》分类、热力学与成因指标：
         - 毫克当量百分数（meq%）、舒卡列夫水化学类型自动命名（25% 阈值）、阿列金（Alekin）分类
         - 干残渣 TDS 热分解理论折算校核（TDI − ½HCO₃⁻）与矿化度五级分类
         - 氯碱指数（CAI-1 / CAI-2）与阳离子交替吸附方向判别
         - 《水文地球化学》四大经典成因系数（钠氯系数/变质系数、脱硫酸系数、钙镁系数、盐化系数）
         - Gaillardet 端元对数图摩尔比（Ca/Na、HCO₃/Na、Mg/Na）
         - 矿物饱和指数（SI_方解石、SI_白云石、SI_石膏、SI_岩盐）、二氧化碳分压 lg(P_CO2) 与脱白云石化判别
           （已修复 pH<8.34 样品实测 CO₃²⁻=0 时由碳酸二级电离平衡 K₂=10⁻¹⁰·³³ 自动推算 a_CO3²⁻）
      3. IWQI 综合指数（同时输出 Meireles 2010 默认权重版与 PCA 本地化定权版）
      4. 多指标一致性/冲突自动诊断、潜水临界埋深（d_c）次生盐渍化预警与分区治理建议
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

# 当量质量 (g/eq 或 mg/meq) = 摩尔质量 / 电荷数
EQUIV_WEIGHT = {k: MOLAR_MASS[k] / CHARGE[k] for k in MOLAR_MASS}

# 参与计算的阳离子 / 阴离子（NO3 参与离子平衡与 CAI-2，不参与舒卡列夫命名）
CATIONS = ["K", "Na", "Ca", "Mg"]
ANIONS = ["Cl", "SO4", "HCO3", "CO3", "NO3"]
MAJOR_ANIONS = ["HCO3", "SO4", "Cl", "CO3"]
MAJOR_CATIONS = ["Ca", "Mg", "Na", "K"]

# 输入表里应当存在的八大离子标准名
REQUIRED_IONS = ["K", "Na", "Ca", "Mg", "CO3", "HCO3", "Cl", "SO4"]


# --------------------------------------------------------------------------
# 一b、列名自动兼容与归一化（无缝支持《灌溉水质数据需求表.xlsx》简写列名）
# --------------------------------------------------------------------------
_COLUMN_ALIASES = {
    "K_mgL":    ["K", "K+", "K(mg/L)", "K_mg/L", "钾"],
    "Na_mgL":   ["Na", "Na+", "Na(mg/L)", "Na_mg/L", "钠"],
    "Ca_mgL":   ["Ca", "Ca2+", "Ca(mg/L)", "Ca_mg/L", "钙"],
    "Mg_mgL":   ["Mg", "Mg2+", "Mg(mg/L)", "Mg_mg/L", "镁"],
    "CO3_mgL":  ["CO3", "CO32-", "CO3(mg/L)", "CO3_mg/L", "碳酸根"],
    "HCO3_mgL": ["HCO3", "HCO3-", "HCO3(mg/L)", "HCO3_mg/L", "重碳酸根"],
    "Cl_mgL":   ["Cl", "Cl-", "Cl(mg/L)", "Cl_mg/L", "氯", "氯离子"],
    "SO4_mgL":  ["SO4", "SO42-", "SO4(mg/L)", "SO4_mg/L", "硫酸根"],
    "NO3_mgL":  ["NO3", "NO3-", "NO3(mg/L)", "NO3_mg/L", "硝酸根"],
    "EC_uScm":  ["EC", "ECw", "EC(uS/cm)", "EC(µS/cm)", "电导率"],
    "TDS_mgL":  ["TDS", "TDS(mg/L)", "溶解性总固体", "矿化度_mgL"],
}


def normalize_input_columns(df: pd.DataFrame) -> pd.DataFrame:
    """将常见简写列名（如 K、Na、EC、TDS）自动映射补充为标准列名（K_mgL、EC_uScm 等）。"""
    out = df.copy()
    col_strip_map = {str(c).strip(): c for c in out.columns}
    for target, aliases in _COLUMN_ALIASES.items():
        if target in out.columns:
            continue
        for alias in aliases:
            if alias in col_strip_map:
                out[target] = out[col_strip_map[alias]]
                break
    return out


# --------------------------------------------------------------------------
# 二、单位换算、毫克当量百分数、水化学分类与数据校核
# --------------------------------------------------------------------------
def to_meq(df: pd.DataFrame, ions: list[str] | None = None) -> pd.DataFrame:
    """把 mg/L 换算成 meq/L 与 mmol/L，并计算阴阳离子毫克当量百分数（meq%）。

    meq/L  = (mg/L) / 当量质量
    mmol/L = (mg/L) / 摩尔质量
    """
    out = normalize_input_columns(df)
    ions = ions or REQUIRED_IONS
    for ion in ions:
        col = f"{ion}_mgL"
        if col not in out.columns:
            raise KeyError(f"输入表缺少列：{col}（或简写列 {ion}）")
        # 缺测不等于零浓度；保留 NaN，使 IWQI 缺项时不生成完整得分。
        vals = pd.to_numeric(out[col], errors="coerce")
        out[f"{ion}_meq"] = vals / EQUIV_WEIGHT[ion]
        out[f"{ion}_mmol"] = vals / MOLAR_MASS[ion]

    # 可选 NO3_mgL
    if "NO3_mgL" in out.columns and "NO3_meq" not in out.columns:
        vals_no3 = pd.to_numeric(out["NO3_mgL"], errors="coerce").fillna(0.0)
        out["NO3_meq"] = vals_no3 / EQUIV_WEIGHT["NO3"]
        out["NO3_mmol"] = vals_no3 / MOLAR_MASS["NO3"]

    # 计算八大离子毫克当量百分数（阴阳离子各自合为 100%，供 Piper 图与舒卡列夫命名）
    cat_sum = sum(out[f"{i}_meq"] for i in MAJOR_CATIONS).replace(0, np.nan)
    an_sum = sum(out[f"{i}_meq"] for i in MAJOR_ANIONS).replace(0, np.nan)
    for i in MAJOR_CATIONS:
        out[f"{i}_meq_pct"] = out[f"{i}_meq"] / cat_sum * 100.0
    for j in MAJOR_ANIONS:
        out[f"{j}_meq_pct"] = out[f"{j}_meq"] / an_sum * 100.0

    return out


def water_types(df_meq: pd.DataFrame) -> pd.DataFrame:
    """按《水文地球化学》规则自动判定舒卡列夫水化学类型（25% 阈值）与阿列金（Alekin）分类。"""
    res = pd.DataFrame(index=df_meq.index)

    # 1. 舒卡列夫命名（阴离子在前，阳离子在后；>25% 参与命名，按占比从大到小排）
    #    注：按国内惯例，Na+K 常合并判断或分别按 Na、K 判断；此处若 Na<25% 但 Na+K>=25% 则标 Na+K
    an_names = {"HCO3": "HCO₃", "SO4": "SO₄", "Cl": "Cl", "CO3": "CO₃"}
    cat_names = {"Ca": "Ca", "Mg": "Mg", "Na": "Na", "K": "K"}

    sh_list = []
    alekin_list = []
    for idx in df_meq.index:
        row = df_meq.loc[idx]
        # 阴离子（CO3 并入 HCO3 还是单列：舒卡列夫常规将 HCO3+CO3 合称 HCO3）
        an_pcts = {
            "HCO3": float(row.get("HCO3_meq_pct", 0.0)) + float(row.get("CO3_meq_pct", 0.0)),
            "SO4":  float(row.get("SO4_meq_pct", 0.0)),
            "Cl":   float(row.get("Cl_meq_pct", 0.0)),
        }
        cat_pcts = {
            "Ca": float(row.get("Ca_meq_pct", 0.0)),
            "Mg": float(row.get("Mg_meq_pct", 0.0)),
            "Na": float(row.get("Na_meq_pct", 0.0)) + float(row.get("K_meq_pct", 0.0)),
        }

        sel_an = [an_names[k] for k, v in sorted(an_pcts.items(), key=lambda x: -x[1]) if v >= 25.0]
        if not sel_an:
            top_an = max(an_pcts.items(), key=lambda x: x[1])[0]
            sel_an = [an_names[top_an]]

        sel_cat = [cat_names[k] for k, v in sorted(cat_pcts.items(), key=lambda x: -x[1]) if v >= 25.0]
        if not sel_cat:
            top_cat = max(cat_pcts.items(), key=lambda x: x[1])[0]
            sel_cat = [cat_names[top_cat]]

        sh_list.append(f"{'·'.join(sel_an)}-{'·'.join(sel_cat)}")

        # 2. 阿列金（Alekin）分类：部（C / S / Cl）+ 组（Ca / Mg / Na）+ 型（I / II / III）
        dom_an_key = max(an_pcts.items(), key=lambda x: x[1])[0]
        alekin_class = {"HCO3": "C", "SO4": "S", "Cl": "Cl"}[dom_an_key]
        dom_cat_key = max(cat_pcts.items(), key=lambda x: x[1])[0]

        hco3_c = float(row.get("HCO3_meq", 0.0)) + float(row.get("CO3_meq", 0.0))
        so4_c = float(row.get("SO4_meq", 0.0))
        ca_mg = float(row.get("Ca_meq", 0.0)) + float(row.get("Mg_meq", 0.0))

        if hco3_c > ca_mg:
            alekin_type = "I(苏打型)"
        elif ca_mg <= hco3_c + so4_c:
            alekin_type = "II"
        else:
            alekin_type = "III"
        alekin_list.append(f"{alekin_class}_{alekin_type}^{dom_cat_key}")

    res["水化学类型"] = sh_list
    res["阿列金分类"] = alekin_list
    return res


def ion_balance(df_meq: pd.DataFrame) -> pd.DataFrame:
    """离子平衡校核（CBE/IBE）与《水文地球化学》干残渣 TDS 热分解校核。

    IBE(%) = (Σ阳离子 - Σ阴离子) / (Σ阳离子 + Σ阴离子) × 100     （单位 meq/L）
    判据：|IBE| ≤ 5% 为严格合格；5%~10% 为可接受；>10% 应复核或剔除。

    TDS 热分解折算原理（§2.4.2）：
    2HCO₃⁻ → CO₃²⁻ + H₂O↑ + CO₂↑，蒸干称重法实测 TDS 约为 (TDI - 0.5 × HCO₃_mgL)。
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

    # 干残渣 TDS 理论值与矿化度五级分类（《水文地球化学》标准）
    if all(f"{i}_mgL" in df_meq.columns for i in REQUIRED_IONS):
        tdi = sum(pd.to_numeric(df_meq[f"{i}_mgL"], errors="coerce").fillna(0.0)
                  for i in REQUIRED_IONS)
        hco3_mg = pd.to_numeric(df_meq["HCO3_mgL"], errors="coerce").fillna(0.0)
        tds_calc = tdi - 0.5 * hco3_mg
        out["TDI_八大离子总和_mgL"] = np.round(tdi, 2)
        out["TDS_理论干残渣_mgL"] = np.round(tds_calc, 2)
        tds_ref = (pd.to_numeric(df_meq["TDS_mgL"], errors="coerce")
                   if "TDS_mgL" in df_meq.columns else tds_calc)
        out["矿化度_分级"] = pd.cut(
            tds_ref,
            bins=[-np.inf, 1000, 3000, 10000, 50000, np.inf],
            labels=["淡水(<1g/L)", "微咸水(1~3g/L)", "咸水(3~10g/L)",
                    "盐水(10~50g/L)", "卤水(≥50g/L)"],
            right=False,
        )
    return out


# --------------------------------------------------------------------------
# 三、指标计算（12 项灌溉指标 + 《水文地球化学》成因系数与氯碱指数）
# --------------------------------------------------------------------------
# SARadj 用：pK2'−pKc' 查表（FAO 29 号 Table 25，Nakayama 1982）。
_PK2PKC_X = np.array([0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.75,
                      1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0,
                      10.0, 12.5, 15.0, 20.0, 30.0, 50.0, 80.0])
_PK2PKC_Y = np.array([2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.1, 2.1,
                      2.1, 2.1, 2.1, 2.2, 2.2, 2.2, 2.2, 2.2, 2.2, 2.3,
                      2.3, 2.3, 2.3, 2.4, 2.4, 2.5, 2.5])


def compute_indices(df_meq: pd.DataFrame) -> pd.DataFrame:
    """计算 12 项灌溉水质指标 + 《水文地球化学》氯碱指数与四大成因系数。输入须含 _meq 列。"""
    d = df_meq
    na, k = d["Na_meq"], d["K_meq"]
    ca, mg = d["Ca_meq"], d["Mg_meq"]
    hco3, co3 = d["HCO3_meq"], d["CO3_meq"]
    cl, so4 = d["Cl_meq"], d["SO4_meq"]
    no3 = d["NO3_meq"] if "NO3_meq" in d.columns else pd.Series(0.0, index=d.index)

    res = pd.DataFrame(index=d.index)

    # ---- (A) 12 项灌溉适宜性评价指标 ----
    # 1. SAR = Na / sqrt((Ca+Mg)/2)
    res["SAR"] = na / np.sqrt((ca + mg) / 2)

    # 2. Na% = (Na+K)/(Ca+Mg+Na+K) × 100
    res["Na_pct"] = (na + k) / (ca + mg + na + k) * 100

    # 3. RSC = (CO3+HCO3) - (Ca+Mg)   （meq/L）
    res["RSC"] = (co3 + hco3) - (ca + mg)

    # 4. KR = Na / (Ca+Mg)
    res["KR"] = na / (ca + mg)

    # 5. PI = (Na + sqrt(HCO3)) / (Ca+Mg+Na) × 100
    res["PI"] = (na + np.sqrt(hco3)) / (ca + mg + na) * 100

    # 6. MH (镁危害) = Mg/(Ca+Mg) × 100
    res["MH"] = mg / (ca + mg) * 100

    # 7. SSP = Na/(Ca+Mg+Na) × 100
    res["SSP"] = na / (ca + mg + na) * 100

    # 8. SARadj（调整钠吸附比）= SAR × [1 + (8.4 − pHc)]
    with np.errstate(divide="ignore", invalid="ignore"):
        pk2_pkc = pd.Series(np.interp(na + ca + mg, _PK2PKC_X, _PK2PKC_Y),
                            index=d.index)
        p_ca = -np.log10(ca / 2000.0)
        p_alk = -np.log10((hco3 + co3 / 2) / 1000.0)
        phc = pk2_pkc + p_ca + p_alk
        res["pHc"] = phc
        res["SARadj"] = (res["SAR"] * (1 + (8.4 - phc))).clip(lower=0)

    # 9. PS（潜在盐度，Doneen 1964）= Cl + ½SO₄    （meq/L）
    res["PS"] = cl + so4 / 2

    # 10. TH（总硬度）= (Ca + Mg) × 50 → mg/L CaCO₃
    res["TH"] = (ca + mg) * 50

    # 11. RSBC（残余碳酸氢钠，Eaton 1950）= HCO₃ − Ca   （meq/L）
    res["RSBC"] = hco3 - ca

    # 12. SCAR（简化钠吸附比，Gupta 1986）= Na / √Ca
    res["SCAR"] = na / np.sqrt(ca)

    # ---- (B) 《水文地球化学》成因系数、氯碱指数与端元比值 ----
    def _ratio(a, b):
        with np.errstate(divide="ignore", invalid="ignore"):
            r = a / b
        return r.replace([np.inf, -np.inf], np.nan)

    # 1. 经典离子当量比值（meq/L 比，用于 §5.2 指纹图）
    res["Na_Cl"] = _ratio(na, cl)                       # 钠氯系数（变质系数 γNa/γCl）
    res["Mg_Ca"] = _ratio(mg, ca)                       # 镁钙比 γMg/γCa（>1 指示脱白云石化或富镁）
    res["Ca_Mg"] = _ratio(ca, mg)                       # 钙镁系数 γCa/γMg
    res["HCO3_Cl"] = _ratio(hco3, cl)                   # 重碳酸氯比
    res["Ca_SO4"] = _ratio(ca, so4)                     # 钙硫比 γCa/γSO4（=1 石膏溶解）
    res["脱硫酸系数"] = _ratio(so4 * 100.0, so4 + cl)    # γSO4×100/(γSO4+γCl)，越小还原脱硫酸越强
    res["盐化系数"] = _ratio(cl, hco3 + co3)             # γCl/(γHCO3+γCO3)，越大蒸发浓缩越强

    # 2. 氯碱指数（Schoeller 1965，§5.2.2）
    res["CAI_1"] = _ratio(cl - (na + k), cl)
    res["CAI_2"] = _ratio(cl - (na + k), so4 + hco3 + co3 + no3)
    res["阳离子交换方向"] = np.where(
        res["CAI_1"] < -0.05, "正向交换(水Ca/Mg换土Na)",
        np.where(res["CAI_1"] > 0.05, "反向交换(水Na换土Ca/Mg)", "近似平衡/岩盐溶解")
    )

    # 3. 阳离子交换 -1 斜率验证图与碳酸盐+石膏平衡图专用坐标（meq/L）
    res["CaMg_meq"] = ca + mg
    res["HCO3SO4_meq"] = hco3 + so4
    res["CaMg_minus_HCO3SO4"] = (ca + mg) - (hco3 + so4)
    res["NaK_minus_Cl"] = (na + k) - cl

    # 4. Gaillardet (1999) 端元混合双对数图专用摩尔比（mmol/L ÷ mmol/L，§5.2.3）
    ca_mol = ca / 2.0
    mg_mol = mg / 2.0
    na_mol = na
    hco3_mol = hco3
    res["Gaillardet_Ca_Na_mol"] = _ratio(ca_mol, na_mol)
    res["Gaillardet_HCO3_Na_mol"] = _ratio(hco3_mol, na_mol)
    res["Gaillardet_Mg_Na_mol"] = _ratio(mg_mol, na_mol)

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
# 四b、IWQI 灌溉水质综合指数（Meireles et al. 2010 默认权重 + PCA 本地化定权）
# --------------------------------------------------------------------------
_IWQI_W = {"EC": 0.211, "SAR": 0.189, "Na": 0.204, "Cl": 0.194, "HCO3": 0.202}


def _q_band(x, bands, upper_limit=None):
    """A13 式（3）分段线性赋分；末档按 Meireles 实测上限封闭。

    A13 表 2 的低端 0–35 档未给唯一内插端点。本项目显式约定
    0<=x<L 时 q=35*x/L，保留低端风险档，不宣称跨 L 全域光滑。
    upper_limit 应在两期共同参考样中确定并保存；独立调用时从 x 推导。
    """
    x = np.asarray(x, dtype=float)
    q = np.full(x.shape, np.nan)
    valid = np.isfinite(x) & (x >= 0)
    for x_lo, x_hi, q_hi, q_lo in bands:
        inside = valid & (x >= x_lo) & (x < x_hi)
        q = np.where(inside, q_hi - (x - x_lo) * (q_hi - q_lo) / (x_hi - x_lo), q)
    first_lo = bands[0][0]
    q = np.where(valid & (x < first_lo), 35.0 * x / first_lo, q)
    high_start = bands[-1][1]
    if upper_limit is None:
        finite = x[valid]
        upper_limit = max(float(finite.max()), high_start) if finite.size else high_start
    if not np.isfinite(upper_limit) or upper_limit < high_start:
        raise ValueError(f"IWQI末档上限应为有限值且不小于{high_start}: {upper_limit}")
    high = valid & (x >= high_start)
    if upper_limit == high_start:
        tail = np.where(x == high_start, 35.0, 0.0)
    else:
        tail = 35.0 * (upper_limit - x) / (upper_limit - high_start)
    q = np.where(high, np.clip(tail, 0.0, 35.0), q)
    return np.clip(q, 0.0, 100.0)


_Q_BANDS = {
    "EC":   [(200, 750, 100, 85), (750, 1500, 85, 60), (1500, 3000, 60, 35)],
    "SAR":  [(2, 3, 100, 85), (3, 6, 85, 60), (6, 12, 60, 35)],
    "Na":   [(2, 3, 100, 85), (3, 6, 85, 60), (6, 9, 60, 35)],
    "Cl":   [(1, 4, 100, 85), (4, 7, 85, 60), (7, 10, 60, 35)],
    "HCO3": [(1, 1.5, 100, 85), (1.5, 4.5, 85, 60), (4.5, 8.5, 60, 35)],
}


def compute_pca_weights(values_dict: dict[str, pd.Series]) -> pd.DataFrame:
    """计算 IWQI 五参数的四套权重对照表（Meireles 2010 默认权重 + PCA 本地权重 + 熵权法 EMW + CRITIC 权重）。

    1. PCA 本地权重（Lazaar et al. 2026）：W_i = |loading(i, PC1)| / Σ|loading(i, PC1)|
    2. 熵权法（Entropy Weight, EMW）：按极差归一化后求信息熵 e_j 与差异系数 d_j = 1 - e_j
    3. CRITIC 法（Diakoulaki et al. 1995）：C_j = σ_j × Σ(1 - |r_jk|)，兼顾对比强度与指标间冲突性
    """
    keys = ["EC", "SAR", "Na", "Cl", "HCO3"]
    rows = []
    if any(values_dict.get(k) is None for k in keys):
        for k in keys:
            rows.append({"参数": k, "PC1_载荷绝对值": np.nan, "PCA本地权重": _IWQI_W[k],
                         "熵权法_权重": _IWQI_W[k], "CRITIC_权重": _IWQI_W[k],
                         "Meireles默认权重": _IWQI_W[k], "权重说明": "缺EC，回退默认权重"})
        return pd.DataFrame(rows)

    mat_df = pd.DataFrame({k: pd.to_numeric(values_dict[k], errors="coerce") for k in keys}).dropna()
    if len(mat_df) < 5:
        for k in keys:
            rows.append({"参数": k, "PC1_载荷绝对值": np.nan, "PCA本地权重": _IWQI_W[k],
                         "熵权法_权重": _IWQI_W[k], "CRITIC_权重": _IWQI_W[k],
                         "Meireles默认权重": _IWQI_W[k], "权重说明": "有效样本<5，回退默认权重"})
        return pd.DataFrame(rows)

    # 1. PCA 第一主成分载荷权重
    std = mat_df.std(ddof=1).replace(0, 1.0)
    z = (mat_df - mat_df.mean()) / std
    corr = np.corrcoef(z.to_numpy(), rowvar=False)
    corr = np.nan_to_num(corr, nan=0.0)
    eigvals, eigvecs = np.linalg.eigh(corr)
    order = np.argsort(eigvals)[::-1]
    pc1_eigval = max(float(eigvals[order[0]]), 0.0)
    pc1_vec = eigvecs[:, order[0]]
    loadings = np.abs(pc1_vec * np.sqrt(pc1_eigval))
    var_pct = pc1_eigval / len(keys) * 100.0
    w_pca = loadings / loadings.sum() if loadings.sum() > 0 else np.array([_IWQI_W[k] for k in keys])

    # 2. 熵权法（EMW）与 3. CRITIC 法（基于 Min-Max 归一化矩阵 X_norm）
    xmin = mat_df.min()
    xmax = mat_df.max()
    span = (xmax - xmin).replace(0, 1.0)
    x_norm = (mat_df - xmin) / span
    p_mat = (x_norm + 1e-8).div((x_norm + 1e-8).sum(axis=0), axis=1)
    n_samples = len(mat_df)
    e_j = -1.0 / np.log(n_samples) * (p_mat * np.log(p_mat)).sum(axis=0).to_numpy()
    d_j = np.clip(1.0 - e_j, 1e-6, None)
    w_emw = d_j / d_j.sum()

    sigma_norm = x_norm.std(ddof=1).to_numpy()
    conflict = np.sum(1.0 - np.abs(corr), axis=1)
    c_j = sigma_norm * conflict
    w_critic = c_j / c_j.sum() if c_j.sum() > 0 else np.array([_IWQI_W[k] for k in keys])

    for k, ld, wp, we, wc in zip(keys, loadings, w_pca, w_emw, w_critic):
        rows.append({
            "参数": k,
            "PC1_载荷绝对值": round(float(ld), 4),
            "PCA本地权重": round(float(wp), 4),
            "熵权法_权重": round(float(we), 4),
            "CRITIC_权重": round(float(wc), 4),
            "Meireles默认权重": _IWQI_W[k],
            "权重差(PCA-默认)": round(float(wp - _IWQI_W[k]), 4),
            "PC1方差解释率_%": round(var_pct, 2),
        })
    return pd.DataFrame(rows)


def compute_iwqi(df_meq: pd.DataFrame, ec_uscm: pd.Series | None,
                 idx: pd.DataFrame, *, reference_mask: pd.Series | None = None,
                 upper_bounds: dict[str, float] | None = None) -> pd.DataFrame:
    """计算 A13 内插得分、原文默认基准与 A5 式 PC1 候选本区权重。

    输入应先完成质控、平行浓度合并；两期放同一表。reference_mask
    指定参与定权和末档上限拟合的有效地下水点位代表样。
    单期或未来数据复用评分时通过 upper_bounds 传入已保存的共同端点。
    """
    if upper_bounds is not None and set(upper_bounds) != set(_IWQI_W):
        raise ValueError("固定末档端点必须同时给出EC、SAR、Na、Cl、HCO3五项。")
    out = pd.DataFrame(index=df_meq.index)
    values = {"EC": pd.to_numeric(ec_uscm, errors="coerce") if ec_uscm is not None else None,
              "SAR": idx["SAR"], "Na": df_meq["Na_meq"],
              "Cl": df_meq["Cl_meq"], "HCO3": df_meq["HCO3_meq"]}

    ref = (pd.Series(True, index=df_meq.index) if reference_mask is None
           else pd.Series(reference_mask, index=df_meq.index).fillna(False).astype(bool))
    if not ref.any():
        raise ValueError("没有IWQI参考样：请指定两期合并的有效地下水点位代表样。")
    fit_values = {k: v.where(ref & np.isfinite(v) & v.ge(0)) if v is not None else None
                  for k, v in values.items()}
    pca_w_df = compute_pca_weights(fit_values)
    pca_w_map = dict(zip(pca_w_df["参数"], pca_w_df["PCA本地权重"]))
    # 对照表展示四位小数；归一化后合成，避免展示舍入使权重和偏离1。
    pca_total = sum(pca_w_map.values())
    pca_w_map = {k: v / pca_total for k, v in pca_w_map.items()}
    limit_rows = []

    iwqi_def = pd.Series(0.0, index=df_meq.index)
    iwqi_pca = pd.Series(0.0, index=df_meq.index)
    any_missing = pd.Series(False, index=df_meq.index)
    for name, series in values.items():
        high_start = _Q_BANDS[name][-1][1]
        finite_ref = (pd.to_numeric(series.where(ref & series.ge(0)), errors="coerce")
                      .replace([np.inf, -np.inf], np.nan).dropna()) if series is not None else pd.Series(dtype=float)
        observed_max = float(finite_ref.max()) if len(finite_ref) else np.nan
        limit = (upper_bounds[name] if upper_bounds is not None and name in upper_bounds
                 else max(observed_max, high_start) if np.isfinite(observed_max) else high_start)
        q = _q_band(series, _Q_BANDS[name], limit) if series is not None else np.nan
        q = pd.Series(q, index=df_meq.index)
        out[f"q_{name}"] = q
        out[f"{name}_超参考上限"] = series.gt(limit) if series is not None else False
        limit_rows.append({"参数": name, "低端首限L": _Q_BANDS[name][0][0],
                           "高端起点U": high_start, "实测参考最大值": observed_max,
                           "末档封闭上限M": limit, "参考行数": int(len(finite_ref)),
                           "端点来源": "外部固定" if upper_bounds is not None and name in upper_bounds else "参考样拟合",
                           "低端约定": "q=35*x/L（本项目约定）"})
        any_missing |= q.isna()
        iwqi_def = iwqi_def + q.fillna(0) * _IWQI_W[name]
        iwqi_pca = iwqi_pca + q.fillna(0) * pca_w_map[name]

    if ec_uscm is None:
        iwqi_def = pd.Series(np.nan, index=df_meq.index)
        iwqi_pca = pd.Series(np.nan, index=df_meq.index)
    iwqi_def[any_missing] = np.nan
    iwqi_pca[any_missing] = np.nan

    bins = [0, 40, 55, 70, 85, 100]
    labels = ["SR 严重限制", "HR 高限制", "MR 中度限制", "LR 低限制", "NR 无限制"]
    iwqi_def = iwqi_def.clip(0, 100)
    iwqi_pca = iwqi_pca.clip(0, 100)
    def grade_iwqi(scores):
        # 仅消除浮点运算在理论边界上的机器误差，不按展示小数位判级。
        grading = scores.copy()
        for boundary in bins:
            tolerance = 16 * np.spacing(max(float(boundary), 1.0))
            grading = grading.mask((grading - boundary).abs() <= tolerance, boundary)
        return pd.cut(grading, bins=bins, labels=labels, include_lowest=True)

    out["IWQI"] = iwqi_def
    out["IWQI_等级"] = grade_iwqi(iwqi_def)
    out["IWQI_PCA本地"] = iwqi_pca
    out["IWQI_PCA_等级"] = grade_iwqi(iwqi_pca)
    out.attrs["pca_weights"] = pca_w_df
    out.attrs["scoring_limits"] = pd.DataFrame(limit_rows)
    return out


# --------------------------------------------------------------------------
# 四c、饱和指数 SI（方解石 / 白云石 / 石膏 / 岩盐）与二氧化碳分压 lg(P_CO2)
# --------------------------------------------------------------------------
# Davies 活度系数（25℃，A=0.509）
# Ksp (25℃)：方解石 10^-8.48、白云石 10^-17.09、石膏 10^-4.58、岩盐(NaCl) 10^+1.58
# 碳酸平衡常数 (25℃)：lg K_CO2 = -1.47, lg K1 = -6.35, lg K2 = -10.33
_DAVIES_A = 0.509
_KSP = {"方解石": -8.48, "白云石": -17.09, "石膏": -4.58, "岩盐": 1.58}
_LG_K2_25C = -10.33
_LG_K1_KCO2_25C = -6.35 + (-1.47)  # -7.82


def _davies_gamma(z: float, ionic_strength):
    """Davies 方程：log γ = −A z² [ √I/(1+√I) − 0.3 I ]"""
    sq = np.sqrt(ionic_strength)
    return 10 ** (-_DAVIES_A * z * z * (sq / (1 + sq) - 0.3 * ionic_strength))


def saturation_indices(df_meq: pd.DataFrame,
                       ph_series: pd.Series | None = None) -> pd.DataFrame:
    """由 meq/L 浓度与 pH 计算四大矿物饱和指数（25℃）与二氧化碳分压 lg(P_CO2)。

    核心改进（《水文地球化学》碳酸二级电离平衡）：
    当样品 pH < 8.34、化验单实测 CO₃²⁻ = 0 时，不再将方解石/白云石 SI 置为 NaN，
    而是利用 a(CO₃²⁻) = K₂ · a(HCO₃⁻) / a(H⁺) = 10^(-10.33 + pH) · a(HCO₃⁻) 自动推算！
    """
    mol = {}
    for k in CATIONS + ANIONS:
        col = f"{k}_meq"
        if col in df_meq.columns and df_meq[col].notna().any():
            mol[k] = df_meq[col] / (1000.0 * CHARGE[k])
    is_ = 0.5 * sum(mol[i] * CHARGE[i] ** 2 for i in mol)

    g1 = _davies_gamma(1, is_)
    g2 = _davies_gamma(2, is_)

    a_ca = mol["Ca"] * g2
    a_mg = mol["Mg"] * g2
    a_na = mol["Na"] * g1
    a_cl = mol["Cl"] * g1
    a_so4 = mol["SO4"] * g2
    a_hco3 = mol["HCO3"] * g1
    a_co3_meas = mol["CO3"] * g2

    if ph_series is None and "pH" in df_meq.columns:
        ph_series = pd.to_numeric(df_meq["pH"], errors="coerce")

    if ph_series is not None:
        ph = pd.to_numeric(ph_series, errors="coerce")
        a_co3_eq = a_hco3 * (10.0 ** (_LG_K2_25C + ph))
        # 若实测 CO3 > 0 则优先用实测，若实测 CO3 == 0 则用碳酸平衡推算值
        a_co3 = np.where(a_co3_meas > 1e-9, a_co3_meas, a_co3_eq)
        log_pco2 = np.log10(np.where(a_hco3 > 0, a_hco3, np.nan)) - ph - _LG_K1_KCO2_25C
    else:
        a_co3 = np.where(a_co3_meas > 0, a_co3_meas, np.nan)
        log_pco2 = pd.Series(np.nan, index=df_meq.index)

    iap_calcite = a_ca * a_co3
    iap_dolo = iap_calcite * a_mg * a_co3
    iap_gypsum = a_ca * a_so4
    iap_halite = a_na * a_cl

    out = pd.DataFrame(index=df_meq.index)
    with np.errstate(divide="ignore", invalid="ignore"):
        out["SI_方解石"] = np.log10(iap_calcite) - _KSP["方解石"]
        out["SI_白云石"] = np.log10(iap_dolo) - _KSP["白云石"]
        out["SI_石膏"] = np.log10(iap_gypsum) - _KSP["石膏"]
        out["SI_岩盐"] = np.log10(iap_halite) - _KSP["岩盐"]
    for c in ("SI_方解石", "SI_白云石", "SI_石膏", "SI_岩盐"):
        out[c] = out[c].replace([np.inf, -np.inf], np.nan)

    def _judge(si):
        return pd.cut(si, bins=[-np.inf, -0.3, 0.3, np.inf],
                      labels=["欠饱和(溶解)", "近似平衡", "过饱和(沉淀)"])

    for c in ("SI_方解石", "SI_白云石", "SI_石膏", "SI_岩盐"):
        out[f"{c}_判定"] = _judge(out[c])
    out["离子强度_I"] = is_
    out["活度系数_γ1(一价)"] = np.round(g1, 4)
    out["活度系数_γ2(二价)"] = np.round(g2, 4)
    out["log_PCO2_atm"] = np.round(log_pco2, 3)

    # 脱白云石化作用（Dedolomitization）自动判据（§5.0）：
    # 石膏欠饱和溶解提供 Ca²⁺，驱动方解石过饱和沉淀、白云石溶解，使 Mg/Ca 升高
    mg_ca = (mol["Mg"] / mol["Ca"]).replace([np.inf, -np.inf], np.nan)
    dedolo = ((out["SI_方解石"] > -0.1) & (out["SI_石膏"] < 0.0) & (mg_ca > 0.8))
    out["脱白云石化_判据"] = np.where(dedolo, "典型脱白云石化(方解石沉淀+高Mg/Ca)", "未见明显脱白云石化")
    return out


# --------------------------------------------------------------------------
# 四d、多指标一致性/冲突诊断 与 地下水临界埋深（d_c）次生盐渍化风险识别
# --------------------------------------------------------------------------
def diagnose_consistency(idx: pd.DataFrame, grade: pd.DataFrame,
                         ec_uscm: pd.Series | None,
                         df_raw: pd.DataFrame) -> pd.DataFrame:
    """按知识前提 §6.3 与 §7.8 规则，逐样品输出多指标冲突消解结论、临界埋深预警与治理建议。"""
    diag = pd.DataFrame(index=idx.index)

    # 1. 提取各维度核心判别结果
    ec_val = pd.to_numeric(ec_uscm, errors="coerce") if ec_uscm is not None else pd.Series(np.nan, index=idx.index)
    sar_val = idx["SAR"]
    na_pct_val = idx["Na_pct"]
    rsc_val = idx["RSC"]
    pi_val = idx["PI"]
    mh_val = idx["MH"]

    hazards = []
    conflicts = []
    actions = []

    for i in idx.index:
        h_list = []
        c_list = []
        a_list = []

        e = float(ec_val.loc[i]) if pd.notna(ec_val.loc[i]) else np.nan
        s = float(sar_val.loc[i]) if pd.notna(sar_val.loc[i]) else 0.0
        npct = float(na_pct_val.loc[i]) if pd.notna(na_pct_val.loc[i]) else 0.0
        r = float(rsc_val.loc[i]) if pd.notna(rsc_val.loc[i]) else 0.0
        pi = float(pi_val.loc[i]) if pd.notna(pi_val.loc[i]) else 50.0
        mh = float(mh_val.loc[i]) if pd.notna(mh_val.loc[i]) else 0.0

        # 危害识别
        if pd.notna(e) and e >= 2250:
            h_list.append("极高盐害(C4)")
            a_list.append("咸淡混灌+大定额淋洗排盐")
        elif pd.notna(e) and e >= 750:
            h_list.append("高盐害(C3)")
            a_list.append("需保证农田排水畅通")
        elif pd.notna(e) and e < 200:
            h_list.append("极低电解质入渗结皮风险(EC<200)")

        if s >= 18:
            h_list.append("高钠害(S3/S4)")
            a_list.append("施用石膏(CaSO4)置换吸附钠")
        elif s >= 10:
            h_list.append("中钠害(S2)")
            a_list.append("配施石膏或有机肥保团粒")

        if r >= 2.5:
            h_list.append("重度碱害(RSC≥2.5)")
            a_list.append("严禁直接漫灌，须施石膏/改良剂降碱")
        elif r >= 1.25:
            h_list.append("边缘碱害(RSC 1.25~2.5)")

        if mh >= 50:
            h_list.append("镁害(MH≥50%)")

        # 指标冲突识别（§6.3 核心增量点）
        if npct >= 60 and s < 10:
            c_list.append("Wilcox(Na%≥60%可疑/不宜)与USSL(SAR<10低钠)冲突：因Ca+Mg绝对浓度低放大Na%，以SAR为准")
        if pi > 100.0:
            c_list.append(f"Doneen(PI={pi:.1f}%>100%)伪适宜预警：实为极端高钠低钙水，须结合SAR/KR联判")
        if s < 10 and float(idx["SARadj"].loc[i]) >= 10:
            c_list.append("SAR(S1)与SARadj(≥10)冲突：高HCO3促CaCO3沉淀放大钠害，以SARadj为准")

        if not h_list:
            hazards.append("无明显水质危害(适宜)")
        else:
            hazards.append(" + ".join(h_list))

        if not c_list:
            conflicts.append("多指标方向一致")
        else:
            conflicts.append("；".join(c_list))

        if not a_list:
            actions.append("常规灌溉管理即可")
        else:
            actions.append("；".join(dict.fromkeys(a_list)))

    diag["主导危害诊断"] = hazards
    diag["多指标一致性与冲突诊断"] = conflicts

    # 2. 地下水埋深 vs 临界埋深 d_c 次生盐渍化脆弱性识别（§7.6.4、§7.8.3）
    depth_col = next((c for c in ("水位埋深", "水位埋深_m", "埋深", "埋深_m") if c in df_raw.columns), None)
    tex_col = next((c for c in ("包气带或表层土壤质地", "土壤质地", "岩性") if c in df_raw.columns), None)

    if depth_col is not None:
        depths = pd.to_numeric(df_raw[depth_col], errors="coerce")
        depth_warn = []
        for idx_i, d_val in enumerate(depths):
            if pd.isna(d_val):
                depth_warn.append("未提供埋深")
                continue
            tex = str(df_raw[tex_col].iloc[idx_i]) if tex_col is not None else ""
            # 按岩性设定临界埋深 d_c：砂砾 1.0m，黏土 2.5m，粉土/亚粘土（细土平原默认） 2.8m
            if "砂" in tex or "砾" in tex:
                dc = 1.0
            elif "粉" in tex or "亚粘" in tex or "壤" in tex:
                dc = 2.8
            else:
                dc = 2.5
            if d_val < dc:
                depth_warn.append(f"🔴 次生盐渍化高危(埋深{d_val}m < 临界{dc}m，强烈毛细返盐)")
                if "控水位" not in actions[idx_i]:
                    actions[idx_i] += f"；🔴 疏通排碱渠将潜水位降至>{dc}m"
            elif d_val < dc + 0.5:
                depth_warn.append(f"🟠 临界预警(埋深{d_val}m ≈ 临界{dc}m，防漫灌抬水位)")
            else:
                depth_warn.append(f"🟢 埋深安全({d_val}m > 临界{dc}m)")
        diag["潜水埋深与次生盐渍化风险"] = depth_warn

    diag["分区管理建议"] = actions
    return diag


# --------------------------------------------------------------------------
# 四e、农艺耐盐减产与淋洗需水量（FAO-29 / Maas-Hoffman）、特定离子毒害、
#      膜下滴灌滴头化学结垢堵塞风险（LSI + Bucks-Nakayama）与 Q/R 型多元统计
# --------------------------------------------------------------------------
# 伊犁河谷 5 类主栽作物耐盐参数 (Maas & Hoffman 1977; FAO-29 Ayers & Westcot 1985):
# (名称, 阈值 a [dS/m], 减产斜率 b [%/dS/m], 保90%产量目标 ECe_90 [dS/m])
_ILI_CROPS = [
    ("林果葡萄", 1.5, 10.0, 2.5),
    ("春玉米",   1.7, 12.0, 2.5),
    ("紫花苜蓿", 2.0,  7.3, 3.4),
    ("冬春小麦", 6.0,  7.1, 7.4),
    ("甜菜棉花", 7.0,  5.9, 8.7),
]


def _ward_hca_3clusters(x_mat: np.ndarray, ec_ref: np.ndarray) -> list[str]:
    """纯 NumPy 实现 Ward 最小方差层次聚类（Q 型聚类），将样品客观聚为 3 簇并按平均 EC 由低到高命名。"""
    n = x_mat.shape[0]
    if n < 3:
        return ["Cluster I (低矿化补给组)"] * n
    # Z-score 标准化
    mu = np.nanmean(x_mat, axis=0)
    sd = np.nanstd(x_mat, axis=0, ddof=1)
    sd = np.where((sd == 0) | np.isnan(sd), 1.0, sd)
    z = np.nan_to_num((x_mat - mu) / sd, nan=0.0)

    clusters = [[i] for i in range(n)]
    centroids = [z[i].copy() for i in range(n)]
    while len(clusters) > 3:
        best_cost = np.inf
        best_pair = (0, 1)
        m = len(clusters)
        for i in range(m):
            ni = len(clusters[i])
            ci = centroids[i]
            for j in range(i + 1, m):
                nj = len(clusters[j])
                diff = ci - centroids[j]
                cost = (ni * nj) / (ni + nj) * float(np.dot(diff, diff))
                if cost < best_cost:
                    best_cost = cost
                    best_pair = (i, j)
        i, j = best_pair
        new_c = clusters[i] + clusters[j]
        new_cent = (len(clusters[i]) * centroids[i] + len(clusters[j]) * centroids[j]) / len(new_c)
        clusters[i] = new_c
        centroids[i] = new_cent
        del clusters[j]
        del centroids[j]

    # 按各簇平均 EC 从小到大排序命名为 Cluster I / II / III
    mean_ecs = [float(np.nanmean(ec_ref[c])) if len(c) else 0.0 for c in clusters]
    order = np.argsort(mean_ecs)
    names = [
        "Cluster I (低矿化补给溶滤型)",
        "Cluster II (中矿化径流过渡型)",
        "Cluster III (高矿化排泄浓缩型)",
    ]
    labels = [""] * n
    for rank, c_idx in enumerate(order):
        for sample_i in clusters[c_idx]:
            labels[sample_i] = names[min(rank, 2)]
    return labels


def _varimax_rotation(loadings: np.ndarray, max_iter: int = 100, tol: float = 1e-6) -> np.ndarray:
    """Kaiser (1958) 最大方差正交旋转（Varimax），使每个公因子载荷向 0 或 ±1 两极分化，物理意义更清晰。"""
    p, k = loadings.shape
    if k <= 1:
        return loadings
    # 共同度归一化（Kaiser normalization）
    h = np.sqrt(np.sum(loadings ** 2, axis=1, keepdims=True))
    h = np.where(h == 0, 1.0, h)
    A = loadings / h
    R = np.eye(k)
    d_old = 0.0
    for _ in range(max_iter):
        B = A @ R
        u, s, vt = np.linalg.svd(
            A.T @ (B ** 3 - (B @ np.diag(np.sum(B ** 2, axis=0))) / p)
        )
        R = u @ vt
        d = float(np.sum(s))
        if abs(d - d_old) < tol:
            break
        d_old = d
    rot = (A @ R) * h
    # 调整列符号使每列最大载荷为正
    for j in range(k):
        if np.sum(rot[:, j] ** 3) < 0:
            rot[:, j] = -rot[:, j]
    return rot


def multivariate_factor_table(df_meq: pd.DataFrame, ec_uscm: pd.Series | None) -> pd.DataFrame:
    """R 型因子分析（PCA 提取主因子 + Kaiser Varimax 正交旋转），输出水文地球化学公因子载荷矩阵。"""
    cols_map = {
        "EC": pd.to_numeric(ec_uscm, errors="coerce") if ec_uscm is not None else df_meq["Na_meq"] * 100,
        "Ca2+": df_meq["Ca_meq"],
        "Mg2+": df_meq["Mg_meq"],
        "Na+": df_meq["Na_meq"],
        "K+": df_meq["K_meq"],
        "HCO3-": df_meq["HCO3_meq"],
        "SO42-": df_meq["SO4_meq"],
        "Cl-": df_meq["Cl_meq"],
    }
    if "NO3_meq" in df_meq.columns and df_meq["NO3_meq"].notna().any():
        cols_map["NO3-"] = df_meq["NO3_meq"]

    mat = pd.DataFrame(cols_map).dropna()
    if len(mat) < 5:
        return pd.DataFrame()

    std = mat.std(ddof=1).replace(0, 1.0)
    z = (mat - mat.mean()) / std
    corr = np.nan_to_num(np.corrcoef(z.to_numpy(), rowvar=False), nan=0.0)
    eigvals, eigvecs = np.linalg.eigh(corr)
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0.0)
    eigvecs = eigvecs[:, order]

    n_factors = min(3, len(cols_map))
    raw_loadings = eigvecs[:, :n_factors] * np.sqrt(eigvals[:n_factors])
    rot_loadings = _varimax_rotation(raw_loadings)
    comm = np.sum(rot_loadings ** 2, axis=1)
    rot_ss = np.sum(rot_loadings ** 2, axis=0)
    rot_var_pct = rot_ss / len(cols_map) * 100.0
    rot_cum_pct = np.cumsum(rot_var_pct)

    rows = []
    var_names = list(cols_map.keys())
    for i, vname in enumerate(var_names):
        dom_f = int(np.argmax(np.abs(rot_loadings[i, :]))) + 1
        rows.append({
            "水化学变量": vname,
            "VF1_旋转载荷(蒸发与盐岩溶滤因子)": round(float(rot_loadings[i, 0]), 4),
            "VF2_旋转载荷(碳酸盐风化与溶滤因子)": round(float(rot_loadings[i, 1]), 4) if n_factors >= 2 else np.nan,
            "VF3_旋转载荷(农业施肥与人类活动因子)": round(float(rot_loadings[i, 2]), 4) if n_factors >= 3 else np.nan,
            "共同度_Communality": round(float(comm[i]), 4),
            "主导归属公因子": f"VF{dom_f} (|载荷|={abs(rot_loadings[i, dom_f-1]):.2f})",
        })
    # 追加特征值与方差贡献率汇总行
    rows.append({
        "水化学变量": "【旋转后特征根 SS Loadings】",
        "VF1_旋转载荷(蒸发与盐岩溶滤因子)": round(float(rot_ss[0]), 3),
        "VF2_旋转载荷(碳酸盐风化与溶滤因子)": round(float(rot_ss[1]), 3) if n_factors >= 2 else np.nan,
        "VF3_旋转载荷(农业施肥与人类活动因子)": round(float(rot_ss[2]), 3) if n_factors >= 3 else np.nan,
        "共同度_Communality": round(float(np.sum(rot_ss)), 3),
        "主导归属公因子": "—",
    })
    rows.append({
        "水化学变量": "【旋转后方差解释率 (%)】",
        "VF1_旋转载荷(蒸发与盐岩溶滤因子)": round(float(rot_var_pct[0]), 2),
        "VF2_旋转载荷(碳酸盐风化与溶滤因子)": round(float(rot_var_pct[1]), 2) if n_factors >= 2 else np.nan,
        "VF3_旋转载荷(农业施肥与人类活动因子)": round(float(rot_var_pct[2]), 2) if n_factors >= 3 else np.nan,
        "共同度_Communality": round(float(rot_cum_pct[-1]), 2),
        "主导归属公因子": f"累计解释率 {rot_cum_pct[-1]:.2f}%",
    })
    return pd.DataFrame(rows)


def agronomic_and_clogging(df_meq: pd.DataFrame, ec_uscm: pd.Series | None,
                           df_raw: pd.DataFrame) -> pd.DataFrame:
    """计算 FAO-29 特定离子毒害、硝态氮带入氮量、伊犁河谷 5 类作物相对产量 Yr 与淋洗需水系数 LR、
    膜下滴灌滴头化学结垢风险（LSI + Bucks-Nakayama）以及 Q 型层次聚类分组。
    """
    out = pd.DataFrame(index=df_meq.index)

    ec_u = (pd.to_numeric(ec_uscm, errors="coerce")
            if ec_uscm is not None else df_meq["Na_meq"] * 100.0)
    ec_w_dsm = ec_u / 1000.0                           # ECw (dS/m)
    ece_est = 1.5 * ec_w_dsm                           # 常规淋洗分数(LF≈15~20%)下根区 ECe 估算值 (dS/m)
    out["ECw_dSm"] = np.round(ec_w_dsm, 3)
    out["根区预测ECe_dSm(1.5ECw)"] = np.round(ece_est, 3)

    # 1. FAO-29 特定离子毒害（Cl⁻、Na⁺）与硝态氮（NO₃⁻-N）营养折算
    cl_meq = df_meq["Cl_meq"]
    na_meq = df_meq["Na_meq"]
    out["Cl_根系毒害(FAO29)"] = pd.cut(
        cl_meq, bins=[-np.inf, 4.0, 10.0, np.inf],
        labels=["无限制(<4meq/L)", "轻中度(4~10,忌敏感果树)", "严重毒害(≥10meq/L)"], right=False
    )
    out["Cl_喷灌叶面毒害"] = np.where(cl_meq < 3.0, "安全(<3meq/L)", "叶面灼伤风险(≥3meq/L)")
    out["Na_喷灌叶面毒害"] = np.where(na_meq < 3.0, "安全(<3meq/L)", "叶面灼伤风险(≥3meq/L)")

    if "NO3_mgL" in df_meq.columns:
        no3_mg = pd.to_numeric(df_meq["NO3_mgL"], errors="coerce").fillna(0.0)
        no3_n = no3_mg * (14.0067 / 62.0049)
        out["NO3_N_mgL(即kgN_千方水)"] = np.round(no3_n, 2)
        out["NO3_N_限制等级(FAO29)"] = pd.cut(
            no3_n, bins=[-np.inf, 5.0, 30.0, np.inf],
            labels=["无限制(<5mg/L)", "轻中度(5~30,控氮肥防徒长)", "严重限制(≥30mg/L)"], right=False
        )

    # 2. 伊犁河谷 5 类主栽作物相对产量 Yr (%) 与保 90% 产量淋洗需水系数 LR (Rhoades 1974 / FAO-29)
    for cname, a_th, b_slp, ece_90 in _ILI_CROPS:
        yr = np.clip(100.0 - b_slp * np.maximum(0.0, ece_est - a_th), 0.0, 100.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            denom = 5.0 * ece_90 - ec_w_dsm
            lr_90 = np.where(denom > 0, ec_w_dsm / denom, 1.0)
            lr_90 = np.clip(lr_90, 0.0, 1.0)
        out[f"相对产量Yr_{cname}_%"] = np.round(yr, 1)
        out[f"淋洗系数LR_{cname}(保90%产)"] = np.round(lr_90, 3)

    # 3. 膜下滴灌系统滴头化学结垢堵塞风险（Langelier 饱和指数 LSI + Bucks & Nakayama 1979）
    ph = (pd.to_numeric(df_raw["pH"], errors="coerce").fillna(7.6)
          if "pH" in df_raw.columns else pd.Series(7.6, index=df_meq.index))
    temp_c = (pd.to_numeric(df_raw["水温"], errors="coerce").fillna(15.0)
              if "水温" in df_raw.columns else pd.Series(15.0, index=df_meq.index))
    tds_val = (pd.to_numeric(df_meq["TDS_mgL"], errors="coerce")
               if "TDS_mgL" in df_meq.columns else ec_u * 0.64).clip(lower=10.0)
    ca_caco3 = (df_meq["Ca_meq"] * 50.04).clip(lower=1.0)
    alk_caco3 = ((df_meq["HCO3_meq"] + df_meq["CO3_meq"]) * 50.04).clip(lower=1.0)

    a_term = (np.log10(tds_val) - 1.0) / 10.0
    b_term = -13.12 * np.log10(temp_c + 273.15) + 34.55
    c_term = np.log10(ca_caco3) - 0.4
    d_term = np.log10(alk_caco3)
    phs = (9.3 + a_term + b_term) - (c_term + d_term)
    lsi = ph - phs
    out["pHs_碳酸钙平衡pH"] = np.round(phs, 2)
    out["LSI_朗格利尔结垢指数"] = np.round(lsi, 2)
    out["膜下滴灌滴头堵塞风险"] = pd.cut(
        lsi, bins=[-np.inf, 0.0, 0.5, 1.0, np.inf],
        labels=["无结垢风险(LSI<0)", "轻度结垢风险(0~0.5)",
                "中度结垢(0.5~1.0,需定期酸洗)", "严重化学堵塞(LSI≥1.0,须加酸调pH)"],
        right=False,
    )

    # 4. Q 型层次聚类（Ward 法）客观水化学分组
    feat_cols = ["Ca_meq", "Mg_meq", "Na_meq", "K_meq", "HCO3_meq", "SO4_meq", "Cl_meq"]
    x_mat = np.column_stack([ec_u.to_numpy()] + [df_meq[c].to_numpy() for c in feat_cols])
    out["HCA_Q型层次聚类分组"] = _ward_hca_3clusters(x_mat, ec_u.to_numpy())
    return out


# --------------------------------------------------------------------------
# 五、一步到位：从原始 mg/L 表算出全部结果
# --------------------------------------------------------------------------
def run_all(df_raw: pd.DataFrame, ec_col: str | None = "EC_uScm",
            id_col: str | None = None, *, iwqi_reference_mask: pd.Series | None = None,
            iwqi_upper_bounds: dict[str, float] | None = None) -> dict[str, pd.DataFrame]:
    """输入原始表（离子浓度 mg/L），返回全部计算结果字典。"""
    df_norm = normalize_input_columns(df_raw)
    df_meq = to_meq(df_norm)
    wtypes = water_types(df_meq)
    bal = ion_balance(df_meq)
    idx = compute_indices(df_meq)

    ec = None
    ec_source = "无"
    if ec_col and ec_col in df_norm.columns and df_norm[ec_col].notna().any():
        ec = pd.to_numeric(df_norm[ec_col], errors="coerce")
        ec_source = "实测"
    elif "TDS_mgL" in df_norm.columns and df_norm["TDS_mgL"].notna().any():
        ec = pd.to_numeric(df_norm["TDS_mgL"], errors="coerce") / 0.64
        ec_source = "由TDS估算(TDS/0.64)"

    grade = classify(idx, ec)
    score = risk_score(grade)

    reference = iwqi_reference_mask
    if (reference is None and "IWQI参考样" in df_norm.columns
            and df_norm["IWQI参考样"].fillna("").astype(str).str.strip().ne("").any()):
        reference = df_norm["IWQI参考样"].astype(str).str.strip().str.lower().isin(
            ["1", "1.0", "true", "是", "yes"])
    if (reference is None and "水体类型" in df_norm.columns
            and df_norm["水体类型"].fillna("").astype(str).str.strip().ne("").any()):
        reference = df_norm["水体类型"].astype(str).str.contains("地下水|潜水|承压|混合井", regex=True)
    if reference is None and "编号" in df_norm.columns:
        gw = df_norm["编号"].astype(str).str.contains(r"(?:^|-)GW-", case=False, regex=True)
        if gw.any():
            reference = gw
    iwqi = compute_iwqi(df_meq, ec, idx, reference_mask=reference, upper_bounds=iwqi_upper_bounds)
    pca_weights = iwqi.attrs.get("pca_weights", pd.DataFrame())
    iwqi_limits = iwqi.attrs.get("scoring_limits", pd.DataFrame())
    sat = saturation_indices(df_meq)
    diag = diagnose_consistency(idx, grade, ec, df_norm)
    agro = agronomic_and_clogging(df_meq, ec, df_norm)
    fa_tab = multivariate_factor_table(df_meq, ec)

    bal_cols = [c for c in ["阳离子合计_meq", "阴离子合计_meq", "IBE_pct", "IBE_判定",
                            "TDI_八大离子总和_mgL", "TDS_理论干残渣_mgL", "矿化度_分级"]
                if c in bal.columns]

    summary = pd.concat([wtypes, idx, grade, iwqi, sat, bal[bal_cols], agro, diag], axis=1)
    summary["风险分"] = score
    summary["EC_uScm_用于分级"] = ec if ec is not None else np.nan
    summary["EC来源"] = ec_source

    meq_and_pct_cols = [c for c in df_meq.columns if c.endswith("_meq") or c.endswith("_meq_pct")]
    full = pd.concat([df_norm.reset_index(drop=True),
                      df_meq[meq_and_pct_cols].reset_index(drop=True),
                      summary.reset_index(drop=True)], axis=1)
    # 去除可能因 concat 产生的同名重复列（保留第一次出现）
    full = full.loc[:, ~full.columns.duplicated()]

    return {
        "full": full,
        "balance": bal,
        "indices": idx,
        "grades": grade,
        "summary": summary,
        "iwqi": iwqi,
        "saturation": sat,
        "pca_weights": pca_weights,
        "iwqi_limits": iwqi_limits,
        "diagnosis": diag,
        "agronomic": agro,
        "factor_table": fa_tab,
    }
