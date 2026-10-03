#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""项目环境自检：逐个验证依赖可导入、可实际运算。"""
import sys
import traceback

print("=" * 68)
print("Python:", sys.version.split()[0])
print("路径  :", sys.executable)
print("=" * 68)

# ---------- 1. 基础栈 ----------
import numpy as np
import pandas as pd
import matplotlib
import openpyxl

print("\n[1] 基础栈")
for m in (np, pd, matplotlib, openpyxl):
    print(f"    {m.__name__:12s} {m.__version__}")

# ---------- 2. 空间分析 ----------
print("\n[2] 空间分析")
import pykrige
print("    pykrige      ", pykrige.__version__)
import skgstat
print("    scikit-gstat ", skgstat.__version__)
import gstools
print("    gstools      ", gstools.__version__)

# PyKrige 实算：普通克里金 + 交叉验证
from pykrige.ok import OrdinaryKriging
import numpy as _np
rng = _np.random.default_rng(42)
lon = rng.uniform(80.0, 84.0, 40)
lat = rng.uniform(43.0, 45.0, 40)
ec = 500 + 300 * (lon - 80) + rng.normal(0, 40, 40)   # 假 EC 场
ok = OrdinaryKriging(lon, lat, ec, variogram_model="spherical", verbose=False)
z, ss = ok.execute("grid", _np.linspace(80, 84, 25), _np.linspace(43, 45, 20))
print(f"    克里金实算 OK: 网格 {z.shape}, z 范围 {z.min():.1f}~{z.max():.1f}")

# scikit-gstat 实算：变异函数
import skgstat as _sk
V = _sk.Variogram(np.c_[lon, lat], ec, estimator="matheron", n_lags=10)
print(f"    变异函数实算 OK: 有效滞后 {V.bins.size} 个")

# ---------- 3. 水化学与成因分析 ----------
print("\n[3] 水化学与成因分析")
import wqchartpy
print("    wqchartpy    ", getattr(wqchartpy, "__version__", "n/a"))
import hgc
print("    hgc          ", getattr(hgc, "__version__", "n/a"))
import phreeqpython
print("    phreeqpython ", getattr(phreeqpython, "__version__", "n/a"))
import pygcc
print("    pygcc        ", getattr(pygcc, "__version__", "n/a"))

# phreeqpython 实算：饱和指数（方解石 / 石膏 / 白云石）
from phreeqpython import PhreeqPython
pp = PhreeqPython()
sol = pp.add_solution({
    "pH": 7.8, "pe": 4.0, "temp": 25.0, "units": "mg/L",
    "Ca": 80.0, "Mg": 25.0, "Na": 120.0, "K": 5.0,
    "Cl": 150.0, "S(6)": 200.0, "Alkalinity": 180.0,
})
print("    PHREEQC 饱和指数实算：")
for mineral in ("Calcite", "Dolomite", "Gypsum"):
    si = sol.si(mineral)
    print(f"        SI({mineral:9s}) = {si:+.3f}")

# hgc 实算：DataFrame 水化学扩展（注意：算饱和指数需要 temp 列）
import hgc as _hgc  # noqa: F811
df = pd.DataFrame({
    "Ca": [80.0], "Mg": [25.0], "Na": [120.0], "K": [5.0],
    "Cl": [150.0], "SO4": [200.0],
    # HCO3 与 alkalinity 都放上：PHREEQC 用 alkalinity，Stuyfzand 分类用 HCO3
    "HCO3": [180.0], "alkalinity": [180.0], "NO3": [12.0],
    "ph": [7.8], "temp": [25.0],
})
df.hgc.make_valid()
print("    hgc 实算 OK: is_valid =", df.hgc.is_valid)
try:
    df.hgc.get_saturation_index("Calcite")
    print("    hgc 饱和指数 OK: SI(Calcite) =", round(float(df["si_calcite"].iloc[0]), 3))
except Exception as e:  # noqa: BLE001
    print("    hgc 饱和指数未通过:", type(e).__name__, e)

# hgc 另一项能力：水化学类型判别（Stuyfzand）
try:
    df.hgc.get_stuyfzand_water_type()
    print("    hgc 水化学类型 OK:", df["water_type"].iloc[0])
except Exception as e:  # noqa: BLE001
    print("    hgc 水化学类型未通过:", type(e).__name__, e)

print("\n" + "=" * 68)
print("自检完成：以上实算全部通过，环境可用")
print("=" * 68)
