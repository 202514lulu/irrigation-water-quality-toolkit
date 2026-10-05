# 灌溉水质分析工具包

伊犁河流域地下水灌溉适宜性评价 —— **从水化学原始数据到判别图**的一条龙脚本。

目标：**数据一到手，半小时内出第一版结果和成套图件**，不用现学 pandas。

---

## 一、三步上手（在 WSL 的 Ubuntu 里）

```bash
cd ~/development/ili_groundwater

bash setup.sh                  # ① 建 venv、装 pandas/matplotlib/openpyxl、装中文字体

source .venv/bin/activate      # ② 激活环境（每开一个新终端都要做一次）
python make_template.py        #    生成《灌溉水质数据需求表.xlsx》→ 发给导师要数据
python compute_iqi.py --demo   # ③ 用模拟数据先跑一遍，看看图长什么样
```

拿到真实数据后：

```bash
mkdir -p data
# 把填好的表存成 data/xxx.xlsx
python compute_iqi.py
ls out/                        # 结果全在这里
```

> `setup.sh` 内部虽然会 `source`，但脚本结束后当前终端并不会保持激活状态，
> 所以**② 这一步不能省**。以后每次新开终端先进项目目录再 `source .venv/bin/activate`。

> **为什么要先跑 `--demo`**：先确认"代码能跑通、图能出、中文不乱码"，
> 这样等真数据来了，出问题只可能是数据的问题，不会两头排查。

---

## 二、目录结构

```
ili_groundwater/
├── setup.sh                  环境准备（只需跑一次）
├── requirements.txt          依赖清单（含 WSL 实测备注）
├── verify_env.py             环境自检：逐包导入 + 实算验证
├── make_template.py          生成数据需求表 → 发给数据提供方
├── iqi_core.py               计算核心：单位换算 / 离子平衡 / 12 项指标 / IWQI / 饱和指数 / 分级
├── compute_iqi.py            主流程：读表 → 算 → 写 Excel → 出图
├── plot_origin.py            成因图：Piper / Gibbs / Durov / Stiff / Schoeller（需 wqchartpy）
├── 灌溉水质数据需求表.xlsx     直接发给导师的那张表
├── data/                     ← 把真实数据放这里（xlsx 或 csv 都行）
└── out/                      ← 结果输出
    ├── 01_指标计算结果.xlsx
    ├── 02_离子平衡校核.xlsx
    ├── 03_判别图.png          USSL / Wilcox / Doneen 三联图
    ├── 04_风险热图.png        样品 × 指标的适宜性矩阵
    └── 05_成因图/             plot_origin.py 产出（Piper 等 5 种）
```

---

## 三、从 Windows 里怎么打开这个目录

WSL 里的路径在资源管理器/编辑器里可以直接访问：

```
\\wsl.localhost\Ubuntu\home\lulu\development\ili_groundwater
```

- **Trae / VSCode**：用 WSL 远程连接打开这个目录（推荐，解释器选 `.venv/bin/python`）
- **资源管理器**：地址栏直接粘上面那串 UNC 路径
- 注意：不要把项目放在 `/mnt/c/...`（Windows 盘）下跑 Python——跨文件系统读写会明显变慢

---

## 四、数据怎么准备

打开 `灌溉水质数据需求表.xlsx`，有 3 个工作表：

| 工作表 | 用途 |
|---|---|
| 数据表(照着填) | 正式填数据的地方，表头已按推荐顺序排好，附 2 行示例 |
| 字段说明 | 每一列的**单位**、必要性、以及"为什么要这一列" |
| 填表须知 | 单位、空值、EC 温度、为什么点位数这么重要 |

**列名规则（重要）**：离子浓度列必须是 `<离子>_mgL` 的形式，例如

```
编号  经度  纬度  采样日期  含水层类型  pH  EC_uScm  TDS_mgL
K_mgL  Na_mgL  Ca_mgL  Mg_mgL  CO3_mgL  HCO3_mgL  Cl_mgL  SO4_mgL  NO3_mgL
```

单位一律 **mg/L**，不要自己换算成 meq/L（脚本统一换算，避免口径不一致）。
「未检出」填 `0`，不要写 `ND`、不要留空。

---

## 五、输出说明

**`01_指标计算结果.xlsx`** — 三个工作表
- `指标结果`：原始数据 + 换算后的 meq/L + 离子平衡 + 12 项指标 + 各指标等级 + IWQI + 饱和指数 + 风险分
- `离子平衡校核`：阴/阳离子当量合计与 IBE
- `指标与分级`：只保留指标与等级（含 IWQI 五档），便于直接做表

**`02_离子平衡校核.xlsx`** — 全部样品 + 超限样品清单（附条件格式的判定列）

**`03_判别图.png`** — 三联图
- (a) USSL 图：EC ~ SAR，C1–C4 盐分危害 × S1–S4 钠害
- (b) Wilcox 图：EC ~ Na%，五级分区
- (c) Doneen 图：总离子浓度 ~ PI，Class I/II/III

**`04_风险热图.png`** — 每个样品在每个指标上处于「符合 / 边缘 / 超限」哪一档，
一眼看出**哪些样品是真有问题**（多个指标同时亮红）**哪些只是个别指标偏严**。

**`05_成因图/`** — `python plot_origin.py` 产出（在 WSL 里跑，需 wqchartpy）：
Piper 三线图 / Gibbs 图 / Durov 图 / Stiff 图（逐样品）/ Schoeller 图。
读的就是 `01_指标计算结果.xlsx`，口径与主流程一致；按矿化度四档自动配色。

> ⚠️ 图件目前是**给趋势判断用的**。正式发表前请按各判别图的**标准底图坐标**重绘
> （Wilcox 原图的分区边界是斜线，本脚本用了水平分带近似）。

---

## 六、指标公式与阈值速查

离子浓度单位一律 **meq/L**。共 **12 项指标**（钠害 4 + 渗透 2 + 碱害 2 + 其他 4），
与文献库 A5 方法模板的指标清单对齐。

**钠害组**

| 指标 | 公式 | 分级 | 出处 |
|---|---|---|---|
| SAR | Na / √[(Ca+Mg)/2] | S1<10，S2 10–18，S3 18–26，S4≥26 | Richards 1954（USSL HB-60） |
| SARadj | SAR × [1 + (8.4 − pHc)]，pHc 按 FAO 29 Table 25 查表 | 同 SAR 四级 | Eaton 1950；Ayers & Westcot 1985（FAO 29, Nakayama 1982） |
| Na% | (Na+K)/(Ca+Mg+Na+K)×100 | <20 优良，20–40 良好，40–60 允许，60–80 可疑，≥80 不宜 | Wilcox 1955（USDA Circ.969） |
| SSP | Na/(Ca+Mg+Na)×100 | 与 Na% 同为五级（20/40/60/80 分档） | Wilcox 1955 |

**渗透组**

| 指标 | 公式 | 分级 | 出处 |
|---|---|---|---|
| PI | (Na+√HCO₃)/(Ca+Mg+Na)×100 | >75 Ⅰ类，25–75 Ⅱ类，<25 Ⅲ类 | Doneen 1964 |
| PS | Cl + ½SO₄ | <3 低盐 好，3–15 中盐 边缘，≥15 高盐 不宜 | Doneen 1964 |

**碱害组**

| 指标 | 公式 | 分级 | 出处 |
|---|---|---|---|
| RSC | (CO₃+HCO₃) − (Ca+Mg) | <1.25 安全，1.25–2.5 边缘，≥2.5 不宜 | Eaton 1950 |
| RSBC | HCO₃ − Ca | <5 适宜，5–10 边缘，≥10 不宜 | Eaton 1950；分级参照 Gupta 1986 |

**其他**

| 指标 | 公式 | 分级 | 出处 |
|---|---|---|---|
| KR | Na / (Ca+Mg) | <1 适宜，≥1 不适宜 | Kelly 1940/1963 |
| SCAR | Na / √Ca | 同 SAR 四级（Gupta 1986 六级碱化的简化界） | Gupta 1986（EC>5 dS/m 且 Mg/Ca>1 时替代 SAR） |
| MH | Mg/(Ca+Mg)×100 | <50 安全，≥50 有害 | Szabolcs & Darab 1964 |
| TH | (Ca+Mg)×50 → mg/L CaCO₃ | <75 软，75–150 中等，150–300 硬，≥300 极硬 | Durfor & Becker 1964 |
| EC | 实测（µS/cm, 25℃） | C1<250，C2 250–750，C3 750–2250，C4≥2250 | Richards 1954 |

**综合指数**

| 指标 | 公式 | 分级 | 出处 |
|---|---|---|---|
| IWQI | Σ(qi×wi)，q 按 Ayers & Westcot 限值分档线性内插，**wi=EC 0.211 / SAR 0.204 / Na 0.202 / Cl 0.194 / HCO₃ 0.189** | 85–100 无限制，70–85 低，55–70 中，40–55 高，0–40 严重 | Meireles et al. 2010 |

> ⚠️ **权重顺序务必核对**：Meireles 原版权重为 **EC 0.211 / SAR 0.204 / Na 0.202 / Cl 0.194 / HCO₃ 0.189**
> （依据 A5 原文 Table 5，Lazaar et al. 2026, Applied Water Science 16:46）。
> 网上常见资料把 SAR/Na 与 HCO₃⁻/Cl 的位置写反，务必以A5 原文 Table 5 为准。
>
> ⚠️ **这些是通用权重，不是本区权重。** 正确做法是用本研究区数据做 PCA，
> 以第一主成分载荷归一化求权：`Wi = |loading(i,PC1)| / Σ|loading(i,PC1)|`。
> A5 用此法得到 EC 0.243 / Na 0.240 / Cl 0.239 / SAR 0.190 / HCO₃ 0.088
> （HCO₃⁻ 让出的权重几乎全转给盐度项，因为该区由盐度主导）。
> **换区必重跑，切勿照抄。**

**饱和指数（SI，估算版）**：方解石 / 白云石 / 石膏，Davies 活度系数（25℃），
SI = lg(IAP/Ksp)；>0.3 过饱和（结垢）、|SI|≤0.3 平衡、<−0.3 欠饱和（溶解）。
⚠ 未做络合物与温度校正——WSL 里可用 phreeqpython 交叉验算（`verify_env.py` 已内置实算）。

**离子比值（成因）**：Na/Cl、Mg/Ca、HCO₃/Cl、Ca/SO₄ —— 随 `01` 表直接输出，
配合 `plot_origin.py` 的 Piper/Gibbs 图做成因解释。

> SARadj 的 pHc 完整算式：pHc = (pK2′−pKc′) + pCa + pAlk，其中
> pCa = −lg(Ca 的 mol/L 浓度)，pAlk = −lg(碱度 mol/L)，
> pK2′−pKc′ 由 (Ca+Mg+Na) 合计 meq/L 查 FAO 29 号 Table 25（代码里已内置线性插值）。

**离子平衡校核（IBE）** = (Σ阳离子 − Σ阴离子)/(Σ阳离子 + Σ阴离子) × 100
- |IBE| < 5%：严格合格
- 5%~10%：可接受
- \> 10%：**必须复核或剔除**，并在论文里说明剔除了几个

脚本会自动把超限样品单独列到 `02_离子平衡校核.xlsx` 里。

---

## 七、已知的坑

**1. matplotlib 中文乱码**
脚本会自动在多个位置找中文字体。如果提示"未找到中文字体"：

```bash
sudo apt install -y fonts-wqy-microhei
```
装完直接重跑，不用改代码。

**2. EC 是估算的**
如果表里没有 `EC_uScm`，脚本会用 `TDS/0.64` 估算，并在结果里标注来源。
**估算值会影响盐分分级（C1–C4），正式发表前必须换成实测 EC。**

**3. 列名写错**
报「输入表缺少列」时，看提示里缺的是哪几列。列名必须严格是 `Na_mgL` 这种形式
（大小写、下划线都要对）。用 `make_template.py` 生成的表不会错。

**4. 采样点太少**
少于 30 个点：不要做克里金插值，也不要信主成分分析的结果。
改用分级符号图（按等级给点涂色）表达空间分布，更诚实。

**5. 不同含水层不要混在一起评价**
潜水、承压水的水化学成因完全不同，混样算出来的"平均水质"没有意义。
数据表里有「含水层类型」这一列就是为了分组。

---

## 八、下一步要加的东西（等数据到位后再做）

按优先级：

1. **离子平衡超标样品的复核与剔除记录**（现在只标出来了，需要人工决定去留）
2. **饱和指数升级**：现为 Davies 估算版；WSL 里已有 phreeqpython / pygcc（`requirements.txt`），
   真实数据到手后做一轮交叉验算，正式发表用 PHREEQC 版
3. **空间分析**：WSL 已装 pykrige / scikit-gstat / gstools（`verify_env.py` 可验证），
   但样点 <30 个时不要用克里金——先用按等级涂色的分级符号图（ArcGIS/QGIS 里做）
4. **时空对比**（多期数据到手后）

> 2026-10-03 已完成：12 项传统指标 + **IWQI**（Meireles 2010 原版权重）+
> **饱和指数估算版** + **离子比值**（Na/Cl、Mg/Ca、HCO₃/Cl、Ca/SO₄）+
> **成因图**（`plot_origin.py`：Piper/Gibbs/Durov/Stiff/Schoeller，wqchartpy）。
> 文献库证据：IWQI 命中 55 次、Gibbs 14 次、Piper 13 次、Wilcox 34 次、TDS 39 次。

前四项都可以在这个工具包里扩展，`iqi_core.py` 就是留给你加函数的地方。
