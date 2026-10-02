#!/usr/bin/env python3
"""生成《地下水水化学数据需求表》——直接发给导师/数据提供方

用法：
    python make_template.py            # 生成到 ./灌溉水质数据需求表.xlsx
    python make_template.py 自定义名.xlsx
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

# 列定义：(列名, 单位, 是否必需, 说明)
COLUMNS = [
    # --- 标识 ---
    ("编号",      "",        "必需", "样品唯一编号，如 YL-01；不要有重复或空值"),
    ("井号或点号", "",        "建议", "现场井号/点位名，便于与水文地质资料对应"),
    # --- 位置 ---
    ("经度",      "°E",      "必需", "WGS84 十进制度，至少 4 位小数（如 81.3245）"),
    ("纬度",      "°N",      "必需", "WGS84 十进制度，至少 4 位小数（如 43.9176）"),
    ("高程",      "m",       "建议", "地面高程，用于剖面分析"),
    # --- 现场与含水层 ---
    ("采样日期",  "yyyy-mm-dd", "必需", "决定能否做丰/枯水期对比"),
    ("井深",      "m",       "建议", "区分浅层与深层，不同含水层不能混在一起评价"),
    ("水位埋深",  "m",       "建议", "与盐分风险的关系是本文的一个分析点"),
    ("含水层类型", "",        "必需", "潜水 / 承压水 / 层间水 —— 混样会毁掉结论"),
    # --- 常规水化学指标 ---
    ("pH",        "无量纲",   "必需", "现场或实验室测定均可，注明即可"),
    ("水温",      "℃",       "建议", "EC 需折算到 25℃ 时要用"),
    ("EC",        "µS/cm",   "必需", "**25℃ 下的电导率**。没有实测值时用 TDS 估算误差较大"),
    ("TDS",       "mg/L",    "必需", "溶解性总固体"),
    ("总硬度",    "mg/L(CaCO3)", "可选", "辅助说明"),
    # --- 八大离子（必需） ---
    ("K",         "mg/L",    "必需", "钾离子"),
    ("Na",        "mg/L",    "必需", "钠离子 —— SAR、Na% 的核心"),
    ("Ca",        "mg/L",    "必需", "钙离子"),
    ("Mg",        "mg/L",    "必需", "镁离子 —— MH 的核心"),
    ("CO3",       "mg/L",    "必需", "碳酸根（若未检出填 0，不要留空）"),
    ("HCO3",      "mg/L",    "必需", "重碳酸根 —— RSC、PI 的核心"),
    ("Cl",        "mg/L",    "必需", "氯离子"),
    ("SO4",       "mg/L",    "必需", "硫酸根"),
    # --- 补充 ---
    ("NO3",       "mg/L",    "建议", "参与离子平衡校核，能提高校核精度"),
    ("F",         "mg/L",    "可选", ""),
    ("SiO2",      "mg/L",    "可选", "做饱和指数(SI)时会用到"),
    ("检测单位",  "",        "建议", "写清实验室名称"),
    ("备注",      "",        "可选", "异常情况说明"),
]

FIELD_NOTES = [
    ("关于单位", "所有离子浓度一律填 **mg/L**（多数水化学报告的原始单位）。"
                 "不要自己先换算成 meq/L —— 换算由脚本统一做，避免口径不一致。"),
    ("关于空值", "「未检出」请填 0，不要留空、不要写 `ND`/`<0.01` 这类符号。"
                 "留空会被当作缺失值，影响离子平衡校核。"),
    ("关于 EC",  "本表要的是 **25℃ 时的电导率**（µS/cm）。"
                 "如果报告给的是其他温度的读数，请一并说明温度。"),
    ("关于校核", "八大离子（K/Na/Ca/Mg/CO3/HCO3/Cl/SO4）齐全才能做离子平衡校验。"
                 "缺任何一项，就不能判断数据质量是否合格。"),
    ("为什么这么细", "采样点数量直接决定能用什么方法：少于 30 个点不能用克里金插值，"
                     "也不能做可靠的主成分分析。所以点位数一定要先确认。"),
]

SAMPLE_ROWS = [
    {"编号": "YL-01", "井号或点号": "HG-12", "经度": 81.3245, "纬度": 43.9176,
     "高程": 612, "采样日期": "2026-07-15", "井深": 45, "水位埋深": 3.2,
     "含水层类型": "潜水", "pH": 7.68, "水温": 14.5, "EC": 1180, "TDS": 756,
     "总硬度": 268, "K": 6.4, "Na": 132.5, "Ca": 68.2, "Mg": 22.7,
     "CO3": 0, "HCO3": 262.4, "Cl": 156.8, "SO4": 138.9, "NO3": 12.4,
     "F": 0.6, "SiO2": 11.2, "检测单位": "示例-请替换", "备注": ""},
    {"编号": "YL-02", "井号或点号": "HG-15", "经度": 81.4012, "纬度": 43.8823,
     "高程": 598, "采样日期": "2026-07-16", "井深": 62, "水位埋深": 5.8,
     "含水层类型": "承压水", "pH": 7.92, "水温": 15.1, "EC": 2150, "TDS": 1376,
     "总硬度": 412, "K": 9.1, "Na": 268.4, "Ca": 92.6, "Mg": 38.4,
     "CO3": 4.2, "HCO3": 318.7, "Cl": 296.3, "SO4": 252.1, "NO3": 8.7,
     "F": 0.9, "SiO2": 13.5, "检测单位": "示例-请替换", "备注": ""},
]


def build(path: Path) -> None:
    cols = [c[0] for c in COLUMNS]
    df = pd.DataFrame(SAMPLE_ROWS)[cols]

    req = pd.DataFrame(COLUMNS, columns=["列名", "单位", "必要性", "说明"])
    notes = pd.DataFrame(FIELD_NOTES, columns=["事项", "说明"])

    with pd.ExcelWriter(path, engine="openpyxl") as w:
        df.to_excel(w, sheet_name="数据表(照着填)", index=False)
        req.to_excel(w, sheet_name="字段说明", index=False)
        notes.to_excel(w, sheet_name="填表须知", index=False)

        wb = w.book
        head_fill = PatternFill("solid", fgColor="E1F5EE")
        head_font = Font(bold=True, color="085041")
        wrap = Alignment(vertical="top", wrap_text=True)

        for sheet in wb.sheetnames:
            ws = wb[sheet]
            for cell in ws[1]:
                cell.fill = head_fill
                cell.font = head_font
                cell.alignment = Alignment(vertical="center", horizontal="center")
            ws.freeze_panes = "A2"
            ws.row_dimensions[1].height = 26

            # 列宽：按内容长度粗估，中文字按 2 个字符算
            for j, cell in enumerate(ws[1], start=1):
                width = 10
                for row in ws.iter_rows(min_col=j, max_col=j, values_only=True):
                    v = row[0]
                    if v is None:
                        continue
                    s = str(v).replace("**", "")
                    w_ = sum(2 if ord(ch) > 127 else 1 for ch in s)
                    width = max(width, min(w_ + 3, 60))
                ws.column_dimensions[get_column_letter(j)].width = width

        # 说明类表格整列自动换行
        for sheet in ("字段说明", "填表须知"):
            ws = wb[sheet]
            for row in ws.iter_rows(min_row=2):
                for cell in row:
                    cell.alignment = wrap
            ws.row_dimensions[1].height = 26

    print(f"[已生成] {path.resolve()}")
    print("        3 个工作表：数据表(照着填) / 字段说明 / 填表须知")


def main() -> int:
    name = sys.argv[1] if len(sys.argv) > 1 else "灌溉水质数据需求表.xlsx"
    build(Path(name))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
