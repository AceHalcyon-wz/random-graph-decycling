# -*- coding: utf-8 -*-
"""输出路径约定 —— 全部产物写入 <项目根>/decycling_results/ 下的主题子目录.

流水线语义分组 (2026-09-02 第十八轮: 由扁平 roundN_ 命名改为按流水线环节分组):

    analytic/      建模求解·解析常数与上界 (定理 A/B/C/D/D*/D** 的常数表)
    firstmoment/   数值计算·一阶矩验证 (定理 B / E / F / G)
    secondmoment/  数值计算·二阶矩 (退火族 + 淬火族, F2 主线)
    cavity/        数值计算·统计物理 (空腔 BP / min-sum / SP(y) / 稳定性)
    groundstate/   数值计算·基态证书 (SA 硬约束模拟退火)
    finiten/       数值计算·有限 n 实验 (判据检验 / 有限尺寸标度)
    figures/       可视化 (summary.png / gap.png, 供手稿引用)

用法:
    from decycling.paths import out
    json.dump(data, open(out("cavity", "theta_rs.json"), "w"))

目录名 decycling_results 被 LaTeX 手稿 \\graphicspath 引用, 保持不变;
子目录划分不影响手稿(只需把 graphicspath 指到 figures/).
"""
import os

PROJECT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUTDIR = os.path.join(PROJECT_DIR, "decycling_results")

#: 流水线环节 -> 子目录. 新增环节在此登记, 无需改动调用方.
CATEGORIES = ("analytic", "firstmoment", "secondmoment",
              "cavity", "groundstate", "finiten", "figures")


def out(category, name=None):
    """主题子目录下的输出路径; 目录按需创建.

    out("cavity", "theta_rs.json")  -> <root>/decycling_results/cavity/theta_rs.json
    out("cavity/theta_rs.json")     -> 同上 (单参数形式)
    """
    rel = f"{category}/{name}" if name else category
    path = os.path.join(OUTDIR, rel.replace("/", os.sep))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    return path


def find(name, start=OUTDIR):
    """按文件名在 decycling_results/ 全树递归查找 (读取历史产物时容错)."""
    for root, _dirs, files in os.walk(start):
        if name in files:
            return os.path.join(root, name)
    return None


os.makedirs(OUTDIR, exist_ok=True)
for _c in CATEGORIES:
    os.makedirs(os.path.join(OUTDIR, _c), exist_ok=True)
