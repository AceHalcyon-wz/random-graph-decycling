# -*- coding: utf-8 -*-
"""
一键复现全部结果. 全部输出写入 decycling_results/.

    python run_all.py            快速档 (~7 分钟, 实测 428 s): 解析常数 + 校准点
    python run_all.py --full     完整档 (~35-45 分钟): 加入 18 个 SA 点、
                                 n=1e6 的 2-核经验对照、n=6e4 的证伪检验
    python run_all.py --tests    只跑自检

流水线阶段（目录 pipelines/ 下的文件名前缀即阶段号，按
"数据输入 -> 建模求解 -> 数值计算 -> 结果输出 -> 可视化" 排列）：

  10-  数据输入       随机图系综抽样自校验（ER 度分布/2-核剖面/ν_core
                       恒等式/交换 MCMC 均匀性/正则图结构, 核心库 graphs）
  20-  建模求解·解析  定理 A/B/C/D/D*/D** 的解析常数
  30-  数值计算·校验  一阶矩验证（定理 B / E / F / G 边界 KKT 守门）
  40-  数值计算·认证  高精度 mpmath (dps=70) 独立管线
  50-  数值计算·基态  SA 硬约束模拟退火证书
  60-  数值计算·有限n 判据检验 / 有限尺寸标度
  70-  可视化         summary.png / gap.png
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.join(HERE, "pipelines")
TESTS = os.path.join(HERE, "tests", "test_decycling.py")


def _p(name, *args):
    return [sys.executable, os.path.join(PIPE, name), *args]


STAGES_QUICK = [
    ("10 数据输入 (系综结构自校验 E1-E5)", _p("10_ensemble.py")),
    ("20 解析常数 (定理 A/B/C/D/D*)", _p("20_analytic_bounds.py")),
    ("21 解析常数 (小 c + 核构造界)", _p("21_analytic_small_c.py")),
    ("22 解析常数 (剥叶 vs 无剥叶)", _p("22_analytic_nopeel.py", "--analytic")),
    ("23 解析常数 (流体上界 u_inf)", _p("23_analytic_fluid.py")),
    ("30 定理 B 一阶矩验证 (V1-V5)", _p("30_check_theoremB.py")),
    ("31 定理 E 伪森林一阶矩验证", _p("31_check_theoremE.py", "nmax=2000")),
    ("32 定理 F 条件化一阶矩验证 + 常数表", _p("32_check_theoremF.py")),
    ("33 定理 G 边界 KKT 认证守门 (c=3 工作点)", _p("33_check_boundary_kkt.py")),
    ("40 高精度认证 (mpmath dps=70)", _p("40_certify_mpmath.py")),
    ("50 SA 基态 (校准点)", _p("50_groundstate_sa.py")),
]

STAGES_FULL = [
    ("31b 定理 E 伪森林一阶矩验证 (n 至 16000)",
     _p("31_check_theoremE.py", "nmax=16000", "nmin=2000", "cs=8", "das=0")),
    ("32b 定理 F 有限 n 检验 (n 至 3200)", _p("32_check_theoremF.py", "--full")),
    ("33b 定理 G 边界 KKT 认证守门 (全工作点 + 全局探针)",
     _p("33_check_boundary_kkt.py", "--full")),
    ("50 SA 基态 (18 点, n=5e4)", _p("50_groundstate_sa.py", "--full")),
    ("60a 判据检验 (n=6e4)", _p("60_finiten_criterion.py", "60000")),
    ("60b 有限尺寸标度", _p("61_finiten_scaling.py")),
    ("60c 无剥叶变体 (n=6e4)", _p("22_analytic_nopeel.py", "60000")),
    ("70 图形 (summary.png / gap.png)", _p("70_visualize.py")),
]


def run(stages):
    t_all = time.time()
    for label, cmd in stages:
        print(f"\n{'=' * 72}\n{label}\n{'=' * 72}", flush=True)
        t = time.time()
        rc = subprocess.call(cmd)
        if rc != 0:
            print(f"\n[FAIL] {label} (exit {rc})")
            return rc
        print(f"[ok] {label} ({time.time() - t:.1f}s)", flush=True)
    print(f"\n完成, 总耗时 {time.time() - t_all:.0f}s; 输出在 decycling_results/")
    return 0


def main():
    if "--tests" in sys.argv:
        return subprocess.call([sys.executable, TESTS])
    stages = list(STAGES_QUICK)
    if "--full" in sys.argv:
        stages += STAGES_FULL
    else:
        stages.append(("70 图形 (gap.png)", _p("70_visualize.py")))
    return run(stages)


if __name__ == "__main__":
    sys.exit(main())
