# -*- coding: utf-8 -*-
"""阶段 33 · 定理 G 下界的边界 KKT 认证守门 (第 21 轮新建).

g_d 是 sup: 低估 => alpha_d 高估 => 下界 1-alpha_d 落在不安全侧. 本阶段在
alpha_d 工作点上对 g_d_sup 候选 (grid/族S/FOC 一致族/精修 四源 max) 做
一阶最优性认证 (核心库 boundary_kkt_certify: 解析乘子 + 数值探针
[--full 加全局多起点]), 任一 FAIL 即守门失败 (返回码 1).

认证点选取: 优先读 decycling_results/firstmoment/alpha_d_sup_table.json
的 alpha_d_sup 工作点 (第 21 轮权威表); 缺失时回退到内置估计点.

    python pipelines/33_check_boundary_kkt.py          默认档 (c=3 工作点, ~1 min)
    python pipelines/33_check_boundary_kkt.py --full   全工作点 + 全局探针 (~8 min)

输出: decycling_results/firstmoment/boundary_kkt_stage33.json
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from decycling.combinatorics import degcond as DG   # noqa: E402
from decycling.paths import out                    # noqa: E402

# 回退估计点 (alpha_d_sup_table.json 缺失时; 与第 21 轮 FOC 测量一致)
FALLBACK = {3.0: [0.880], 4.0: [0.803], 6.0: [0.685], 8.0: [0.602],
            10.0: [0.539]}


def operating_points(cs):
    """从权威表读 alpha_d_sup 工作点."""
    p = out("firstmoment", "alpha_d_sup_table.json")
    pts = {c: list(FALLBACK.get(c, [])) for c in cs}
    if os.path.exists(p):
        try:
            for r in json.load(open(p, encoding="utf-8")):
                c = float(r["c"])
                if c in pts and r.get("alpha_d_sup") is not None:
                    pts[c] = [float(r["alpha_d_sup"])]
        except Exception:
            pass
    return pts


def main():
    full = "--full" in sys.argv
    cs = [3.0, 4.0, 6.0, 8.0, 10.0] if full else [3.0]
    pts = operating_points(cs)
    print("=" * 76)
    print("阶段 33 · 定理 G 下界的边界 KKT 认证守门 (一阶最优性证书)")
    print("=" * 76)
    rows = []
    ok_all = True
    for c in cs:
        for a in pts.get(c, []):
            t0 = time.time()
            r = DG.boundary_kkt_certify(
                a, c, n_dir=200 if full else 60, seed=0,
                global_starts=24 if full else 0)
            r["secs"] = round(time.time() - t0, 1)
            rows.append(r)
            ok = r["verdict"] == "PASS"
            ok_all = ok_all and ok
            print(f"c={c} α={a:.6f}: f={r['f']:.6f} src={r['src']} "
                  f"探针={r['max_gain_numeric']:.1e} "
                  f"全局={r['max_gain_global']:.1e} "
                  f"钉死={r['checks'].get('pinned', {}).get('loss_bound', 0):.1e} "
                  f"→ {r['verdict']} ({r['secs']}s)", flush=True)
            if r["fail_notes"]:
                for note in r["fail_notes"][:4]:
                    print(f"    ! {note}", flush=True)
    res = dict(points=[dict(c=r["c"], alpha=r["alpha"], f=r["f"],
                            src=r["src"], verdict=r["verdict"],
                            max_gain_numeric=r["max_gain_numeric"],
                            max_gain_global=r["max_gain_global"],
                            fail_notes=r["fail_notes"], secs=r["secs"])
                       for r in rows],
               full=full)
    p = out("firstmoment", "boundary_kkt_stage33.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, ensure_ascii=False, default=float)
    print(f"\n-> {p}")
    print("总判定:", "PASS" if ok_all else "FAIL")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
