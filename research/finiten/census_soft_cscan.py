# -*- coding: utf-8 -*-
"""R775：软窗（不变域 init）矩阵口径的 c 全扫描 —— ρ(c) 与余量 1−ρ(c) 曲线
用法: python research/finiten/census_soft_cscan.py [cs] [M] [N] [W]
落盘: decycling_results/finiten/census_soft_cscan.json
"""
import sys, os, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH/research/finiten")
from decycling.paths import out as out_path
from census_matrix_audit import run

OUT = out_path('finiten', 'census_soft_cscan.json')


def main():
    cs = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['1.5', '2', '4', '6', '8', '10'])]
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    W = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rows = []
    if os.path.exists(OUT):
        try:
            rows = json.load(open(OUT))
        except Exception:
            rows = []
    for c in cs:
        try:
            r = run(c, M=M, N=N, W=W, init='invariant')
            r['margin'] = round(1.0 - r['rho'], 4)
            rows.append(r)
            with open(OUT, 'w') as f:
                json.dump(rows, f, indent=1)
            print(json.dumps(r), flush=True)
        except Exception as e:
            rows.append(dict(c=c, status='err', err=str(e)[:80]))
            with open(OUT, 'w') as f:
                json.dump(rows, f, indent=1)
            print('err', c, e, flush=True)
    print('saved', OUT)


if __name__ == '__main__':
    main()
