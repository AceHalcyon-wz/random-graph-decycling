# -*- coding: utf-8 -*-
"""R1536-A: 基例族（四终端多重图）的 R 是否只依赖「支撑」（哪些终端对相连）？
枚举四终端多重图（6 个终端对，重数 ≤2 或指定更高），按支撑分组比较 R；
并给出全部支撑的 R 表，检查系数非负与因子结构。"""
import importlib.util, os, json, itertools, collections
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)
TERMS = (0, 1, 2, 3)
PAIRS = list(itertools.combinations(TERMS, 2))


def R_of(mults):
    E = []
    for (pr, k) in zip(PAIRS, mults):
        E += [pr] * k
    E = [tuple(sorted(e)) for e in E]
    return rr.N_X_R(4, E, TERMS)[2]


def main():
    # (1) 重数 ≤2 的全部 3^6 组合
    support_R = {}
    mult_R = collection = {}
    inv = True
    ex = []
    for mults in itertools.product(range(3), repeat=6):
        if sum(mults) > 12:
            continue
        R = R_of(mults)
        key = tuple(1 if mk > 0 else 0 for mk in mults)
        if key in support_R:
            if support_R[key] != R:
                inv = False
                if len(ex) < 5:
                    ex.append((mults, R, support_R[key]))
        else:
            support_R[key] = R
        collection[mults] = R
    print('support-invariance (mult<=2):', inv, 'supports', len(support_R),
          'multiplicity cases', len(collection))
    for e in ex:
        print('  VIOL', e)
    # (2) 抽查重数 3（单一对）
    for pi in range(6):
        for k in (3, 4):
            mults = [0] * 6
            mults[pi] = k
            R = R_of(tuple(mults))
            sup = tuple(1 if mk > 0 else 0 for mk in mults)
            if support_R[sup] != R:
                print('  mult3 VIOL pid=%d k=%d R=%s supR=%s' % (pi, k, R, support_R[sup]))
    # (3) R 表（按支撑）
    t = sp.symbols('t')
    print('support table (support -> R -> allpos):')
    table = []
    for sup, R in sorted(support_R.items()):
        p = sum(c * t ** i for i, c in enumerate(R))
        table.append({'support': list(sup), 'R': R, 'factor': str(sp.factor(p)),
                      'allpos': all(c >= 0 for c in R)})
    for row in table:
        print('  ', ''.join(map(str, row['support'])), row['R'], '|', row['factor'],
              row['allpos'])
    json.dump({'invariant': inv, 'table': table, 'viol': ex},
              open(os.path.join(HERE, 'r1536a_support.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1536a_support.json')


if __name__ == '__main__':
    main()