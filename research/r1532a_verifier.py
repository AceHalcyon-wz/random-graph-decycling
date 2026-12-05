# -*- coding: utf-8 -*-
"""R1532-A: R-归纳方案的机械验证器。
方案：R(H) = R(H-e) + t M_R + t^2 R(H/e)（e 非终端边）。
若 R(H-e), R(H/e), M_R 都系数非负 => R(H) 系数非负（实现为递归，基例 = 无
非终端边的图，直接计算 R 并检查）。
对随机 4-终端图：递归验证是否闭合；并统计基例是否全部系数非负。
"""
import importlib.util, os, json, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)

sys.setrecursionlimit(10000)
TERMS = (0, 1, 2, 3)


def key_of(n, E, terms):
    return (n, tuple(sorted(tuple(sorted(e)) for e in E)), tuple(terms))


class Verifier:
    def __init__(self):
        self.memo = {}
        self.base_cases = 0
        self.base_bad = []
        self.good_edges_used = 0

    def R_nonneg(self, n, E, terms):
        N, X, R = rr.N_X_R(n, E, terms)
        return rr.nonneg(Rr(R) if False else R), R

    def verify(self, n, E, terms):
        k = key_of(n, E, terms)
        if k in self.memo:
            return self.memo[k]
        nonterm = [(x, y) for (x, y) in E if x not in terms and y not in terms]
        if not nonterm:
            ok, R = self.R_nonneg(n, E, terms)
            self.base_cases += 1
            if not ok:
                self.base_bad.append({'n': n, 'E': E, 'R': R})
            self.memo[k] = ok
            return ok
        # 逐非终端边尝试
        for e in nonterm:
            n1, E1, _ = rr.remove(n, E, e)
            n2, E2, t2 = rr.contract(n, E, e, terms)
            R = rr.N_X_R(n, E, terms)[2]
            R1 = rr.N_X_R(n1, E1, terms)[2]
            R2 = rr.N_X_R(n2, E2, t2)[2]
            num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
            if len(num) == 0 or num[0] != 0:
                continue
            M = rr.trim(num[1:])
            if not rr.nonneg(M):
                continue
            if self.verify(n1, E1, terms) and self.verify(n2, E2, t2):
                self.good_edges_used += 1
                self.memo[k] = True
                return True
        self.memo[k] = False
        return False


def Rr(x):
    return x


def main():
    rng = random.Random(99887766)
    ver = Verifier()
    tot = 0
    fails = []
    for trial in range(120):
        n = rng.choice([5, 6, 7, 8])
        m = rng.randint(n, min(12, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        tot += 1
        ok = ver.verify(n, E, TERMS)
        if not ok:
            fails.append({'n': n, 'E': E})
            print('FAIL n=%d m=%d' % (n, len(E)))
    print('graphs', tot, 'fail', len(fails),
          'base_cases', ver.base_cases, 'memo', len(ver.memo),
          'good_edges_used', ver.good_edges_used,
          'base_bad', len(ver.base_bad))
    for b in ver.base_bad[:5]:
        print('BASEBAD', b)
    for f in fails[:5]:
        print('FAIL', f)
    json.dump({'graphs': tot, 'fail': fails, 'base_cases': ver.base_cases,
               'base_bad': ver.base_bad[:20]},
              open(os.path.join(HERE, 'r1532a_verifier.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1532a_verifier.json')


if __name__ == '__main__':
    main()