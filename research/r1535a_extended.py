# -*- coding: utf-8 -*-
"""R1535-A: 扩展候选边集（允许「终端-非终端」边；禁「终端-终端」边）后的 R-归纳。
- 先验证：对终端-非终端边 e，恒等式 R(H)=R(H-e)+tM_R+t^2R(H/e) 仍成立（可除性）。
- 扩展验证器：候选边 = 所有满足「两端不同时为终端」的边；基例 = 全部边都在四终端之间的图。
- 统计闭环率与停滞图（全部候选边皆坏）。
"""
import importlib.util, os, json, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)
sys.setrecursionlimit(30000)
TERMS = (0, 1, 2, 3)


def R_and_children(n, E, e):
    R = rr.N_X_R(n, E, TERMS)[2]
    n1, E1, _ = rr.remove(n, E, e)
    R1 = rr.N_X_R(n1, E1, TERMS)[2]
    n2, E2, t2 = rr.contract(n, E, e, TERMS)
    R2 = rr.N_X_R(n2, E2, t2)[2]
    num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
    return R, R1, R2, num, n2, t2


def allowed_edges(E):
    out = []
    for e in E:
        u, v = e
        if (u in TERMS) and (v in TERMS):
            continue
        out.append(e)
    return out


class ExtVerifier:
    def __init__(self):
        self.memo = {}
        self.base_cases = 0
        self.base_bad = []
        self.identity_fail = 0
        self.allowed_edges_used = 0

    def key(self, n, E, terms):
        return (n, tuple(sorted(tuple(sorted(e)) for e in E)), tuple(terms))

    def verify(self, n, E, terms):
        k = self.key(n, E, terms)
        if k in self.memo:
            return self.memo[k]
        cand = allowed_edges(E)
        # 基例：无合法候选边（全部边是终端-终端边）
        if not cand:
            self.base_cases += 1
            R = rr.N_X_R(n, E, terms)[2]
            ok = rr.nonneg(R)
            if not ok:
                self.base_bad.append({'n': n, 'E': E, 'R': R})
            self.memo[k] = ok
            return ok
        R = rr.N_X_R(n, E, terms)[2]
        for e in cand:
            n1, E1, _ = rr.remove(n, E, e)
            n2, E2, t2 = rr.contract(n, E, e, terms)
            R1 = rr.N_X_R(n1, E1, terms)[2]
            R2 = rr.N_X_R(n2, E2, t2)[2]
            num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
            if len(num) == 0 or num[0] != 0:
                self.identity_fail += 1
                continue
            M = rr.trim(num[1:])
            if not rr.nonneg(M):
                continue
            if self.verify(n1, E1, terms) and self.verify(n2, E2, t2):
                self.allowed_edges_used += 1
                self.memo[k] = True
                return True
        self.memo[k] = False
        return False


def main():
    rng = random.Random(424242)
    # (0) 恒等式核验（终端-非终端边）
    print('--- identity check for terminal-nonterminal edges ---')
    fails = 0
    tested = 0
    for trial in range(40):
        n = rng.choice([5, 6, 7])
        m = rng.randint(n, min(10, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        for e in E:
            u, v = e
            if (u in TERMS) and (v in TERMS):
                continue
            if u not in TERMS and v not in TERMS:
                continue
            R, R1, R2, num, n2, t2 = R_and_children(n, E, e)
            tested += 1
            if len(num) == 0 or num[0] != 0:
                fails += 1
    print('identity tested', tested, 'fail', fails)
    # (1) 扩展验证器
    print('--- extended verifier ---')
    ver = ExtVerifier()
    tot = 0
    fails = []
    for trial in range(120):
        n = rng.choice([5, 6, 7, 8])
        m = rng.randint(n, min(12, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        tot += 1
        if not ver.verify(n, E, TERMS):
            fails.append({'n': n, 'E': E})
    print('graphs', tot, 'fail', len(fails), 'base_cases', ver.base_cases,
          'base_bad', len(ver.base_bad), 'identity_fail', ver.identity_fail,
          'memo', len(ver.memo))
    for b in ver.base_bad[:5]:
        print('BASEBAD', b)
    for f in fails[:6]:
        print('FAIL', f)
    json.dump({'base_cases': ver.base_cases, 'base_bad': ver.base_bad[:20],
               'fails': fails, 'identity_fail': ver.identity_fail},
              open(os.path.join(HERE, 'r1535a_extended.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1535a_extended.json')


if __name__ == '__main__':
    main()