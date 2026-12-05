# -*- coding: utf-8 -*-
"""R1519-A: 负类 -> (S,I) 的「A-路径切割」典范映射，检验双射性。
对每个 m=2n-4 实例：枚举合法二染，分类；对四负类各构造典范 SI 像：
  (T1,T2): A 有 C_ga 与 C_b；沿 A 中 g->a 唯一路径取「首条端点落在不同 B 分量的边」e，翻转 e。
  (P,T1):  A 有 C_ab 与 C_g；沿 a->b 取首条跨 B 分量的边。
  (P,T2):  同上（B 分量为 D_gb,D_a）。
  (P,P):   同上（B 分量为 D_ab,D_g）；无跨边则该类无像。
统计：每类像数、碰撞数、像总大小 vs c_SI、各类像是否互不相交。"""
import importlib.util
import itertools
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

CLASSES = ('S', 'T1', 'T2', 'P', 'I')


class DSU:
    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a == b:
            return False
        if self.sz[a] < self.sz[b]:
            a, b = b, a
        self.p[b] = a
        self.sz[a] += self.sz[b]
        return True


def bfs_path(n, edges_idx, E, s, t):
    """edges_idx: A 中的边下标列表；返回 A 中 s->t 的顶点路径（不存在则 None）。"""
    adj = [[] for _ in range(n)]
    for i in edges_idx:
        u, v = E[i]
        adj[u].append((v, i))
        adj[v].append((u, i))
    prev = {s: None}
    dq = [s]
    while dq:
        nxt = []
        for x in dq:
            for y, ei in adj[x]:
                if y not in prev:
                    prev[y] = (x, ei)
                    nxt.append(y)
        dq = nxt
    if t not in prev:
        return None
    path = []
    cur = t
    while prev[cur] is not None:
        p, ei = prev[cur]
        path.append((p, cur, ei))
        cur = p
    path.reverse()
    return path  # 顶点对与边下标，从 s 到 t


def bcomp_roots(n, E, B_idx):
    d = DSU(n)
    for i in B_idx:
        d.union(*E[i])
    return [d.find(i) for i in range(n)]


def type_of(mask, n, E, g, a, b):
    return med.kind(mask, n, E, g, a, b)


def analyze_instance(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    C = {}
    si = []
    neg = {'T1T2': [], 'PT1': [], 'PT2': [], 'PP': []}
    keymap = {('T1', 'T2'): 'T1T2', ('P', 'T1'): 'PT1', ('P', 'T2'): 'PT2', ('P', 'P'): 'PP'}
    for mk in masks:
        tA, cA, tB, cB = type_of(mk, n, E, g, a, b)
        C[(tA, tB)] = C.get((tA, tB), 0) + 1
        if (tA, tB) == ('S', 'I'):
            si.append(mk)
        elif (tA, tB) in keymap:
            neg[keymap[(tA, tB)]].append(mk)
    # 逐负类构造像
    images = {}
    stats = []
    all_imgs = []
    for cls in ('T1T2', 'PT1', 'PT2', 'PP'):
        img = {}
        noimage = 0
        for mk in neg[cls]:
            A_idx = [i for i in range(len(E)) if (mk >> i) & 1]
            B_idx = [i for i in range(len(E)) if not ((mk >> i) & 1)]
            broot = bcomp_roots(n, E, B_idx)
            tA, cA, tB, cB = type_of(mk, n, E, g, a, b)
            # 选路径端点
            if cls == 'T1T2':
                s, t = (g, a) if broot[g] != broot[a] else (a, g)
            else:
                s, t = a, b
            path = bfs_path(n, A_idx, E, s, t)
            assert path is not None, (cls, 'A path missing', n, E, g, a, b)
            e = None
            for (u, v, ei) in path:
                if broot[u] != broot[v]:
                    e = ei
                    break
            if e is None:
                noimage += 1
                continue
            newmask = mk & ~(1 << e)  # A -> B
            tA2, cA2, tB2, cB2 = type_of(newmask, n, E, g, a, b)
            ok = (tA2, tB2) == ('S', 'I')
            img[newmask] = img.get(newmask, 0) + 1
            all_imgs.append((cls, mk, newmask, (tA2, tB2), ok))
        stats.append({'cls': cls, 'n_neg': len(neg[cls]), 'n_img': len(img),
                      'no_image': noimage, 'collisions': sum(v - 1 for v in img.values()),
                      'bad_target': sum(1 for x in all_imgs if x[0] == cls and not x[4])})
        images[cls] = set(img)
    overlap = 0
    keys = list(images)
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            overlap += len(images[keys[i]] & images[keys[j]])
    res = {
        'n': n, 'm': len(E), 'c_SI': len(si), 'neg': {k: len(v) for k, v in neg.items()},
        'delta': len(si) - sum(len(v) for k, v in neg.items() if k != 'PP'),
        'S': len(si) - sum(len(v) for k, v in neg.items()),
        'stats': stats,
        'img_union': len(set().union(*images.values())) if images else 0,
        'overlap': overlap,
    }
    return res


def rand_connected(n, m, rng, mult_p=0.0):
    # 随机树 + 随机补边
    E = []
    for v in range(1, n):
        u = rng.randrange(v)
        E.append((u, v))
    while len(E) < m:
        u = rng.randrange(n)
        v = rng.randrange(n)
        if u == v:
            continue
        if (u, v) in E or (v, u) in E:
            if mult_p and rng.random() < mult_p:
                E.append((u, v))
            continue
        E.append((u, v))
    return E


def main():
    rng = random.Random(20261023)
    out = []
    verdict = {'instances': 0, 'bad_target': 0, 'no_image_PP': 0, 'collisions': 0,
               'overlap': 0, 'delta_nonzero': 0, 'img_union_lt_cSI': 0,
               'bijective_instances': 0}
    for n in (8, 9, 10):
        m = 2 * n - 4
        for trial in range(12):
            E = rand_connected(n, m, rng, mult_p=0.25)
            g, a, b = rng.sample(range(n), 3)
            r = analyze_instance(n, E, g, a, b)
            r['trial'] = trial
            r['E'] = E
            r['terms'] = [g, a, b]
            out.append(r)
            verdict['instances'] += 1
            if r['delta'] != 0:
                verdict['delta_nonzero'] += 1
            for s in r['stats']:
                verdict['bad_target'] += s['bad_target']
                verdict['collisions'] += s['collisions']
                if s['cls'] == 'PP':
                    verdict['no_image_PP'] += s['no_image']
            verdict['overlap'] += r['overlap']
            if r['img_union'] < r['c_SI']:
                verdict['img_union_lt_cSI'] += 1
            if (r['delta'] == 0 and r['img_union'] == r['c_SI'] and r['overlap'] == 0
                    and r['stats'][0]['collisions'] == 0 and r['stats'][1]['collisions'] == 0
                    and r['stats'][2]['collisions'] == 0):
                verdict['bijective_instances'] += 1
    print(json.dumps(verdict, ensure_ascii=False))
    with open(os.path.join(HERE, 'r1519a_bijection.json'), 'w', encoding='utf-8') as f:
        json.dump({'verdict': verdict, 'rows': out}, f, ensure_ascii=False)
    for r in out:
        print({k: r[k] for k in ('n', 'm', 'c_SI', 'neg', 'delta', 'S', 'img_union', 'overlap')},
              r['stats'])


if __name__ == '__main__':
    main()