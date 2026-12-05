r"""r1691_u78census.py : per-column census for j=5..8 (zero pattern, whether moments see it), R1643.
usage: r1691_u78census.py a.json b.json ...
"""
import sys, json, math
import numpy as np

def main():
    for path in sys.argv[1:]:
        d = json.load(open(path)); rows = d['rows']; n = d['n']; k = d['k']; G = len(rows)
        print('=== %s d=%d n=%d m=%d k=%d G=%d' % (path, d['d'], n, d['m'], k, G))
        for j in range(5, d.get('JMAX', 8) + 1):
            U = np.array([r['U'][j - 1] for r in rows], float)
            mean = U.mean(axis=0); sd = U.std(axis=0)
            cells = []
            for u in range(U.shape[1]):
                vis = (u <= k)
                poss = (u <= min(2 * j, n))
                cells.append('%d:%s%s%s' % (u, 'Z' if sd[u] == 0 else 'V', '' if vis else 'i', '' if poss else 'x'))
            print('  j=%d  %s' % (j, ' '.join(cells)))
        # F means with relative SE
        F = np.array([r['F'] for r in rows], float)
        print('  Fmean=%s' % ' '.join('%.4g' % x for x in F.mean(axis=0)))
        print('  FrelSE=%s' % ' '.join('%.2e' % (x / math.sqrt(G) / abs(y)) for x, y in zip(F.std(axis=0, ddof=1), F.mean(axis=0))))

if __name__ == '__main__':
    main()
