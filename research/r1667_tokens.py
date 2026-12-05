r"""r1667_tokens.py : assemble the numbers for R1640 from
logs/r1664_closed.json (3rd-moment closed form, U^{(4)} decomposition, E4 fits)
and logs/r1666_d*.json (E5 closure with C5/diamond).
"""
import glob, json, math
import numpy as np

def fall(x, j):
    r = 1.0
    for i in range(j):
        r *= (x - i)
    return r

def ols_res(y, cols):
    n = len(y)
    X = np.column_stack([np.ones(n)] + cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return beta, float(np.max(np.abs(r))), float(np.max(np.abs(r)) / math.sqrt(np.mean(y*y)))

def main():
    tok = {}
    C = json.load(open('logs/r1664_closed.json'))
    rowsA = []
    for rd in C:
        d, n, G = rd['d'], rd['n'], rd['G']
        fit3 = rd['fit3']['beta']
        rowsA.append((d, n, G, rd['Bf'], fit3[1], rd['Basym'], rd['id3'], rd['id4'],
                      rd['r4'][0]['maxabs_rel'], rd['r4'][1]['maxabs_rel'], rd['r4'][2]['maxabs_rel']))
    tok['BROWS'] = rowsA
    # B_inf table from b(d) (doc line 99)
    b = {3:0.24999,4:0.33333,5:0.37844,6:0.42262,7:0.46002,8:0.49190,9:0.51949,10:0.54365,11:0.56505249,12:0.58418461}
    tok['BINF'] = []
    for d in sorted(b):
        x = 1 - b[d]
        tok['BINF'].append((d, x, 6*x**3*(1-x)**3))
    # E4 coefficient table
    rowsE4 = []
    for rd in C:
        f = rd['r4'][2]['beta']
        rowsE4.append((rd['d'], rd['n'], rd['G'], f[0], f[1], f[2], f[3],
                       rd['r4'][0]['maxabs_rel'], rd['r4'][1]['maxabs_rel'], rd['r4'][2]['maxabs_rel']))
    tok['E4ROWS'] = rowsE4
    # E5 closure with C5 / diamond
    files = sorted(glob.glob('logs/r1666_d*.json'))
    rowsE5 = []
    for f in files:
        D = json.load(open(f)); rows = D['rows']
        d, n = D['d'], D['n']; G = len(rows)
        T3 = np.array([r['T3'] for r in rows], float)
        T4 = np.array([r['T4'] for r in rows], float)
        K4 = np.array([r['K4'] for r in rows], float)
        C5 = np.array([r['C5'] for r in rows], float)
        Dm = np.array([r['Dm'] for r in rows], float)
        E5 = np.array([r['E5'] for r in rows], float)
        E4 = np.array([r['E4'] for r in rows], float)
        models = [
            ('T3', [T3]),
            ('T3,T4,K4', [T3, T4, K4]),
            ('+C5', [T3, T4, K4, C5]),
            ('+C5,Dm', [T3, T4, K4, C5, Dm]),
            ('all+C5*', [T3, T4, K4, C5, Dm, C5*C5, T3*C5]),
        ]
        res = []
        for name, cols in models:
            beta, mx, rel = ols_res(E5, cols)
            res.append((name, mx, rel))
        beta4, mx4, rel4 = ols_res(E4, [T3, T4, K4])
        rowsE5.append((d, n, G, float(np.std(C5)), float(np.std(Dm)), res, mx4, rel4))
        print('d=%d n=%d G=%d sd(C5)=%.2f sd(Dm)=%.2f | E4 (T3,T4,K4) rel=%.2e | E5: %s' % (
            d, n, G, np.std(C5), np.std(Dm), rel4,
            '  '.join('%s:%.2e' % (nm, rl) for nm, mx, rl in res)), flush=True)
    tok['E5ROWS'] = rowsE5
    json.dump(tok, open('logs/r1667_tok.json', 'w'))
    print('WROTE logs/r1667_tok.json')

if __name__ == '__main__':
    main()
