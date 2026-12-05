"""r1656_resp.py : full-ladder causal T3 response from within-trajectory design.
usage: r1656_resp.py outjson
"""
import glob, json, os, sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

SEG = {
 4: [(12,'logs/r1653_d4_n12s*.json'),(15,'logs/r1653_d4_n15s*.json'),(18,'logs/r1653_d4_n18s*.json'),
     (24,'logs/r1639a_d4_n24s*.json'),(30,'logs/r1640f_d4_n30s*.json'),(36,'logs/r1639a_d4_n36s*.json'),
     (42,'logs/r1639a_d4_far_n42s*.json'),(45,'logs/r1639a_d4_far_n45s*.json'),
     (48,'logs/r1644a_d4_n48s*.json'),(51,'logs/r1644a_d4_n51s*.json')],
 3: [(12,'logs/r1653_d3_n12s*.json'),(16,'logs/r1653_d3_n16s*.json'),
     (24,'logs/r1641a_d3_n24s*.json'),(28,'logs/r1641a_d3_n28s*.json'),
     (32,'logs/r1645b_d3_n32s*.json'),(36,'logs/r1645b_d3_n36s*.json')],
}

def load(g):
    traj = {}
    for p in sorted(glob.glob(g)):
        tag = os.path.basename(p)
        try:
            d = json.load(open(p))
        except Exception:
            continue
        for r in d.get('rows', []):
            traj.setdefault((tag, r['gi']), []).append(r)
    return [sorted(v, key=lambda r: r['st']) for v in traj.values()]

def slope3(dx3, dy):
    X = np.column_stack([np.ones(len(dy))] + list(dx3))
    beta, *_ = np.linalg.lstsq(X, dy, rcond=None)
    return beta[1], beta[2], beta[3]

def slope1(dx, dy):
    dx = np.asarray(dx, float); dy = np.asarray(dy, float)
    vx = float(np.var(dx))
    if vx <= 0: return None
    return float(np.cov(dx, dy, bias=True)[0,1] / vx)

def main():
    out = {}
    for d in (4,3):
        seq = []
        for (n, g) in SEG[d]:
            trajs = load(g)
            if not trajs:
                print('MISSING d=%d n=%d %s' % (d,n,g)); continue
            acc = {'pf':[], 'raw':[], 'p':[]}
            for v in trajs:
                T3 = np.array([r['T3'] for r in v], float)
                Xr = np.array([max(r['Xr'],0.5) for r in v], float)
                Xp = np.array([max(r['Xpf'],0.5) for r in v], float)
                dT3 = np.diff(T3)
                ypf = np.diff(np.log(Xp)); yraw = np.diff(np.log(Xr)); yp = ypf - yraw
                dT4 = np.diff(np.array([r['T4'] for r in v], float))
                dlam = np.diff(np.array([r['lamn'] for r in v], float))
                for key, y in (('pf',ypf),('raw',yraw),('p',yp)):
                    s = slope1(dT3, y)
                    if s is not None: acc[key].append(s)
                b3, b4, bl = slope3([dT3, dT4, dlam], ypf)
                acc.setdefault('pf3',[]).append(b3)
                b3r, b4r, blr = slope3([dT3, dT4, dlam], yraw)
                acc.setdefault('raw3',[]).append(b3r)
                b3p, b4p, blp = slope3([dT3, dT4, dlam], yp)
                acc.setdefault('p3',[]).append(b3p)
            rec = {'n':n, 'G':len(trajs), 'steps':len(trajs[0])}
            for key in ('pf','raw','p','pf3','raw3','p3'):
                a = np.array(acc[key])
                rec[key] = float(a.mean()); rec[key+'_se'] = float(a.std(ddof=1)/np.sqrt(len(a)))
                rec[key+'_sd'] = float(a.std(ddof=1))
            seq.append(rec)
            print('d=%d n=%3d G=%4d st=%3d | c3(pf)=%+0.4f+-%0.4f sd %0.3f | raw %+0.4f | filt %+0.4f | |c3|sqrt(n)=%.3f' % (
                d, n, rec['G'], rec['steps'], rec['pf'], rec['pf_se'], rec['pf_sd'], rec['raw'], rec['p'],
                abs(rec['pf'])*np.sqrt(n)))
        out[str(d)] = seq
    json.dump(out, open(sys.argv[1],'w'))
    print('WROTE', sys.argv[1])

if __name__=='__main__':
    main()
