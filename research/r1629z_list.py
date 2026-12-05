import json,glob,sys,os
sys.stdout.reconfigure(encoding='utf-8')
files=sorted(glob.glob('logs/r1626g_n*.json'))+sorted(glob.glob('logs/r1627b_*.json'))
for p in files:
    try:
        d=json.load(open(p))
    except Exception as e:
        print(p,'ERR',e); continue
    if isinstance(d,dict) and 'rows' in d:
        rows=d['rows']; n=d.get('n'); G=d.get('G'); dd=d.get('d')
        print('%-40s dict n=%s G=%s d=%s rows=%d keys=%s'%(os.path.basename(p),n,G,dd,len(rows),sorted(rows[0].keys())))
    elif isinstance(d,list):
        print('%-40s list len=%d item0=%s'%(os.path.basename(p),len(d),str(d[0])[:120]))
    else:
        print('%-40s other %s'%(os.path.basename(p),str(d)[:100]))
