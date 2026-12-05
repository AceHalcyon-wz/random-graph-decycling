import glob,os,sys,time
sys.stdout.reconfigure(encoding='utf-8')
now=time.time()
for pat in ['logs/r1627b_d4_n54s*.json','logs/r1629_n54s*.log','logs/r1627b_d4_n48s*.json']:
    fs=sorted(glob.glob(pat))
    print(pat,len(fs))
    for f in fs:
        print('   ',os.path.basename(f),os.path.getsize(f),'%.1f min ago'%((now-os.path.getmtime(f))/60))
