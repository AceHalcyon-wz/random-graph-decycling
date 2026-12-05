
import shutil,sys
sys.stdout.reconfigure(encoding='utf-8')
MD='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK='logs/backups/随机图去环数.20261024_174710.md'
shutil.copy2(BK,MD)
print('restored',len(open(MD,'rb').read()))
p='research/write_r1647.py'
s=open(p,encoding='utf-8').read()
n1=s.count("'**R1645（'"); n2=s.count("'| R1645 | (A4)'"); n3=s.count("'| R1645 | 见正文'")
s=s.replace("'**R1645（'","'**R1646（'").replace("'| R1645 | (A4)'","'| R1646 | (A4)'").replace("'| R1645 | 见正文'","'| R1646 | 见正文'")
open(p,'w',encoding='utf-8',newline='').write(s)
print('anchor fixes',n1,n2,n3)
