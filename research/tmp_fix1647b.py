
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/write_r1647.py'
s=open(p,encoding='utf-8').read()
s=s.replace("i_led=find('| R1646 | (A4)')","i_led=find('| R1646 | (A4')")
open(p,'w',encoding='utf-8',newline='').write(s)
print('ok')
