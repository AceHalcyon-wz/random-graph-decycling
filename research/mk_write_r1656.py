import sys
sys.stdout.reconfigure(encoding='utf-8')
s=open('research/write_r1655.py',encoding='utf-8').read()
s2=s.replace('R1654','R1655').replace('r1655_text','r1656_text')
assert '**R1655（' in s2 and '| R1655 | (A4' in s2 and 'r1656_text' in s2 and 'R1656' not in s2
open('research/write_r1656.py','w',encoding='utf-8',newline='').write(s2)
print('OK derived')