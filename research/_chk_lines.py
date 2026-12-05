import io
b=io.open('随机图去环数.md','rb').read()
print('bytes',len(b),'lf',b.count(b'\n'),'cr',b.count(b'\r'))
s=io.open('随机图去环数.md','r',encoding='utf-8',newline='').read()
L=s.split('\n')
print('split_lines',len(L),'last_empty',L[-1]=='')
print('sum_len',sum(len(x) for x in L))
s2=io.open('随机图去环数.md','r',encoding='utf-8').read()
print('default_read_lines',len(s2.split('\n')))