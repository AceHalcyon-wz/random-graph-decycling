import io
p='research/notes_r1574_boundary.md'
s=io.open(p,encoding='utf-8').read()
i=s.index('## FINAL')
head=s[:i]
tail=s[i:]
# undo JSON.stringify escaping: \\ -> \x00, then \n -> newline, \" -> "
tail=tail.replace('\\\\','\x00')
tail=tail.replace('\\n','\n').replace('\\"','"').replace('\\t','\t').replace('\\r','')
tail=tail.replace('\x00','\\')
io.open(p,'w',encoding='utf-8').write(head+tail)
print('fixed; first line of tail:', tail.split('\n')[0])
print('contains literal backslash-n?', '\\n' in tail.replace('\n',''))
print('len', len(head+tail))
