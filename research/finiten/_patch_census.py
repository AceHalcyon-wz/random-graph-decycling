import io
p = 'research/finiten/n7_square_census.py'
s = io.open(p, encoding='utf-8').read()
old = s[s.index('def square_form(coeffs):'):s.index('def is_connected')]
new = '''def square_form(coeffs):
    """test: coeffs = t^a (1+t)^b P^2 with P in Z[t]"""
    c = [int(x) for x in coeffs]
    while c and c[-1] == 0: c.pop()
    if not c: return True, 'zero'
    a = 0
    while a < len(c) and c[a] == 0: a += 1
    q = c[a:]
    P = sp.Poly(q, t, domain=sp.ZZ)
    b = 0
    lin = sp.Poly(1 + t, t, domain=sp.ZZ)
    while True:
        qq, r = sp.div(P, lin, t)
        qq = sp.Poly(qq, t, domain=sp.ZZ)
        if r.is_zero:
            P = qq; b += 1
        else:
            break
    if P.degree() < 0: return True, 'zero'
    if P.degree() % 2 != 0: return False, str(sp.factor(P.as_expr()))
    cont = P.content()
    fl = sp.factor_list(P.as_expr())
    all_even = all(e % 2 == 0 for f, e in fl[1])
    is_sq_const = False
    if all_even:
        k = int(round(abs(cont) ** 0.5))
        is_sq_const = (k * k == abs(cont))
    if all_even and is_sq_const:
        return True, 'sq'
    return False, str(sp.factor(P.as_expr()))

'''
s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('patched')
