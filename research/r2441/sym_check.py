# -*- coding: utf-8 -*-
"""R2441 符号核对: (1) 极化展开恒等式; (2) T_c=Q(z) 类恒等式; (3) 桥边退化."""
import sympy as sp

n, a, b, c, e = sp.symbols('n a b c e')
u = sp.symbols('u0:5')   # u = (n_u, a_u, b_u, c_u, e_u)
v = sp.symbols('v0:5')

Phi = sp.Matrix([
    [0, 0, 0, 1, -1],
    [0, 0, 1, 1, 0],
    [0, 1, 0, 1, 0],
    [1, 1, 1, 2, 0],
    [-1, 0, 0, 0, 0],
])

# (1) 极化展开
lhs = sp.expand((sp.Matrix(u).T * Phi * sp.Matrix(v))[0])
rhs = sp.expand((u[1] + u[3]) * (v[2] + v[3]) + (u[2] + u[3]) * (v[1] + v[3])
                + u[0] * (v[3] - v[4]) + v[0] * (u[3] - u[4]))
print("polar identity residual:", sp.simplify(lhs - rhs))

# (1b) 等价写法: (a+c)(b'+c') + (b+c)(a'+c') + n(c'-e') + n'(c-e)
print("polar identity alt residual:",
      sp.simplify(lhs - ((u[1] + u[3]) * (v[2] + v[3]) + (u[2] + u[3]) * (v[1] + v[3])
                         + u[0] * (v[3] - v[4]) + v[0] * (u[3] - u[4]))))

# (2) T_c = Z_{u≁v} Z_{v≁w} - Z_1 Z 展开后 = ab+ac+bc+c^2+cn-ne
Zu = n + b + c      # Z_{u≁v}
Zw = n + a + c      # Z_{v≁w}
Z1 = n
Z = n + a + b + c + e
Tc = sp.expand(Zu * Zw - Z1 * Z)
Q = sp.expand(a * b + a * c + b * c + c * c + c * n - n * e)
print("Tc - Q residual:", sp.expand(Tc - Q))

# (3) Q 的矩阵形式
print("z^T Phi z / 2 - Q:", sp.expand((sp.Matrix([n, a, b, c, e]).T * Phi *
                                       sp.Matrix([n, a, b, c, e]))[0] / 2 - Q))

# (4) 桥边退化: v = u (收缩等同删边) => B = z^T Phi z = 2Q
uu = sp.Matrix(u)
print("bridge cross term - 2Q:", sp.expand((uu.T * Phi * uu)[0] - 2 * Q.subs(
    {n: u[0], a: u[1], b: u[2], c: u[3], e: u[4]})))

# (5) 增量恒等式 Q(z+tY)-Q(z) = t z^T Phi Y + t^2 Q(Y)
t = sp.symbols('t')
Y = sp.symbols('Y0:5')
zv = sp.Matrix([n, a, b, c, e])
Yv = sp.Matrix(Y)
Qfun = lambda x: (x.T * Phi * x)[0] / 2
res = sp.expand(Qfun(zv + t * Yv) - Qfun(zv) - t * (zv.T * Phi * Yv)[0] - t**2 * Qfun(Yv))
print("increment identity residual:", sp.simplify(res))
