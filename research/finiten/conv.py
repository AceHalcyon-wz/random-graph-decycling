"""Correct target-class convention for T.

T = Z_uv Z_vw + Z_uw Z_uv + Z_uw Z_vw + Z_uw Z_1 - Z_5 Z_1.
Each product counts ORDERED pairs (F in first class, G in second class).
So the positive target set is
   GOOD = {(uv,vw), (uw,uv), (uw,vw), (uw,1)}
and the negative class is (5,1).
"""
GOOD = {('uv', 'vw'), ('uw', 'uv'), ('uw', 'vw'), ('uw', '1')}
BAD = ('5', '1')
