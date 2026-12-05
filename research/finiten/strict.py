"""Strict (correct) class convention.

T = Z_uv Z_vw + Z_uw Z_uv + Z_uw Z_vw + Z_uw Z_1 - Z_5 Z_1,
products count ordered pairs (F in first class, G in second class).
We work with the REVERSED pairing (bad = (1,5)), so
   GOOD_STRICT = {(vw,uv), (uv,uw), (vw,uw), (1,uw)}   (reverse of the positive terms)
   BAD_STRICT  = (1,5).
"""
GOOD_STRICT = {('vw', 'uv'), ('uv', 'uw'), ('vw', 'uw'), ('1', 'uw')}
