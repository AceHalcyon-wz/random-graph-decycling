# -*- coding: utf-8 -*-
"""Atomic addendum to R2411-A: cluster-form gate reference (census pending)."""
import io, os, shutil, hashlib, datetime

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(ROOT, "随机图去环数.md")
raw = io.open(DOC, "rb").read()
txt = raw.decode("utf-8")
b_lines = txt.count("\n") + (0 if txt.endswith("\n") else 1)
b_bytes = len(raw)
b_sha = hashlib.sha256(raw).hexdigest()

bdir = os.path.join(ROOT, "logs", "backups")
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
bak = os.path.join(bdir, f"decycling_pre_R2411add_{stamp}.md")
shutil.copy2(DOC, bak)
assert hashlib.sha256(io.open(bak, "rb").read()).hexdigest() == b_sha

def rep(old, new, s):
    assert s.count(old) == 1, f"anchor not unique ({s.count(old)}): {old[:50]!r}"
    return s.replace(old, new)

vi = ("(vi) 不交簇形门（`COMPUTATIONALLY_VERIFIED`）：`research/r2411/cluster_form_check.py` 与 "
      "`decycling_results/finiten/r2411_cluster_form_check.json`，不交情形实例上 "
      "$C_j=\\sum_k(-1)^kD_k^{\\le j}$ 与 union-DP 逐项相等（2/2 不交实例；ER 短见证相交时该形不适用，与条件一致）。"
      "短自行车普查（队首①的 $s_{\\min}$、$W_{s_{\\min}}$ 有限 $n$ 定标）脚本 "
      "`research/r2411/short_bicycle_census.py` 已建、本轮因机时未完成，留待下轮。\n")
anchor = "门：`research/r2411/mobius_rate_localization.py`"
txt = rep(anchor, vi + anchor, txt)

gate_tail = "拒绝 6 错解（wrong sign／Abel 用 $c_j$／对偶错二项／telescope 移位／$j_0$ 无条件／上界 strict）。"
gate_new = ("拒绝 6 错解（wrong sign／Abel 用 $c_j$／对偶错二项／telescope 移位／$j_0$ 无条件／上界 strict）；"
            "不交簇形 2/2 见 `r2411_cluster_form_check.json`。")
txt = rep(gate_tail, gate_new, txt)

out = txt.encode("utf-8")
assert b"\r" not in out and b"\t" not in out and out.count(b"|") == 0
tmp = DOC + ".tmp"
io.open(tmp, "wb").write(out)
os.replace(tmp, DOC)
a_lines = txt.count("\n") + (0 if txt.endswith("\n") else 1)
print("delta", a_lines - b_lines, len(out) - b_bytes)
print("backup", os.path.basename(bak))