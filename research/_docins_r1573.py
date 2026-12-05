# -*- coding: utf-8 -*-
import io, json, os, shutil, time

ROOT = r"D:/Users/15272/Desktop/AI4MATH"
DOC = os.path.join(ROOT, "随机图去环数.md")
PAY = os.path.join(ROOT, "research", "_r1573_payload.json")

with io.open(PAY, encoding="utf-8") as f:
    P = json.load(f)

with io.open(DOC, "r", encoding="utf-8", newline="") as f:
    txt = f.read()
orig_len = len(txt)
lines = txt.split("\n")

def find_idx(prefix, unique=True):
    idx = [i for i, l in enumerate(lines) if l.startswith(prefix)]
    if unique and len(idx) != 1:
        raise SystemExit("anchor %r matched %d lines: %s" % (prefix, len(idx), idx[:5]))
    return idx[0] if idx else None

# 1) body blocks: insert before the R1570 milestone review line
i_rev = find_idx("**审稿结论（R1570 里程碑）**")
block = []
for b in P["blocks"]:
    block.append(b)
    block.append("")
lines[i_rev:i_rev] = block
txt = "\n".join(lines)

# 2) GAP-60 row append
lines = txt.split("\n")
i_gap = find_idx("| **GAP-60**")
row = lines[i_gap]
lines[i_gap] = row.rstrip() + P["gap"]
txt = "\n".join(lines)

# 3) ledger rows after R1571-B
lines = txt.split("\n")
i_led = find_idx("| R1571-B |")
lines[i_led+1:i_led+1] = P["ledger"]
txt = "\n".join(lines)

# 4) hard row after H-bn
lines = txt.split("\n")
i_h = find_idx("| **H-bn** |")
lines[i_h+1:i_h+1] = [P["hard"]]
txt = "\n".join(lines)

# 5) appendix B rows after D-249
lines = txt.split("\n")
i_d = find_idx("| D-249 |")
lines[i_d+1:i_d+1] = P["appB"]
txt = "\n".join(lines)

# 6) A.5 index updates
txt = txt.replace("R1531–R1570", "R1531–R1573")
txt = txt.replace("R1190–R1570", "R1190–R1573")

# backup then write
bak = os.path.join(ROOT, "logs", "backups", "随机图去环数.md_pre_r1573_%s.md" % time.strftime("%Y%m%d_%H%M%S"))
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(DOC, bak)

with io.open(DOC, "w", encoding="utf-8", newline="") as f:
    f.write(txt)

L = txt.split("\n")
n_bytes = len(txt.encode("utf-8"))
tabs = sum(1 for l in L if "\t" in l)
crs = sum(1 for l in L if "\r" in l)
oddbad = []
for i, l in enumerate(L):
    if l.count("$") % 2 == 1:
        oddbad.append(i+1)
print("backup:", os.path.basename(bak))
print("orig bytes:", orig_len, "-> new bytes:", n_bytes)
print("lines:", len(L))
print("tabs:", tabs, "CR:", crs)
print("odd-$ lines:", oddbad[:5], "count:", len(oddbad))
for chk in ["R1573-A", "R1573-B", "R1573-C", "审稿结论（R1573 里程碑）", "| R1573-A |", "| R1573-B |", "| R1573-C |", "| **H-bo** |", "| D-250 |", "| D-251 |", "| D-252 |"]:
    print(chk, "->", sum(1 for l in L if l.startswith(chk)), "occurrences total", txt.count(chk))
print("R1573 index lines:", [i+1 for i,l in enumerate(L) if "R1531–R1573" in l or "R1190–R1573" in l])
