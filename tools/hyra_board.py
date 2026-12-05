# -*- coding: utf-8 -*-
"""hyra_board.py — Hyra2.0 / HyProver 工作流层：持久化队列 + 证据包 + 独立复核闸门。

移植自腾讯混元《Hyra 2.0：自动化科研的下一步》（2026-11-02）的六项机制：
三层角色、Review Worker（新上下文复核）、持久化任务队列、Research Board、
Books 三类知识、HyProver 的「猜想 → 证明 Worker → 独立复核 → 可信引理」链。
本工具只实现调度与证据链，不存放数学结论；数学结论唯一载体仍是
`随机图去环数.md` 的 R 块（AGENT.md §0.1）。

用法（全部子命令均可加 --board <路径> 指向临时台账）：
  python tools/hyra_board.py init
  python tools/hyra_board.py add --type proof --mission P1a --title "..." \
      --priority 1 --depends T0001 --resource cpu<=8 --wake-at 2026-11-05T09:00:00+00:00 \
      --claim-status PROOF_CANDIDATE
  python tools/hyra_board.py next [--mission P1a]
  python tools/hyra_board.py claim --id T0001 --owner worker-A
  python tools/hyra_board.py complete --id T0001 --evidence-file <json>
  python tools/hyra_board.py review --id T0001 --reviewer reviewer-B \
      --verdict support --fresh-context
  python tools/hyra_board.py promote --id T0001
  python tools/hyra_board.py books --kind verified --method "..." --reason "..." \
      --scope "..." --evidence-file <json> [--human-confirmed]
  python tools/hyra_board.py audit
  python tools/hyra_board.py selftest
  python tools/hyra_board.py show

证据包字段（complete 强制校验，缺一即拒绝）：
  git_head, script, command, artifact, raw_log, gate, independent, scope, failures
其中 script / artifact / raw_log 必须在工程根目录内真实存在；gate 必须含例数；
failures 必须是非负整数。git_head 缺省时由 `git rev-parse HEAD` 自动补齐。

写入协议：UTF-8 无 BOM、newline='\\n'、临时文件 + os.replace 原子替换；
写前比对台账 sha256 指纹，指纹不符即判定并发写者并拒绝（AGENT.md §0.5/§6.4）。
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import io
import json
import os
import subprocess
import sys
import tempfile

SCHEMA = "hyra-board/1.0"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_BOARD = os.path.join(ROOT, "logs", "hyra", "board.json")
SELFTEST_OUT = os.path.join(ROOT, "logs", "hyra", "selftest.json")

TASK_TYPES = ("conjecture", "lemma", "proof", "experiment", "review", "transport")
STATUS = ("open", "claimed", "done", "verified", "rejected", "blocked")
CLAIM_STATES = ("PROVED", "PROOF_CANDIDATE", "CONDITIONAL", "GAP", "FALSE",
                "COMPUTATIONALLY_VERIFIED", "HEURISTIC", "CONJECTURAL", "OPEN")
PROMOTABLE = ("PROOF_CANDIDATE",)
NON_PROMOTABLE = ("COMPUTATIONALLY_VERIFIED", "HEURISTIC", "CONJECTURAL",
                  "CONDITIONAL", "OPEN", "GAP", "FALSE")
VERDICTS = ("support", "narrow", "reject")
BOOK_KINDS = ("observation", "verified", "convention")
CORE_FIELDS = ("schema", "updated", "tasks", "books", "events")
PATH_FIELDS = ("script", "artifact", "raw_log")
EVIDENCE_FIELDS = ("git_head", "script", "command", "artifact", "raw_log",
                   "gate", "independent", "scope", "failures")


class BoardError(Exception):
    """可预期的拒绝（返回码 2），不是实现异常。"""


def now_iso() -> str:
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def parse_iso(s):
    if s is None or s == "":
        return None
    try:
        return dt.datetime.fromisoformat(s.replace("Z", "+00:00"))
    except (ValueError, AttributeError):
        raise BoardError("wake_at 不是合法 ISO 8601: %r" % (s,))


def payload_hash(d) -> str:
    core = {k: d[k] for k in CORE_FIELDS if k in d}
    raw = json.dumps(core, ensure_ascii=False, sort_keys=True,
                     separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def git_head(root):
    try:
        out = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root,
                             capture_output=True, text=True, timeout=10)
        return out.stdout.strip() if out.returncode == 0 else "UNVERIFIED"
    except Exception:
        return "UNVERIFIED"


def json_dump(obj) -> str:
    return json.dumps(obj, ensure_ascii=False, indent=1, sort_keys=False)


class Board:
    def __init__(self, path=DEFAULT_BOARD, root=ROOT):
        self.path = os.path.abspath(path)
        self.root = os.path.abspath(root)
        self.data = None
        self.disk_sha = None

    # ---------- 读写 ----------
    def fresh(self):
        self.data = {"schema": SCHEMA, "updated": now_iso(),
                     "tasks": [], "books": [], "events": [], "sha256": ""}
        return self

    def load(self):
        if not os.path.exists(self.path):
            raise BoardError("台账不存在，先运行 init: %s" % self.path)
        with io.open(self.path, encoding="utf-8", newline="") as f:
            d = json.load(f)
        if d.get("schema") != SCHEMA:
            raise BoardError("schema 不匹配: %r" % d.get("schema"))
        if d.get("sha256") != payload_hash(d):
            raise BoardError("台账 sha256 自校验失败：疑似外部写者整篇替换，只读处理")
        self.data, self.disk_sha = d, d["sha256"]
        return self

    def save(self):
        if os.path.exists(self.path):
            with io.open(self.path, encoding="utf-8", newline="") as f:
                on_disk = json.load(f).get("sha256")
            if on_disk != self.disk_sha:
                raise BoardError("并发写者：写前指纹比对失败（%s -> %s）" %
                                 (self.disk_sha, on_disk))
        self.data["updated"] = now_iso()
        self.data["sha256"] = payload_hash(self.data)
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        fd, tmp = tempfile.mkstemp(prefix=".hyra_", suffix=".json",
                                  dir=os.path.dirname(self.path))
        try:
            with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as f:
                f.write(json_dump(self.data) + "\n")
            os.replace(tmp, self.path)
        finally:
            if os.path.exists(tmp):
                os.unlink(tmp)
        self.disk_sha = self.data["sha256"]
        return self

    def event(self, event_kind, **kw):
        e = {"at": now_iso(), "kind": event_kind}
        e.update(kw)
        self.data["events"].append(e)

    # ---------- 基本查询 ----------
    def task(self, tid):
        for t in self.data["tasks"]:
            if t["id"] == tid:
                return t
        raise BoardError("任务不存在: %s" % tid)

    def next_id(self, prefix, key):
        n = 0
        for item in self.data[key]:
            tag = item.get("id", "")
            if tag.startswith(prefix) and tag[len(prefix):].isdigit():
                n = max(n, int(tag[len(prefix):]))
        return "%s%04d" % (prefix, n + 1)

    # ---------- 路径与证据 ----------
    def resolve_evidence_path(self, p):
        if not isinstance(p, str) or not p.strip():
            raise BoardError("证据路径为空")
        ap = os.path.abspath(p if os.path.isabs(p) else os.path.join(self.root, p))
        try:
            if os.path.commonpath([ap, self.root]) != self.root:
                raise BoardError("证据路径越出工程根目录: %s" % p)
        except ValueError:
            raise BoardError("证据路径跨盘符: %s" % p)
        if not os.path.isfile(ap):
            raise BoardError("证据文件不存在（禁伪造证据包）: %s" % p)
        return ap

    def validate_evidence(self, ev):
        if not isinstance(ev, dict):
            raise BoardError("证据包必须是 JSON 对象")
        # 文档约定 git_head 可缺省：必须先补齐再做字段完整性校验。
        if not ev.get("git_head"):
            ev["git_head"] = git_head(self.root)
        missing = [k for k in EVIDENCE_FIELDS
                   if k not in ev or ev[k] is None or ev[k] == ""]
        if missing:
            raise BoardError("证据包缺字段: %s" % ",".join(missing))
        if not isinstance(ev["failures"], int) or isinstance(ev["failures"], bool) \
                or ev["failures"] < 0:
            raise BoardError("failures 必须是非负整数（成功/超时/未完成三类计数口径）")
        if not any(ch.isdigit() for ch in str(ev["gate"])):
            raise BoardError("gate 必须含例数与口径")
        for k in PATH_FIELDS:
            vals = ev[k] if isinstance(ev[k], list) else [ev[k]]
            for v in vals:
                self.resolve_evidence_path(v)
        return ev

    # ---------- 命令 ----------
    def add_task(self, *, typ, mission, title, priority=5, depends=None,
                 resource="cpu<=8", wake_at=None, claim_status=None):
        if typ not in TASK_TYPES:
            raise BoardError("type 非法: %s" % typ)
        depends = depends or []
        for d in depends:
            self.task(d)
        parse_iso(wake_at)
        if claim_status is not None and claim_status not in CLAIM_STATES:
            raise BoardError("claim_status 非法: %s" % claim_status)
        t = {"id": self.next_id("T", "tasks"), "type": typ, "mission": mission,
             "title": title, "status": "open", "priority": int(priority),
             "depends": list(depends), "resource": resource, "wake_at": wake_at,
             "owner": None, "claim_status": claim_status, "evidence": None,
             "review": None, "narrower_claim": None,
             "created": now_iso(), "updated": now_iso()}
        self.data["tasks"].append(t)
        self.event("task_added", id=t["id"], type=typ, mission=mission)
        return t

    def ready(self, mission=None):
        now = dt.datetime.now(dt.timezone.utc)
        by_id = {t["id"]: t for t in self.data["tasks"]}
        out = []
        for t in self.data["tasks"]:
            if t["status"] != "open":
                continue
            if mission and t["mission"] != mission:
                continue
            if any(by_id[d]["status"] not in ("done", "verified")
                   for d in t["depends"] if d in by_id):
                continue
            w = parse_iso(t["wake_at"])
            if w is not None and w > now:
                continue
            out.append(t)
        return sorted(out, key=lambda x: (x["priority"], x["created"], x["id"]))

    def claim(self, tid, owner):
        t = self.task(tid)
        if t["status"] != "open":
            raise BoardError("只有 open 可 claim，当前 %s" % t["status"])
        if not owner:
            raise BoardError("owner 必填")
        t["status"], t["owner"], t["updated"] = "claimed", owner, now_iso()
        self.event("task_claimed", id=tid, owner=owner)
        return t

    def complete(self, tid, evidence):
        t = self.task(tid)
        if t["status"] != "claimed":
            raise BoardError("只有 claimed 可 complete，当前 %s" % t["status"])
        ev = self.validate_evidence(evidence)
        t["evidence"], t["status"], t["updated"] = ev, "done", now_iso()
        if t["claim_status"] is None:
            t["claim_status"] = "COMPUTATIONALLY_VERIFIED"
        self.event("task_completed", id=tid, evidence=ev)
        return t

    def review(self, tid, *, reviewer, verdict, fresh_context=False,
               narrower_claim=None, note=""):
        t = self.task(tid)
        if t["status"] not in ("done", "verified"):
            raise BoardError("只有已完成/已核验的任务可复核，当前 %s" % t["status"])
        if verdict not in VERDICTS:
            raise BoardError("verdict 必须是 support/narrow/reject")
        if not reviewer:
            raise BoardError("reviewer 必填")
        if reviewer == t["owner"]:
            raise BoardError("复核者不得等于执行者（自证偏差）")
        if not fresh_context:
            raise BoardError("复核必须在新上下文中进行（fresh_context=true）")
        if verdict == "narrow" and not narrower_claim:
            raise BoardError("narrow 必须写明 narrower_claim（收窄后的结论）")
        t["review"] = {"reviewer": reviewer, "verdict": verdict,
                       "fresh_context": bool(fresh_context),
                       "narrower_claim": narrower_claim if verdict == "narrow" else None,
                       "note": note, "at": now_iso()}
        if verdict == "support":
            t["status"] = "verified"
        elif verdict == "narrow":
            t["status"] = "done"
            t["claim_status"] = "GAP"
            t["narrower_claim"] = narrower_claim
        else:
            t["status"] = "rejected"
            t["claim_status"] = "FALSE"
        t["updated"] = now_iso()
        self.event("task_reviewed", id=tid, reviewer=reviewer, verdict=verdict)
        return t

    def promote(self, tid):
        t = self.task(tid)
        problems = self.audit()["problems"]
        blockers = [p for p in problems if tid in p or "依赖环" in p]
        reason = None
        if t["claim_status"] in NON_PROMOTABLE:
            reason = "%s 永不由流程闸门升级为 PROVED" % t["claim_status"]
        elif t["claim_status"] not in PROMOTABLE:
            reason = "claim_status 不是 PROOF_CANDIDATE: %r" % t["claim_status"]
        elif t["status"] != "verified":
            reason = "任务未经 support 复核（status=%s）" % t["status"]
        elif not t["review"] or t["review"]["verdict"] != "support":
            reason = "缺独立复核或复核结论非 support"
        elif not t["review"]["fresh_context"]:
            reason = "复核不是新上下文"
        elif t["review"]["reviewer"] == t["owner"]:
            reason = "复核者等于执行者"
        elif not t["evidence"]:
            reason = "缺证据包"
        elif blockers:
            reason = "audit 未通过: %s" % blockers[0]
        if reason:
            self.event("promote_denied", id=tid, reason=reason)
            self.save()
            raise BoardError("拒绝升级 %s: %s" % (tid, reason))
        t["claim_status"] = "PROVED"
        t["updated"] = now_iso()
        self.event("claim_promoted", id=tid, to="PROVED")
        self.save()
        return t

    def add_book(self, *, kind, method, reason, scope, evidence=None,
                 human_confirmed=False, independent=False):
        if kind not in BOOK_KINDS:
            raise BoardError("kind 必须是 observation/verified/convention")
        if not method or not reason or not scope:
            raise BoardError("Books 记录必须写作法、理由、适用条件")
        evidence = evidence or []
        if kind == "verified":
            if not evidence or not independent:
                raise BoardError("verified 必须附原始证据并标记独立复现")
        if kind == "convention" and not human_confirmed:
            raise BoardError("convention 影响全体行为，必须人类确认")
        b = {"id": self.next_id("B", "books"), "kind": kind, "method": method,
             "reason": reason, "scope": scope, "evidence": list(evidence),
             "independent": bool(independent), "human_confirmed": bool(human_confirmed),
             "at": now_iso()}
        self.data["books"].append(b)
        self.event("book_added", id=b["id"], kind=kind)
        return b

    def audit(self):
        problems, warnings = [], []
        by_id = {t["id"]: t for t in self.data["tasks"]}
        for t in self.data["tasks"]:
            tid = t["id"]
            if t["type"] not in TASK_TYPES:
                problems.append("%s: type 非法 %r" % (tid, t["type"]))
            if t["status"] not in STATUS:
                problems.append("%s: status 非法 %r" % (tid, t["status"]))
            for d in t["depends"]:
                if d not in by_id:
                    problems.append("%s: 依赖不存在 %s" % (tid, d))
            if t["status"] in ("done", "verified") and t["type"] != "review" \
                    and not t["evidence"]:
                problems.append("%s: 已完成但缺证据包" % tid)
            if t["claim_status"] == "PROVED":
                r = t["review"]
                if not r or r["verdict"] != "support" or not r["fresh_context"] \
                        or r["reviewer"] == t["owner"] or not t["evidence"]:
                    problems.append("%s: PROVED 缺独立新上下文复核或证据包" % tid)
            if t["review"] is not None:
                if not t["review"].get("fresh_context"):
                    problems.append("%s: 复核记录缺 fresh_context" % tid)
                if t["review"].get("reviewer") == t["owner"]:
                    problems.append("%s: 复核者等于执行者" % tid)
            parse_iso(t["wake_at"])
        # 依赖环（DFS 三色标记）
        color = {}

        def dfs(u):
            color[u] = 1
            for v in by_id[u]["depends"]:
                if v not in by_id:
                    continue
                if color.get(v, 0) == 1:
                    problems.append("依赖环: %s -> %s" % (u, v))
                elif color.get(v, 0) == 0:
                    dfs(v)
            color[u] = 2

        for k in by_id:
            if color.get(k, 0) == 0:
                dfs(k)
        for b in self.data["books"]:
            if b["kind"] not in BOOK_KINDS:
                problems.append("%s: Books kind 非法" % b["id"])
            if b["kind"] == "verified" and (not b["evidence"] or not b["independent"]):
                problems.append("%s: verified 缺独立复现证据" % b["id"])
            if b["kind"] == "convention" and not b["human_confirmed"]:
                problems.append("%s: convention 缺人类确认" % b["id"])
        # doc_guard 基线（只读诊断，不改基线）
        fp = os.path.join(self.root, "logs", "doc_fingerprint.json")
        doc = os.path.join(self.root, "随机图去环数.md")
        if os.path.exists(fp) and os.path.exists(doc):
            base = json.load(io.open(fp, encoding="utf-8"))
            txt = io.open(doc, encoding="utf-8", newline="").read()
            cur_bytes = len(txt.encode("utf-8"))
            if base.get("bytes") != cur_bytes:
                warnings.append("doc_guard 基线陈旧: %s B -> %s B（成功写入后须 record）"
                                % (base.get("bytes"), cur_bytes))
        return {"problems": problems, "warnings": warnings,
                "tasks": len(self.data["tasks"]),
                "books": len(self.data["books"]),
                "events": len(self.data["events"])}


# ---------------------------------------------------------------------------
# selftest：判别性实例（正例 + 反例/mutation），呼应在 AGENT.md §6.5 H5
# ---------------------------------------------------------------------------
def _mk_evidence(root, tag="case"):
    d = os.path.join(root, "logs", "hyra", "selftest_evidence", tag)
    os.makedirs(d, exist_ok=True)
    files = {}
    for name, ext, content in (("script", ".py", "# probe\n"),
                               ("artifact", ".json", "{\"ok\": true}\n"),
                               ("raw_log", ".log", "run ok\n")):
        p = os.path.join(d, name + ext)
        with io.open(p, "w", encoding="utf-8", newline="\n") as f:
            f.write(content)
        files[name] = os.path.relpath(p, root).replace("\\", "/")
    return {"git_head": "selftest-HEAD", "script": files["script"],
            "command": "python %s" % files["script"],
            "artifact": files["artifact"], "raw_log": files["raw_log"],
            "gate": "12 例（selftest 构造性实例）", "independent": "两独立实现对撞",
            "scope": "hyra_board 工作流层", "failures": 0}


def _expect_reject(fn, label, contains=""):
    try:
        fn()
    except BoardError as e:
        if contains and contains not in str(e):
            raise AssertionError("%s: 拒绝原因不符，期望含 %r，实为 %s"
                                 % (label, contains, e))
        return {"case": label, "outcome": "rejected_as_expected", "reason": str(e)}
    raise AssertionError("%s: 应当拒绝却通过" % label)


def _cv_case(b, tmp):
    """把已完成任务标成数值态，验证数值态永不经流程闸门升级。"""
    t = b["board"].task(b["id"])
    t["claim_status"] = "COMPUTATIONALLY_VERIFIED"
    b["complete"](b["id"], _mk_evidence(tmp, "cv"))
    b["promote"]("T0001")


def selftest():
    results = []
    tmp = tempfile.mkdtemp(prefix="hyra_selftest_")
    results.append(_happy_path(tmp, results))
    # 每个反例独立台账，避免相互污染
    cases = [
        ("promote 无复核被拒", lambda b: b["promote"]("T0001"), "拒绝升级", True),
        ("同人复核被拒", lambda b: b["review"]("T0001", reviewer="worker-A",
                                            verdict="support", fresh_context=True),
         "不得等于执行者", True),
        ("非新上下文复核被拒", lambda b: b["review"]("T0001", reviewer="reviewer-B",
                                                verdict="support", fresh_context=False),
         "新上下文", True),
        ("narrow 缺收窄结论被拒", lambda b: b["review"]("T0001", reviewer="reviewer-B",
                                                   verdict="narrow", fresh_context=True),
         "narrower_claim", True),
        ("缺证据字段完成被拒", lambda b: b["complete"]("T0001", {}),
         "证据包缺字段", False),
        ("伪造不存在的证据文件被拒", lambda b: b["complete"](
            "T0001", dict(_mk_evidence(tmp, "forged"), artifact="logs/hyra/NO_SUCH.json")),
         "证据文件不存在", False),
        ("COMPUTATIONALLY_VERIFIED 不可升级", lambda b: _cv_case(b, tmp),
         "永不由流程闸门升级", False),
        ("convention 缺人类确认被拒", lambda b: b["add_book"](
            kind="convention", method="m", reason="r", scope="s"),
         "必须人类确认", False),
        ("verified 缺独立复现被拒", lambda b: b["add_book"](
            kind="verified", method="m", reason="r", scope="s",
            evidence=["logs/x.json"]), "独立复现", False),
    ]
    for label, fn, contains, completed in cases:
        b = _fixture(tmp, label, completed=completed)
        results.append(_expect_reject(lambda: fn(b), label, contains))
    # narrow 后不可升级
    b = _fixture(tmp, "narrow", completed=True)
    b["review"]("T0001", reviewer="reviewer-B", verdict="narrow",
                fresh_context=True, narrower_claim="仅对 n<=6 成立")
    results.append(_expect_reject(lambda: b["promote"]("T0001"),
                                  "narrow 后不可升级", "拒绝升级"))
    # 依赖环审计
    b = Board(os.path.join(tmp, "cycle", "board.json"), root=tmp).fresh()
    t1 = b.add_task(typ="lemma", mission="P1a", title="a")
    t2 = b.add_task(typ="proof", mission="P1a", title="b", depends=[t1["id"]])
    t1["depends"] = [t2["id"]]
    b.save()
    aud = b.audit()
    assert any("依赖环" in p for p in aud["problems"]), "audit 未检出依赖环"
    results.append({"case": "依赖环被 audit 检出", "outcome": "detected",
                    "detail": [p for p in aud["problems"] if "依赖环" in p]})
    # wake_at 未来：跳过该任务但其他任务继续
    b = Board(os.path.join(tmp, "wake", "board.json"), root=tmp).fresh()
    future = (dt.datetime.now(dt.timezone.utc) + dt.timedelta(days=1)).isoformat()
    b.add_task(typ="experiment", mission="P1a", title="waiting",
               priority=1, wake_at=future)
    b.add_task(typ="experiment", mission="P1a", title="ready", priority=2)
    b.save()
    r = [t["title"] for t in b.ready()]
    assert r == ["ready"], "wake_at 未生效: %r" % r
    results.append({"case": "等待任务不阻塞其他任务", "outcome": "passed",
                    "ready": r})
    # 依赖未核验时后继不进入 ready
    b = Board(os.path.join(tmp, "dep", "board.json"), root=tmp).fresh()
    t1 = b.add_task(typ="lemma", mission="P1a", title="prereq")
    b.add_task(typ="proof", mission="P1a", title="successor", depends=[t1["id"]])
    b.save()
    assert [t["title"] for t in b.ready()] == ["prereq"]
    results.append({"case": "依赖未核验时后继被抑制", "outcome": "passed"})
    # 独立路径：CLI 复核正例台账的 audit 返回 0
    cli_board = os.path.join(tmp, "happy", "board.json")
    out = subprocess.run([sys.executable, os.path.abspath(__file__),
                          "--board", cli_board, "audit"],
                         cwd=ROOT, capture_output=True, text=True, timeout=60)
    assert out.returncode == 0, "CLI audit 失败: %s %s" % (out.stdout, out.stderr)
    results.append({"case": "CLI audit 独立路径", "outcome": "passed",
                    "exit": out.returncode})
    # 落盘（真实工程目录），供 R 块作门
    os.makedirs(os.path.dirname(SELFTEST_OUT), exist_ok=True)
    report = {"schema": "hyra-selftest/1.0", "at": now_iso(),
              "python": sys.version.split()[0], "cases": len(results),
              "rejected_as_expected": sum(1 for r in results
                                          if r["outcome"] == "rejected_as_expected"),
              "results": results}
    with io.open(SELFTEST_OUT, "w", encoding="utf-8", newline="\n") as f:
        f.write(json_dump(report) + "\n")
    return report


def _fixture(tmp, tag, completed=False):
    """构造一个已 claim 的任务；completed=True 时先附合法证据包完成。"""
    d = tempfile.mkdtemp(prefix="fx_", dir=tmp)
    b = Board(os.path.join(d, "board.json"), root=tmp).fresh()
    t = b.add_task(typ="proof", mission="P1a", title=tag,
                   claim_status="PROOF_CANDIDATE")
    b.claim(t["id"], "worker-A")
    if completed:
        b.complete(t["id"], _mk_evidence(tmp, "fx_" + os.path.basename(d)))
    b.save()
    return {"board": b, "id": t["id"],
            "complete": lambda tid, ev: (b.complete(tid, ev), b.save())[0],
            "review": lambda tid, **kw: (b.review(tid, **kw), b.save())[0],
            "promote": lambda tid: b.promote(tid),
            "add_book": lambda **kw: (b.add_book(**kw), b.save())[0]}


def _happy_path(tmp, results):
    path = os.path.join(tmp, "happy", "board.json")
    b = Board(path, root=tmp).fresh()
    t = b.add_task(typ="proof", mission="P1a", title="happy",
                   claim_status="PROOF_CANDIDATE")
    b.claim(t["id"], "worker-A")
    b.save()
    ev = _mk_evidence(tmp, "happy")
    ev.pop("git_head")  # 回归：git_head 缺省必须自动补齐，不得误判为缺字段
    b.complete(t["id"], ev)
    assert b.task(t["id"])["evidence"]["git_head"], "git_head 自动补齐失效"
    b.save()
    b.review(t["id"], reviewer="reviewer-B", verdict="support", fresh_context=True)
    b.save()
    b.promote(t["id"])
    assert b.task(t["id"])["claim_status"] == "PROVED"
    aud = b.audit()
    assert aud["problems"] == [], "正例 audit 不应有硬伤: %r" % aud["problems"]
    return {"case": "完整链 add-claim-complete-review-promote", "outcome": "passed",
            "final_state": b.task(t["id"])["claim_status"]}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _read_json_arg(value):
    if value is None:
        raise BoardError("缺 --evidence-file")
    if value.startswith("@"):
        value = value[1:]
    with io.open(value, encoding="utf-8") as f:
        return json.load(f)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Hyra2.0/HyProver 工作流台账")
    ap.add_argument("--board", default=DEFAULT_BOARD)
    sub = ap.add_subparsers(dest="cmd")

    sub.add_parser("init")
    p = sub.add_parser("add")
    p.add_argument("--type", required=True, choices=TASK_TYPES)
    p.add_argument("--mission", required=True)
    p.add_argument("--title", required=True)
    p.add_argument("--priority", type=int, default=5)
    p.add_argument("--depends", default="")
    p.add_argument("--resource", default="cpu<=8")
    p.add_argument("--wake-at", default=None)
    p.add_argument("--claim-status", choices=CLAIM_STATES, default=None)

    p = sub.add_parser("next")
    p.add_argument("--mission", default=None)
    p = sub.add_parser("claim")
    p.add_argument("--id", required=True)
    p.add_argument("--owner", required=True)
    p = sub.add_parser("complete")
    p.add_argument("--id", required=True)
    p.add_argument("--evidence-file", required=True)
    p = sub.add_parser("review")
    p.add_argument("--id", required=True)
    p.add_argument("--reviewer", required=True)
    p.add_argument("--verdict", required=True, choices=VERDICTS)
    p.add_argument("--fresh-context", action="store_true")
    p.add_argument("--narrower-claim", default=None)
    p.add_argument("--note", default="")
    p = sub.add_parser("promote")
    p.add_argument("--id", required=True)
    p = sub.add_parser("books")
    p.add_argument("--kind", required=True, choices=BOOK_KINDS)
    p.add_argument("--method", required=True)
    p.add_argument("--reason", required=True)
    p.add_argument("--scope", required=True)
    p.add_argument("--evidence-file", default=None)
    p.add_argument("--human-confirmed", action="store_true")
    p.add_argument("--independent", action="store_true")
    sub.add_parser("audit")
    sub.add_parser("selftest")
    sub.add_parser("show")

    args = ap.parse_args(argv)
    if args.cmd == "selftest":
        rep = selftest()
        print(json_dump({"cases": rep["cases"],
                         "rejected_as_expected": rep["rejected_as_expected"],
                         "path": SELFTEST_OUT}))
        return 0
    try:
        b = Board(args.board)
        if args.cmd == "init":
            if os.path.exists(b.path):
                raise BoardError("台账已存在，拒绝覆盖: %s" % b.path)
            b.fresh().save()
            out = {"initialized": b.path}
        else:
            b.load()
            if args.cmd == "add":
                out = b.add_task(typ=args.type, mission=args.mission,
                                 title=args.title, priority=args.priority,
                                 depends=[x for x in args.depends.split(",") if x],
                                 resource=args.resource, wake_at=args.wake_at,
                                 claim_status=args.claim_status)
                b.save()
            elif args.cmd == "next":
                out = [{"id": t["id"], "mission": t["mission"], "title": t["title"],
                        "priority": t["priority"], "type": t["type"]}
                       for t in b.ready(args.mission)]
            elif args.cmd == "claim":
                out = b.claim(args.id, args.owner)
                b.save()
            elif args.cmd == "complete":
                out = b.complete(args.id, _read_json_arg(args.evidence_file))
                b.save()
            elif args.cmd == "review":
                out = b.review(args.id, reviewer=args.reviewer,
                               verdict=args.verdict,
                               fresh_context=args.fresh_context,
                               narrower_claim=args.narrower_claim, note=args.note)
                b.save()
            elif args.cmd == "promote":
                out = b.promote(args.id)
            elif args.cmd == "books":
                ev = _read_json_arg(args.evidence_file) if args.evidence_file else []
                out = b.add_book(kind=args.kind, method=args.method,
                                 reason=args.reason, scope=args.scope,
                                 evidence=ev,
                                 human_confirmed=args.human_confirmed,
                                 independent=args.independent)
                b.save()
            elif args.cmd == "audit":
                out = b.audit()
                if out["problems"]:
                    print(json_dump(out))
                    return 2
            elif args.cmd == "show":
                out = {"tasks": b.data["tasks"], "books": b.data["books"],
                       "events": b.data["events"][-20:]}
            else:
                raise BoardError("未知命令: %r" % args.cmd)
        print(json_dump(out))
        return 0
    except BoardError as e:
        print(json_dump({"error": str(e)}))
        return 2


if __name__ == "__main__":
    sys.exit(main())
