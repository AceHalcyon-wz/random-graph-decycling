# -*- coding: utf-8 -*-
"""Hyra2.0 工作流层的回归测试（与 tests/test_decycling.py 同风格）。

覆盖两类已修复缺陷：
  A. hyra_board 的证据包与状态升级闸门（含 git_head 缺省补齐）；
  B. verify_r18 的模块级写盘识别不得漏判一次性文档补丁脚本，
     也不得把函数体内的写调用误判为模块级执行。
"""
import importlib.util
import io
import json
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from tools import hyra_board as hb  # noqa: E402


def _load_verify_module():
    p = os.path.join(ROOT, "tools", "verify_r18.py")
    spec = importlib.util.spec_from_file_location("verify_r18_under_test", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _fresh_board(tmp):
    d = tempfile.mkdtemp(dir=tmp)
    b = hb.Board(os.path.join(d, "board.json"), root=d).fresh()
    return b, d


def _evidence(b, tag="t"):
    d = os.path.join(b.root, "ev", tag)
    os.makedirs(d, exist_ok=True)
    files = {}
    for name, ext in (("script", ".py"), ("artifact", ".json"), ("log", ".log")):
        p = os.path.join(d, name + ext)
        with io.open(p, "w", encoding="utf-8", newline="\n") as f:
            f.write("probe\n")
        files[name] = os.path.relpath(p, b.root).replace("\\", "/")
    return {"git_head": "TEST-HEAD", "script": files["script"],
            "command": "python %s" % files["script"],
            "artifact": files["artifact"], "raw_log": files["log"],
            "gate": "12 例", "independent": "两实现对撞", "scope": "回归测试",
            "failures": 0}


def _check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def test_selftest_report_is_reproducible():
    rep = hb.selftest()
    _check(rep["cases"] == 15, "判别性实例数变化: %r" % rep["cases"])
    _check(rep["rejected_as_expected"] == 10, "反例拒绝数变化")
    with io.open(hb.SELFTEST_OUT, encoding="utf-8") as f:
        on_disk = json.load(f)
    _check(on_disk["cases"] == rep["cases"], "落盘报告与返回值不一致")


def test_git_head_autofill():
    with tempfile.TemporaryDirectory() as tmp:
        b, _ = _fresh_board(tmp)
        t = b.add_task(typ="proof", mission="P1a", title="autofill",
                       claim_status="PROOF_CANDIDATE")
        b.claim(t["id"], "worker-A")
        ev = _evidence(b)
        ev.pop("git_head")
        b.complete(t["id"], ev)
        _check(bool(b.task(t["id"])["evidence"]["git_head"]),
               "git_head 缺省未自动补齐")


def test_promote_requires_independent_fresh_review():
    with tempfile.TemporaryDirectory() as tmp:
        b, _ = _fresh_board(tmp)
        t = b.add_task(typ="proof", mission="P1a", title="gate",
                       claim_status="PROOF_CANDIDATE")
        b.claim(t["id"], "worker-A")
        b.complete(t["id"], _evidence(b))
        try:
            b.promote(t["id"])
        except hb.BoardError:
            pass
        else:
            raise AssertionError("无复核的升级未被拒绝")
        b.review(t["id"], reviewer="reviewer-B", verdict="support",
                 fresh_context=True)
        b.promote(t["id"])
        _check(b.task(t["id"])["claim_status"] == "PROVED", "合法链未升 PROVED")


def test_forged_evidence_path_rejected():
    with tempfile.TemporaryDirectory() as tmp:
        b, _ = _fresh_board(tmp)
        t = b.add_task(typ="proof", mission="P1a", title="forgery")
        b.claim(t["id"], "worker-A")
        ev = _evidence(b)
        ev["artifact"] = "ev/NO_SUCH_ARTIFACT.json"
        try:
            b.complete(t["id"], ev)
        except hb.BoardError as e:
            _check("证据文件不存在" in str(e), "拒绝原因不符: %s" % e)
        else:
            raise AssertionError("伪造证据路径未被拒绝")


def test_verify_r18_write_risk_discrimination():
    m = _load_verify_module()
    risky = ["research/_docins_r1541.py",
             "research/finiten/_doc_update_r2140.py",
             "logs/notes/hyra_transport_closedform_20261104.py"]
    safe = ["tools/hyra_board.py", "tools/doc_guard.py",
            "decycling/graphthy/graphs.py", "pipelines/10_ensemble_check.py"]
    for rel in risky:
        _check(m.module_level_write_risk(os.path.join(ROOT, rel)),
               "漏判模块级写盘脚本: %s" % rel)
    for rel in safe:
        _check(not m.module_level_write_risk(os.path.join(ROOT, rel)),
               "误判只读模块: %s" % rel)


def test_verify_r18_doc_fingerprint_guard_stable():
    m = _load_verify_module()
    a, b = m.doc_fingerprint(), m.doc_fingerprint()
    _check(a == b, "无写盘时权威文档指纹不稳定")
    _check("随机图去环数.md" in a, "权威文档未纳入指纹护栏")


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print("PASS", fn.__name__)
    print("total", len(fns))
