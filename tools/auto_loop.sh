#!/usr/bin/env bash
# =============================================================================
# AI4MATH 无人值守续跑器（CodeBuddy CLI 非交互循环）
#
# 用途：让「随机图去环数」课题在 CLI 侧连续自跑（每轮迭代 = 一个新会话，
#       状态全在磁盘四份文档 + logs/hyra/board.json + 落盘 JSON，故无需跨会话记忆）。
# 用法：bash tools/auto_loop.sh [每轮间隔秒数，默认 5]
#      前台运行；Ctrl-C 或关闭终端即停止。
# 日志：logs/auto_runs.log
#
# 注意（D-22 单写者规则）：运行期间请勿在 WorkBuddy 桌面端同时编辑本项目文档。
# 2026-11-04：旧 PROMPT 写死「自 R789 起、目标 R1200、附录 A 6 行模板」，
# 与现行 §0.2 五步、§0.0 唯一状态块、§10 工作流层冲突，已改为只读合约，
# 不再把轮次编号与废弃模板注入续跑会话。
# =============================================================================
set -u

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT" || exit 1
mkdir -p logs
LOG="logs/auto_runs.log"

MODEL="${AI4MATH_CLI_MODEL:-deepseek-v4-flash}"   # 1M 上下文模型；可用环境变量覆盖
AUTOCOMPACT="${AI4MATH_CLI_AUTOCOMPACT:-1m}"
PY="${AI4MATH_PYTHON:-C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe}"

"$PY" tools/hyra_board.py audit > logs/hyra/auto_audit.log 2>&1 || {
  echo "board audit 未通过，拒绝续跑；详见 logs/hyra/auto_audit.log" >> "$LOG"; exit 2; }

PROMPT='全文载入 AGENT.md、随机图去环数.md、README.md、research/README.md 四份文档；以数学文档 §0.0 为唯一前线，先运行 python tools/hyra_board.py next 与 audit 取队首任务。按 AGENT.md §10 的 T-1-2-3-R-1 循环推进：先写出显式问题转化映射并过 §3.1 KILL-GATE 与 §3.3 计算准入；每轮必须有一个可独立复核的实质产出（新引理/恒等式、界的严格化、证明路线设计、含反例或形式化障碍的明确排除），并附 §10.3 证据包（git HEAD、脚本、命令、落盘 JSON、原始日志、门例数与定义域、独立验证路径、适用域、未完成计数）。证明候选须经 §10.4 的新上下文 Review Worker 复核，未过闸门不得升 PROVED；证据包用 tools/hyra_board.py complete 登记，复核用 review，升级用 promote。写入严格按 §0.2 固定五步：追加 1 个 R 块、原位替换 §0.0、必要时改 §1/§10.2/§10.5、推翻旧结论时改正文并写 §11.2、报差分；成功后运行 tools/doc_guard.py record。不设第二前线文件、不写轮次叙述、不整篇重写、不改已判死路线。不停顿、不汇报、不提问，回合末只写一行状态行；任务等待结果或人工审批时轮转另一条弧；仅当外部资源阻塞或需要人类确认约定时才停止。'

i=0
echo "=== auto_loop start $(date '+%F %T') model=$MODEL autocompact=$AUTOCOMPACT ===" >> "$LOG"
while true; do
  i=$((i + 1))
  echo "" >> "$LOG"
  echo "=== iteration $i  $(date '+%F %T') ===" >> "$LOG"
  codebuddy -p --model "$MODEL" --autocompact "$AUTOCOMPACT" -y "$PROMPT" >> "$LOG" 2>&1
  echo "[iteration $i exit=$?  $(date '+%F %T')]" >> "$LOG"
  sleep "${1:-5}"
done
