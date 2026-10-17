#!/usr/bin/env bash
# =============================================================================
# AI4MATH 无人值守续跑器（CodeBuddy CLI 非交互循环）
#
# 用途：让「随机图去环数」课题在 CLI 侧连续自跑（每轮迭代 = 一个新会话，
#       状态全在磁盘四份文档 + 落盘 JSON，故无需跨会话记忆）。
# 用法：bash tools/auto_loop.sh [每轮间隔秒数，默认 5]
#      前台运行；Ctrl-C 或关闭终端即停止。
# 日志：logs/auto_runs.log
#
# 注意（D-22 单写者规则）：运行期间请勿在 WorkBuddy 桌面端同时编辑本项目文档。
# =============================================================================
set -u

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT" || exit 1
mkdir -p logs
LOG="logs/auto_runs.log"

MODEL="${AI4MATH_CLI_MODEL:-deepseek-v4-flash}"   # 1M 上下文模型；可用环境变量覆盖
AUTOCOMPACT="${AI4MATH_CLI_AUTOCOMPACT:-1m}"

PROMPT='读取 AGENT.md，并全文载入 AGENT.md、随机图去环数.md、README.md、research/README.md 四份文档；按 AGENT.md §5 固定 5 步循环推进：从《随机图去环数.md》附录 A 最后一条轮次记录的下一轮继续（当前自 R789 起，目标 R1200）；每轮必须有一个实质产出（新引理/恒等式、界的严格化或改进、证明路线设计、或含反例/形式化障碍的明确排除），完成小规模验证并落盘 JSON，写入附录 A（6 行模板），同步受影响章节与 README/research/README；主攻按附录 A 顶部「续跑入口」的优先级（解析边界层分析 / M2 侧 swap 采样器精确 ILP / 上界全局重组 / 手稿化三件套）；不停顿、不汇报、不提问，回合末只写一行状态行；仅当需要用户提供信息/授权或外部资源阻塞时才停止。'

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
