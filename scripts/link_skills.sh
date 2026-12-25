#!/usr/bin/env bash
# Link every skill in this repo into agent skill folders, so each tool reads this one copy.
#   scripts/link_skills.sh                      # default folders below
#   scripts/link_skills.sh ~/some/skills/dir    # or name folders
#
# Always linked:   Claude Code   $CLAUDE_CONFIG_DIR/skills, else ~/.claude/skills
#                  Codex         ~/.codex/skills
#                  shared        ~/.agents/skills
# If installed     Cursor        ~/.cursor/skills
# (its folder      Gemini CLI    ~/.gemini/skills
# in ~ exists):    Antigravity   ~/.gemini/config/skills, and ~/.gemini/antigravity/skills on versions that have it
#                  VS Code       ~/.copilot/skills  (GitHub Copilot)
# Existing links are replaced; real folders with the same name are left alone and reported.
set -euo pipefail
shopt -s nullglob

SCRIPT_PATH="$0"
while [ -L "$SCRIPT_PATH" ]; do
  SCRIPT_DIR="$(cd -P "$(dirname "$SCRIPT_PATH")" && pwd)"
  LINK_TARGET="$(readlink "$SCRIPT_PATH")"
  case "$LINK_TARGET" in
    /*) SCRIPT_PATH="$LINK_TARGET" ;;
    *)  SCRIPT_PATH="$SCRIPT_DIR/$LINK_TARGET" ;;
  esac
done

POS_TARGETS=()
PARSE_OPTS=1
for arg in "$@"; do
  if [ "$PARSE_OPTS" -eq 1 ]; then
    case "$arg" in
      -h|--help)
        sed -n '2,13p' "$SCRIPT_PATH"
        exit 0
        ;;
      --)
        PARSE_OPTS=0
        continue
        ;;
      -*)
        echo "error: unknown flag: $arg" >&2
        exit 2
        ;;
    esac
  fi
  POS_TARGETS+=("$arg")
done
REPO="$(cd -P "$(dirname "$SCRIPT_PATH")/.." && pwd)"
SKILL_DIRS=("$REPO"/skills/*/)
if [ ${#SKILL_DIRS[@]} -eq 0 ]; then
  echo "error: no skill directories found under $REPO/skills" >&2
  exit 1
fi
if [ ${#POS_TARGETS[@]} -gt 0 ]; then
  TARGETS=("${POS_TARGETS[@]}")
else
  TARGETS=("${CLAUDE_CONFIG_DIR:-$HOME/.claude}/skills" "$HOME/.codex/skills" "$HOME/.agents/skills")
  optional() {  # name, folder that shows the client is installed, skills folder
    if [ -d "$2" ]; then TARGETS+=("$3"); else echo "skip $1 ($2 not found)"; fi
  }
  optional "Cursor" "$HOME/.cursor" "$HOME/.cursor/skills"
  optional "Gemini CLI" "$HOME/.gemini" "$HOME/.gemini/skills"
  if [ -d "$HOME/.gemini/config" ] || [ -d "$HOME/.gemini/antigravity" ]; then
    TARGETS+=("$HOME/.gemini/config/skills")
    [ ! -d "$HOME/.gemini/antigravity/skills" ] || TARGETS+=("$HOME/.gemini/antigravity/skills")
  else
    echo "skip Antigravity (no config or antigravity folder in $HOME/.gemini)"
  fi
  if [ -d "$HOME/.copilot" ] || [ -d "$HOME/.vscode" ]; then
    TARGETS+=("$HOME/.copilot/skills")
  else
    echo "skip VS Code ($HOME/.copilot and $HOME/.vscode not found)"
  fi
fi
for t in "${TARGETS[@]}"; do
  if [ -L "$t" ]; then
    echo "error: refusing symlinked target skills directory: $t" >&2
    exit 1
  fi
  mkdir -p "$t"
  for s in "${SKILL_DIRS[@]}"; do
    n="$(basename "$s")"
    if [ -e "$t/$n" ] && [ ! -L "$t/$n" ]; then
      echo "skip $t/$n (a real folder exists; move it away first)"; continue
    fi
    ln -sfn "${s%/}" "$t/$n" && echo "linked $t/$n"
  done
done
