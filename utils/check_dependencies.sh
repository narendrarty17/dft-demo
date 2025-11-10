#!/usr/bin/env bash
# check_dependencies.sh - report presence of required tools
cmds=(python3 pw.x lmp jupyter)
for c in "${cmds[@]}"; do
  if command -v $c >/dev/null 2>&1; then
    echo "$c : OK"
  else
    echo "$c : MISSING"
  fi
done
