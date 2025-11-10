#!/usr/bin/env bash
# simple logger helper
LOGFILE="../logs/project.log"
timestamp() { date -u +"%Y-%m-%dT%H:%M:%SZ"; }
log() {
  echo "$(timestamp) - $*" | tee -a "$LOGFILE"
}
