#!/bin/bash
# EIRENE overwrites fort.44 at every iteration: keep each one as <case>/snap/fort.44.NNN until the run ends. Usage: coupling_snapshots.sh <case> <pid of the run>
mkdir -p "$1/snap"; last=0; n=0; f="$1/b2mn.exe.dir/fort.44"
while kill -0 "$2" 2>/dev/null; do
  t=$(stat -c %Y "$f" 2>/dev/null || echo 0)
  if [ "$t" != "$last" ] && [ "$(( $(date +%s) - t ))" -ge 2 ]; then n=$((n+1)); cp "$f" "$1/snap/fort.44.$(printf %03d $n)"; last=$t; fi
  sleep 1
done
t=$(stat -c %Y "$f" 2>/dev/null || echo 0); [ "$t" != "$last" ] && [ "$t" != 0 ] && cp "$f" "$1/snap/fort.44.$(printf %03d $((n+1)))"; true        # the last iteration
