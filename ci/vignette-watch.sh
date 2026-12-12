#!/usr/bin/env bash
## Render each vignette on its own, with a time limit. When one runs past
## it, record every thread's backtrace of the inla processes still running,
## their command lines and model directories, then kill it and go on.
## Usage: ci/vignette-watch.sh <vignettes dir> <out dir> [limit seconds]
set -u
VDIR=$1
OUT=$2
LIMIT=${3:-300}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
WORK=$(mktemp -d)
cp -a "$VDIR"/. "$WORK"/
cd "$WORK"

printf '%-40s %8s  %s\n' vignette seconds result > "$OUT/summary.txt"
for f in *.Rmd; do
    name=${f%.Rmd}
    echo "== $name"
    t0=$(date +%s)
    setsid Rscript -e "tools::buildVignette('$f', tangle = FALSE)" \
        > "$OUT/$name.log" 2>&1 &
    pid=$!
    result=""
    while kill -0 "$pid" 2>/dev/null; do
        if [ $(( $(date +%s) - t0 )) -ge "$LIMIT" ]; then
            result="HUNG"
            d="$OUT/hang-$name"
            mkdir -p "$d"
            for p in $( { pgrep -s "$pid" -x inla; pgrep -s "$pid" -f 'bin/inla '; } | sort -u); do
                tr '\0' ' ' < /proc/$p/cmdline > "$d/cmdline-$p.txt"
                sudo gdb -p "$p" -batch -ex 'info threads' -ex 'thread apply all bt' \
                    > "$d/backtrace-$p.txt" 2>&1
                ## the model directory inla was given, so the hang can be rerun
                for a in $(tr '\0' '\n' < /proc/$p/cmdline); do
                    case "$a" in
                        *.ini) tar czf "$d/model-$p.tar.gz" -C "$(dirname "$(dirname "$a")")" \
                                   "$(basename "$(dirname "$a")")" 2>/dev/null ;;
                    esac
                done
            done
            kill -9 -- "-$pid" 2>/dev/null
            break
        fi
        sleep 1
    done
    wait "$pid" 2>/dev/null
    rc=$?
    [ -n "$result" ] || { [ "$rc" -eq 0 ] && result=ok || result="error $rc"; }
    printf '%-40s %8d  %s\n' "$name" $(( $(date +%s) - t0 )) "$result" | tee -a "$OUT/summary.txt"
done
echo
cat "$OUT/summary.txt"
