#!/bin/bash
# extend_production.sh - make the production (step 7) of one or more systems LONGER by
# continuing it from its final state. Nothing is redone: the existing 1 ns stays as the
# first part of the trajectory and the new time is added after it.
#
# Usage (in WSL, from the "Projecte Turri" folder):
#   bash extend_production.sh                          # asks: how many ns, which systems, mode
#   bash extend_production.sh -t 9 -s all              # +9 ns on every system, one after another
#   bash extend_production.sh -t 4 -s ORG,N64 --parallel
#   bash extend_production.sh --resume -s all          # finish parts already planned, add none
#   bash extend_production.sh -t 9 -s ORG --dry-run    # show the plan, the estimate and the
#                                                      # first new .inp; writes nothing
# In the background (no prompts there, so give every option):
#   nohup bash extend_production.sh -t 9 -s all > extend.log 2>&1 &
#
# Options
#   -t, --time NS      extra production time in ns (decimals allowed, e.g. 2.5)
#   -s, --systems LIST comma list of ORG,T283,T323,N64,N192 or "all"
#   -c, --chunk NS     length of each part in ns (default 1). A crash only loses the part
#                      that was running.
#   --parallel         run the systems at the same time (default: one after another)
#   --threads N        CPU threads shared by the parallel runs (default 10)
#   --resume           do not add time; just run the parts that are planned but not finished
#   --dry-run          print what would happen, write nothing, run nothing
#
# How it works
#   The extension is split into parts step7.1_production, step7.2_production, ... in
#   each namd folder. Part k starts from the .coor/.vel/.xsc of part k-1 (part 1 from
#   step7_production), with `firsttimestep` set so the timestep keeps counting. The .inp
#   of a part is written from that folder's own step7_production.inp, so the temperature
#   copies keep their own temperature. The plan (one line "part steps") is kept in
#   extend_plan.txt, so running the command again after a crash continues where it
#   stopped (finished parts are skipped), and a new -t adds parts after the planned ones.
#   Each part's log is step7.k_production.log. Frames are saved every 2500 steps (5 ps),
#   as in the first ns, and Plots/run_analysis.py reads every finished part automatically.
#
# Sequential vs parallel
#   With one GPU, running systems in parallel splits the GPU and the CPU between them.
#   Usually the total time is about the same or LONGER, and the laptop runs hotter.
#   Sequential is the safe default; parallel is only worth it on a machine with spare
#   GPU capacity.

cd "$(dirname "$0")" || exit 1
ROOT="$(pwd)"

NAMD="${NAMD:-$HOME/namd/namd3}"
NAMD_OPTS="${NAMD_OPTS:-+p10 +devices 0}"     # as in run_namd.sh
STEPS_PER_NS=500000                            # timestep 2 fs

declare -A SYSTEMS=(
    [N64]="charmm-N-64/charmm-gui-9562164596/namd"
    [ORG]="charmm-ORG/charmm-gui-9562151784/namd"
    [N192]="charmm-N-192/charmm-gui-9562196952/namd"
    [T283]="charmm-ORG/charmm-gui-9562151784/namd-TEMP-283"
    [T323]="charmm-ORG/charmm-gui-9562151784/namd-TEMP-323"
    [COL]="charmm-Colesterol/charmm-gui-9603894252/namd"
)
ORDER=(N64 ORG N192 T283 T323 COL)

log() { echo "[$(date '+%F %T')] $*"; }
die() { log "ERROR: $*"; exit 1; }
finished() { [ -f "$1" ] && grep -q "^WallClock:" "$1" && ! grep -q "FATAL ERROR" "$1"; }

# ---------------------------------------------------------------- options
TIME_NS=""; SYS_LIST=""; CHUNK_NS=1; MODE=""; THREADS=10; RESUME=0; DRY=0
while [ $# -gt 0 ]; do
    case "$1" in
        -t|--time)    TIME_NS="$2"; shift 2 ;;
        -s|--systems) SYS_LIST="$2"; shift 2 ;;
        -c|--chunk)   CHUNK_NS="$2"; shift 2 ;;
        --parallel)   MODE=parallel; shift ;;
        --sequential) MODE=sequential; shift ;;
        --threads)    THREADS="$2"; shift 2 ;;
        --resume)     RESUME=1; shift ;;
        --dry-run)    DRY=1; shift ;;
        -h|--help)    sed -n '2,46p' "$0"; exit 0 ;;
        *) die "unknown option $1 (see --help)" ;;
    esac
done

ask() {   # ask "question" default -> answer (only when there is a terminal)
    local ans
    if [ -t 0 ]; then read -r -p "$1 " ans; echo "${ans:-$2}"; else echo "$2"; fi
}
is_number() { [[ "$1" =~ ^[0-9]*\.?[0-9]+$ ]]; }

if [ $RESUME -eq 0 ] && [ -z "$TIME_NS" ]; then
    TIME_NS=$(ask "Extra production time in ns (e.g. 9):" "")
    [ -n "$TIME_NS" ] || die "no time given (use -t NS; prompts need a terminal)"
fi
[ $RESUME -eq 1 ] || is_number "$TIME_NS" || die "time must be a positive number of ns, got '$TIME_NS'"
is_number "$CHUNK_NS" || die "chunk must be a positive number of ns, got '$CHUNK_NS'"

[ -n "$SYS_LIST" ] || SYS_LIST=$(ask "Systems (ORG,T283,T323,N64,N192,COL or all) [all]:" "all")
[ "$SYS_LIST" = "all" ] && SYS_LIST=$(IFS=,; echo "${ORDER[*]}")
IFS=, read -r -a SELECTED <<< "${SYS_LIST^^}"
for s in "${SELECTED[@]}"; do
    [ -n "${SYSTEMS[$s]}" ] || die "unknown system '$s' (known: ${ORDER[*]})"
done

if [ -z "$MODE" ]; then
    if [ ${#SELECTED[@]} -gt 1 ]; then
        m=$(ask "Run the systems one after another (s) or at the same time (p)? [s]:" "s")
        [[ "$m" =~ ^[pP] ]] && MODE=parallel || MODE=sequential
    else
        MODE=sequential
    fi
fi

[ $DRY -eq 1 ] || [ -x "$NAMD" ] || die "NAMD not found at $NAMD"

# ---------------------------------------------------------------- helpers
ns_to_steps() { awk -v ns="$1" -v k="$STEPS_PER_NS" 'BEGIN { printf "%d", ns * k + 0.5 }'; }

# Writes extend_plan.txt lines "k steps" for TIME_NS more ns, after the existing ones.
add_to_plan() {   # add_to_plan <plan-file> -> prints the new lines
    local plan=$1 total chunk last k left n
    total=$(ns_to_steps "$TIME_NS"); chunk=$(ns_to_steps "$CHUNK_NS")
    last=$( [ -f "$plan" ] && awk 'END { print $1 + 0 }' "$plan" || echo 0 )
    k=$last; left=$total
    while [ "$left" -gt 0 ]; do
        k=$((k + 1)); n=$(( left < chunk ? left : chunk )); left=$((left - n))
        echo "$k $n"
    done
}

part_name() { [ "$1" -eq 0 ] && echo "step7_production" || echo "step7.$1_production"; }
part_log()  { [ "$1" -eq 0 ] && echo "output.log"       || echo "step7.$1_production.log"; }
xsc_step()  { grep -v '^#' "$1" | head -n 1 | awk '{ print $1 }'; }

# make_inp <base.inp> <k> <first-step> <steps>  -> prints the .inp of part k
make_inp() {
    local prev; prev=$(part_name $(($2 - 1)))
    sed -E \
        -e "s/^outputName( +)[^;]*;/outputName\1$(part_name "$2");/" \
        -e "s/^set inputname( +)[^;]*;/set inputname\1$prev;/" \
        -e "/^firsttimestep/d" \
        -e "/^numsteps/d" \
        -e "s/^run( +)[0-9]+;.*/run\1$4;             # extension part $2 ($(awk -v s="$4" -v k="$STEPS_PER_NS" 'BEGIN{print s/k}') ns)/" \
        -e "/^set inputname/a firsttimestep           $3;              # continue the step count of $prev" \
        "$1"
}

estimate() {   # estimate <src> <steps> -> "about X h"
    local wall base
    wall=$(awk '/^WallClock:/ { print $2; exit }' "$1/output.log")
    base=$(awk '/^run / { print $2 + 0; exit }' "$1/step7_production.inp")
    [ -n "$wall" ] && [ -n "$base" ] && [ "$base" -gt 0 ] || { echo "unknown"; return; }
    awk -v w="$wall" -v b="$base" -v s="$2" 'BEGIN { printf "about %.1f h", w / b * s / 3600 }'
}

# ---------------------------------------------------------------- one system
extend_system() {   # extend_system <NAME>
    local name=$1 SRC PARENT TAG WORK_PARENT WORK plan k steps prev first name_k out
    SRC="$ROOT/${SYSTEMS[$name]}"
    [ -d "$SRC" ] || { log "[$name] folder not found: $SRC"; return 1; }
    if ! finished "$SRC/output.log"; then
        log "[$name] skipped: the first production (step 7, output.log) is not finished"
        return 1
    fi
    plan="$SRC/extend_plan.txt"

    if [ $RESUME -eq 0 ]; then
        local new; new=$(add_to_plan "$plan")
        if [ $DRY -eq 1 ]; then
            log "[$name] would add parts: $(echo "$new" | awk '{printf "%s(%s steps) ", $1, $2}')"
            log "[$name] estimated wall time: $(estimate "$SRC" "$(ns_to_steps "$TIME_NS")")"
            local k1 s1 xsc
            read -r k1 s1 <<< "$(echo "$new" | head -n 1)"
            xsc="$SRC/$(part_name $((k1 - 1))).xsc"
            if [ -f "$xsc" ]; then
                log "[$name] first new part would be $(part_name "$k1").inp; diff against step7_production.inp:"
                diff <(cat "$SRC/step7_production.inp") \
                     <(make_inp "$SRC/step7_production.inp" "$k1" "$(xsc_step "$xsc")" "$s1")
            else
                log "[$name] (part $k1 starts after part $((k1 - 1)) finishes; its .xsc is not there yet)"
            fi
            return 0
        fi
        echo "$new" >> "$plan"
    fi
    [ -s "$plan" ] || { log "[$name] nothing planned (use -t NS)"; return 0; }
    if [ $DRY -eq 1 ]; then log "[$name] planned parts:"; cat "$plan"; return 0; fi

    # Same WSL-disk copy as run_namd.sh (writing to /mnt/c can fail while Windows reads it).
    PARENT="$(dirname "$SRC")"
    TAG="$(basename "$(dirname "$PARENT")")_$(basename "$PARENT")_$(basename "$SRC")"
    WORK_PARENT="$HOME/namd-runs/$TAG"
    WORK="$WORK_PARENT/$(basename "$SRC")"
    log "[$name] ===== $SRC"
    log "[$name] plan: $(awk '{n++; s+=$2} END {printf "%d parts, %.2f ns", n, s/'$STEPS_PER_NS'}' "$plan"), estimated $(estimate "$SRC" "$(awk '{s+=$2} END{print s}' "$plan")") for all of it"
    rm -rf "$WORK_PARENT"; mkdir -p "$WORK_PARENT"
    rsync -a --exclude 'run_all.log' "$SRC"/ "$WORK"/ || { log "[$name] ERROR: copy failed"; return 1; }
    cd "$WORK" || return 1

    while read -r k steps; do
        [ -n "$k" ] || continue
        name_k=$(part_name "$k"); out=$(part_log "$k")
        if finished "$out"; then log "[$name] part $k already finished, skipping"; continue; fi
        prev=$(part_name $((k - 1)))
        [ -f "$prev.xsc" ] || { log "[$name] ERROR: $prev.xsc missing, cannot start part $k"; cd "$ROOT"; return 1; }
        first=$(xsc_step "$prev.xsc")
        make_inp step7_production.inp "$k" "$first" "$steps" > "$name_k.inp"
        log "[$name] starting part $k: steps $first -> $((first + steps))  ($name_k.inp -> $out)"
        "$NAMD" $NAMD_OPTS "$name_k.inp" > "$out" 2>&1
        if ! finished "$out"; then
            log "[$name] ERROR: part $k did not finish correctly. Check $out"
            grep -E "ERROR" "$out" | head -5
            rsync -a "$WORK"/ "$SRC"/
            cd "$ROOT"; return 1
        fi
        log "[$name] part $k finished. $(grep '^WallClock:' "$out")"
        rsync -a "$WORK"/ "$SRC"/ && log "[$name] results copied back" \
            || log "[$name] WARNING: could not copy back; results are in $WORK"
    done < "$plan"
    cd "$ROOT"
    log "[$name] done"
}

# ---------------------------------------------------------------- main
log "EXTEND START: systems ${SELECTED[*]}, $([ $RESUME -eq 1 ] && echo "resume only" || echo "+$TIME_NS ns in parts of $CHUNK_NS ns"), $MODE$([ $DRY -eq 1 ] && echo ", DRY RUN")"

if [ "$MODE" = "parallel" ] && [ ${#SELECTED[@]} -gt 1 ] && [ $DRY -eq 0 ]; then
    per=$(( THREADS / ${#SELECTED[@]} )); [ $per -ge 1 ] || per=1
    NAMD_OPTS="+p$per +devices 0"
    log "Parallel: ${#SELECTED[@]} runs with $per CPU threads each, all on GPU 0."
    log "WARNING: one GPU shared by ${#SELECTED[@]} runs is usually not faster than sequential, and runs hotter."
    declare -A PIDS
    for s in "${SELECTED[@]}"; do
        extend_system "$s" > "$ROOT/extend_$s.log" 2>&1 &
        PIDS[$s]=$!
        log "[$s] started (pid ${PIDS[$s]}), log: extend_$s.log"
    done
    failed=()
    for s in "${SELECTED[@]}"; do wait "${PIDS[$s]}" || failed+=("$s"); done
    [ ${#failed[@]} -eq 0 ] || { log "EXTEND FINISHED WITH ERRORS: ${failed[*]} (see extend_<system>.log)"; exit 1; }
else
    for s in "${SELECTED[@]}"; do
        extend_system "$s" || { [ $DRY -eq 1 ] || { log "EXTEND STOPPED: $s failed"; exit 1; }; }
    done
fi
log "EXTEND FINISHED$([ $DRY -eq 1 ] && echo " (dry run, nothing written)")"
