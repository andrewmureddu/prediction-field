#!/usr/bin/env bash
# run_all_1.1.sh -- rerun every script of release 1.1 (batches F-Q) from the release tree.
#
# Usage (from the release root, the directory holding code/, audit/, outputs/, predictions/):
#     bash run_all_1.1.sh [--audit] [BATCH[:SECTION,SECTION...] ...]
#   BATCH    one of F G H I J K L M N O P Q (default: all twelve, in that order)
#   :SECTION optional comma-separated subset of that batch's section names (listed below), e.g. K:kscore_checks;
#            a subset run keeps the batch's earlier outputs and appends to its log
#   --audit  also run each selected batch's independent check(s) from audit/ (indep_<x>.py; for L also the
#            reconstructed step-size study)
#
# What it does
#   1. Verifies the frozen predictions: cd predictions && sha256sum -c ../PREDICTIONS-1.1.sha256 (stops on a
#      mismatch; skipped with a warning if predictions/ is absent).
#   2. For each batch X: recreates outputs/rerun/X/ as a staging directory, copies in exactly the code files the
#      batch needs (and their imports), cds there and runs every section with the argv of the original runs
#      (taken from the scripts' sys.argv handling and the rerun logs in outputs/rerun-2026-11-26/). Each section's
#      stdout+stderr goes to outputs/rerun/X/<section>.txt and is appended to outputs/rerun/rerun_X.txt after a
#      header line "##### <command>". Sections run one after another, one process at a time.
#   3. On a failing section (other than the expected one, see batch P) it prints the last 20 lines of that
#      section's output and exits non-zero.
#   It does no diffing: compare outputs/rerun/ with outputs/reference/ yourself, ignoring timing lines.
#
# Environment: Python 3.13, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1 (the versions of the 2026-11-26 reruns).
#   PYTHON=/path/to/python overrides the interpreter (default python3).
#   PYTHONUNBUFFERED=1 is set so that stdout and stderr interleave in program order (this matters for the
#   expected traceback of pdiag.py D3, which the reference prints after D3's last stdout line).
#
# Approximate wall times per batch, one process at a time (from RERUN-F-K.md / RERUN-L-Q.md and the rerun logs,
# shared 2-core machine; audits included in brackets):
#   F  ~8 min  [+ indep_f <1 s]          G  ~7 min  [+ indep_g 2 s]         H  ~2 min  [+ indep_h 17 s]
#   I  ~27 min [+ indep_i 8 s]           J  ~4.5 min [+ indep_j ~10 min]    K  ~8 min  [+ indep_k 11 s]
#   L  ~2 min  [+ indep_l 1 s, step-size study 2 s]                         M  ~2.5 min [+ indep_m 2 s]
#   N  ~45 min [+ indep_n 28 s]          O  ~7.5 min [+ indep_o 2 s]        P  ~7.5 min [+ indep_p 4 s]
#   Q  ~12.5 min [+ indep_q 2 s]
#   Total: about 2.5 h of CPU for all batches (2-3 h depending on the machine); --audit adds about 12 min.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
PY="${PYTHON:-python3}"
export PYTHONUNBUFFERED=1

AUDIT=0
declare -a REQ=()
for a in "$@"; do
    case "$a" in
        --audit) AUDIT=1 ;;
        -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 0 ;;
        *) REQ+=("$a") ;;
    esac
done
[ ${#REQ[@]} -eq 0 ] && REQ=(F G H I J K L M N O P Q)
for spec in "${REQ[@]}"; do
    case "${spec%%:*}" in
        F|G|H|I|J|K|L|M|N|O|P|Q) ;;
        *) echo "run_all_1.1.sh: unknown batch '${spec%%:*}' (expected one of F G H I J K L M N O P Q)" >&2; exit 2 ;;
    esac
done

for need in code audit; do
    [ -d "$ROOT/$need" ] || { echo "run_all_1.1.sh: $ROOT/$need not found; run from the release root" >&2; exit 2; }
done
"$PY" -c "import numpy, scipy, mpmath; print('python', __import__('sys').version.split()[0], '| numpy', numpy.__version__, '| scipy', scipy.__version__, '| mpmath', mpmath.__version__)"

# ------------------------------------------------------------------ helpers
B=""; STAGE=""; LOG=""; ONLY=""; NAMES=""; DRY=0   # DRY=1: only collect the batch's section names

begin() {   # begin BATCH file...   (file names relative to code/ or audit/)
    B="$1"; shift
    NAMES=""
    [ "$DRY" = 1 ] && return 0
    STAGE="$ROOT/outputs/rerun/$B"
    LOG="$ROOT/outputs/rerun/rerun_$B.txt"
    if [ -z "$ONLY" ]; then          # whole batch: fresh staging directory and log
        rm -rf "$STAGE"; mkdir -p "$STAGE"; : > "$LOG"
    else                             # section subset: keep earlier outputs, overwrite the selected sections
        mkdir -p "$STAGE"; touch "$LOG"
    fi
    local f
    for f in "$@"; do
        if [ -f "$ROOT/code/$f" ]; then cp "$ROOT/code/$f" "$STAGE/"
        elif [ -f "$ROOT/audit/$f" ]; then cp "$ROOT/audit/$f" "$STAGE/"
        else echo "run_all_1.1.sh: $f not found in code/ or audit/" >&2; exit 2; fi
    done
    echo "== batch $B (staging $STAGE)"
}

selected() {   # is section $1 in the batch's subset (if one was given)?
    [ -z "$ONLY" ] && return 0
    case ",$ONLY," in *",$1,"*) return 0 ;; esac
    return 1
}

_run() {   # _run EXPECT_FAIL NAME script args...
    local expect="$1" name="$2"; shift 2
    NAMES="$NAMES,$name"
    [ "$DRY" = 1 ] && return 0
    selected "$name" || return 0
    local out="$STAGE/$name.txt" cmd="$PY $*" rc=0 t0 t1
    echo "##### $cmd" >> "$LOG"
    printf '   %-28s %s ... ' "$name" "$cmd"
    t0=$(date +%s)
    if (cd "$STAGE" && "$PY" "$@") > "$out" 2>&1; then rc=0; else rc=$?; fi
    t1=$(date +%s)
    cat "$out" >> "$LOG"
    if [ "$rc" -ne 0 ]; then
        if [ "$expect" = 1 ]; then
            echo "exit $rc (expected) [$((t1 - t0)) s]"
            return 0
        fi
        echo "FAILED (exit $rc) [$((t1 - t0)) s]"
        echo "---- last 20 lines of $out ----" >&2
        tail -n 20 "$out" >&2
        exit "$rc"
    fi
    echo "ok [$((t1 - t0)) s]"
}
sec()   { _run 0 "$@"; }                                  # registered or diagnostic section
xfail() { _run 1 "$@"; }                                  # section the reference records as crashing
asec()  {                                                 # independent check, only with --audit
    if [ "$AUDIT" = 1 ]; then _run 0 "$@"; return 0; fi
    NAMES="$NAMES,$1"
    if [ "$DRY" = 0 ] && [ -n "$ONLY" ] && selected "$1"; then echo "   $1: independent check, skipped (add --audit to run it)"; fi
    return 0
}
check_names() {   # every section named in BATCH:SECTION,... must exist in that batch
    local s IFS=,
    for s in $ONLY; do
        case "$NAMES," in *",$s,"*) ;; *) echo "run_all_1.1.sh: batch $B has no section '$s' (sections:${NAMES//,/ })" >&2; exit 2 ;; esac
    done
}

# ------------------------------------------------------------------ 2. batches
batch_F() {   # ~8 min. exact_readout, thermal_loss, exhaustive_fragments -> gauss_core; addendum_f_diag execs the
              # header of thermal_loss.py read from the CWD.
    begin F gauss_core.py exact_readout.py thermal_loss.py exhaustive_fragments.py addendum_f_diag.py indep_f.py
    sec exact_readout        exact_readout.py           # ~2 s
    sec thermal_loss         thermal_loss.py            # ~90 s
    sec exhaustive_fragments exhaustive_fragments.py    # ~10 s
    sec addendum_f_diag      addendum_f_diag.py         # ~6 min
    asec indep_f             indep_f.py                 # <1 s
}

batch_G() {   # ~7 min. noise_key_diag execs the header of noise_key.py read from the CWD.
    begin G gauss_core.py noise_key.py noise_key_diag.py indep_g.py
    sec noise_key            noise_key.py               # ~30 s
    sec noise_key_diag       noise_key_diag.py          # ~4-7 min
    asec indep_g             indep_g.py                 # ~2 s
}

batch_H() {   # ~2 min. copy_worth -> gauss_core (only under __main__); copy_worth_diag imports copy_worth.
    begin H gauss_core.py copy_worth.py copy_worth_diag.py indep_h.py
    sec copy_worth           copy_worth.py              # ~70 s
    sec copy_worth_diag      copy_worth_diag.py         # ~50 s
    asec indep_h             indep_h.py                 # ~17 s
}

batch_I() {   # ~27 min. own_purifier_diag execs the header of own_purifier.py read from the CWD. The diagnostics are
              # split as in the reference (originally to stay under a 10-minute shell limit).
    begin I gauss_core.py own_purifier.py own_purifier_diag.py indep_i.py
    sec own_purifier               own_purifier.py                       # ~140 s
    sec own_purifier_diag_0.5_1.0  own_purifier_diag.py 0.5,1.0 norest   # ~870 s
    sec own_purifier_diag_2.0      own_purifier_diag.py 2.0 norest       # ~630 s
    sec own_purifier_diag_rest     own_purifier_diag.py none rest        # ~3 s
    asec indep_i                   indep_i.py                            # ~8 s
}

batch_J() {   # ~4.5 min (+ ~10 min with --audit). onsets -> onset_core, cw_ref, op_ref (-> gauss_core), gauss_core.hr;
              # onsets_diag -> onset_core, cw_ref, gauss_core; probe_r025 -> onset_core, cw_ref; onsets_probe_scale -> onset_core.
    begin J gauss_core.py onset_core.py onsets.py onsets_diag.py cw_ref.py op_ref.py probe_r025.py onsets_probe_scale.py indep_j.py
    sec onsets_checks        onsets.py checks           # ~4 s
    sec onsets_H             onsets.py H                # ~45 s
    sec onsets_I             onsets.py I                # ~35 s
    sec onsets_big           onsets.py big              # ~180 s
    sec onsets_diag          onsets_diag.py             # ~6 s
    sec probe_r025           probe_r025.py              # ~1 s
    # not in J's reference output; run for information only, as in the 2026-11-26 rerun
    sec onsets_probe_scale   onsets_probe_scale.py      # <1 s
    # the reference's first indep_j run was one process killed at the 10-minute limit; H + I + the first "big"
    # line reproduce it, and "big" reproduces its second section.
    asec indep_j_H           indep_j.py H               # ~440 s
    asec indep_j_I           indep_j.py I               # ~10 s
    asec indep_j_big         indep_j.py big             # ~140 s
}

batch_K() {   # ~8 min. kscore, kdiag -> kcore (mpmath); kscore checks and K7 also import gauss_core.
    begin K kcore.py kscore.py kdiag.py gauss_core.py indep_k.py
    sec kscore_checks        kscore.py checks           # ~12 s
    sec kscore_K1            kscore.py K1               # ~24 s
    sec kscore_K3            kscore.py K3               # ~28 s
    sec kscore_K4            kscore.py K4               # ~205 s
    sec kscore_K5            kscore.py K5               # ~118 s
    sec kscore_K6            kscore.py K6               # ~17 s
    sec kscore_K7            kscore.py K7               # ~1 s
    sec kdiag_E1             kdiag.py E1                # ~22 s
    sec kdiag_E2             kdiag.py E2                # ~5 s
    sec kdiag_E3             kdiag.py E3                # ~65 s
    asec indep_k             indep_k.py                 # ~11 s
}

batch_L() {   # ~2 min. lcore -> kcore; lscore, ldiag -> kcore, lcore. The step-size study execs the definitions of
              # indep_l.py read from the CWD, so indep_l.py is staged alongside it.
    begin L kcore.py lcore.py lscore.py ldiag.py indep_l.py stepsize_l_reconstructed.py
    sec lscore_checks        lscore.py checks           # ~5 s
    sec lscore_L12           lscore.py L12              # ~6 s
    sec lscore_L345          lscore.py L345             # ~31 s
    sec ldiag_E1             ldiag.py E1                # ~28 s
    sec ldiag_E2             ldiag.py E2                # ~16 s
    sec ldiag_E3             ldiag.py E3                # ~17 s
    sec ldiag_E3b            ldiag.py E3b               # ~8 s
    asec indep_l             indep_l.py                 # ~1 s
    # unregistered; reconstructed script (see RERUN-L-Q.md, Disclosures 1)
    asec stepsize_l          stepsize_l_reconstructed.py   # ~2 s
}

batch_M() {   # ~2.5 min. mcore -> kcore, lcore; mscore, mdiag -> kcore, lcore, mcore.
    begin M kcore.py lcore.py mcore.py mscore.py mdiag.py indep_m.py
    sec mscore_M0ab          mscore.py M0ab             # ~10 s
    sec mscore_M0c           mscore.py M0c              # ~18 s
    sec mscore_M0d           mscore.py M0d              # ~1 s
    sec mscore_M1            mscore.py M1               # ~16 s
    sec mscore_M23           mscore.py M23              # ~21 s
    sec mscore_M4            mscore.py M4               # ~2 s
    sec mscore_M5            mscore.py M5               # ~13 s
    sec mdiag_E1             mdiag.py E1                # ~67 s
    sec mdiag_E2             mdiag.py E2                # ~3 s
    sec mdiag_E3             mdiag.py E3                # ~8 s
    asec indep_m             indep_m.py                 # ~2 s
}

batch_N() {   # ~45 min. ncore -> kcore, lcore, mcore (+ numpy, scipy); nscore, ndiag -> kcore, lcore, mcore, ncore.
    begin N kcore.py lcore.py mcore.py ncore.py nscore.py ndiag.py indep_n.py
    sec nscore_N0            nscore.py N0                               # ~2 s
    sec nscore_N1a           nscore.py N1 0.01,0.03,0.1,0.3,1,3         # ~8 s
    sec nscore_N1b           nscore.py N1 10,30,100,300,1000            # ~7 s
    sec nscore_N2            nscore.py N2                               # ~600 s
    local kind nb y
    for kind in q hom bell het; do          # G <kind> <n> <y>; hom ~410-440 s each, the others ~7-14 s each
        for nb_y in "0.1 1" "1 1" "1 0.25" "10 1"; do
            read -r nb y <<< "$nb_y"
            sec "nscore_G_${kind}_${nb}_${y}" nscore.py G "$kind" "$nb" "$y"
        done
    done
    sec nscore_N5_1          nscore.py N5 1             # ~65 s
    sec nscore_N5_1.5        nscore.py N5 1.5           # ~68 s
    sec nscore_N5_3          nscore.py N5 3             # ~66 s
    asec indep_n             indep_n.py                 # ~28 s
    sec ndiag_D1             ndiag.py D1                # ~1 s
    sec ndiag_D2             ndiag.py D2                # ~3 s
    sec ndiag_D3             ndiag.py D3                # ~93 s
    sec ndiag_D4             ndiag.py D4                # ~4 s
}

batch_O() {   # ~7.5 min. oscore, odiag -> ocore (numpy, math).
    begin O ocore.py oscore.py odiag.py indep_o.py
    sec oscore               oscore.py                  # ~100 s
    sec odiag                odiag.py                   # ~350 s
    asec indep_o             indep_o.py                 # ~2 s
}

batch_P() {   # ~7.5 min. pscore, pscore_lib, pdiag2 -> ocore; pdiag -> ocore + pscore_lib.
    begin P ocore.py pscore.py pscore_lib.py pdiag.py pdiag2.py indep_p.py
    sec pscore               pscore.py                  # ~275 s
    # argv = n_x(0.01) printed by pscore (P2), as in the reference run
    asec indep_p             indep_p.py 0.034731        # ~4 s
    # EXPECTED FAILURE: pdiag.py stops in D3 with ZeroDivisionError (G_bell(0.0025) = 0), exactly as the
    # reference records; it is allowed to fail without stopping the run. The traceback names the script's absolute
    # path, so that line differs from the reference (/home/claude/p/pdiag.py). pdiag2.py redoes D3 (and D4).
    xfail pdiag              pdiag.py                   # ~140 s, exit 1
    sec pdiag2               pdiag2.py                  # ~30 s
}

batch_Q() {   # ~12.5 min. qcore -> ocore; qscore, qdiag -> ocore + qcore.
    begin Q ocore.py qcore.py qscore.py qdiag.py indep_q.py
    sec qscore_checks        qscore.py checks           # ~5 s
    sec qscore_q12           qscore.py q12              # ~2 s
    sec qscore_q3            qscore.py q3               # ~100 s
    sec qscore_q45           qscore.py q45              # ~8 s
    sec qdiag_d1             qdiag.py d1                # ~47 s
    sec qdiag_d2             qdiag.py d2                # ~12 s
    sec qdiag_d3             qdiag.py d3                # ~5 s
    sec qdiag_d4             qdiag.py d4                # ~360-460 s
    sec qdiag_d5             qdiag.py d5                # ~106 s
    asec indep_q             indep_q.py                 # ~2 s
}

# ------------------------------------------------------------------ main
for spec in "${REQ[@]}"; do              # validate BATCH:SECTION,... names before running anything
    X="${spec%%:*}"
    [ "$X" = "$spec" ] && continue
    ONLY="${spec#*:}"; DRY=1; "batch_$X"; check_names; DRY=0; ONLY=""
done

# 1. frozen predictions
if [ -d predictions ]; then
    echo "== checking predictions/ against PREDICTIONS-1.1.sha256"
    (cd predictions && sha256sum -c ../PREDICTIONS-1.1.sha256)
else
    echo "WARNING: predictions/ not found; skipping the sha256 check of the frozen predictions" >&2
fi

# 2. batches
mkdir -p "$ROOT/outputs/rerun"
T_ALL=$(date +%s)
for spec in "${REQ[@]}"; do
    X="${spec%%:*}"
    if [ "$X" = "$spec" ]; then ONLY=""; else ONLY="${spec#*:}"; fi
    TB=$(date +%s)
    "batch_$X"
    echo "== batch $X done in $(( $(date +%s) - TB )) s; log: outputs/rerun/rerun_$X.txt"
done
echo "== all requested batches done in $(( $(date +%s) - T_ALL )) s"
echo "Compare outputs/rerun/ with outputs/reference/ (and outputs/rerun-2026-11-26/), ignoring timing lines"
echo "such as [12s], (3s), 'done in ...', 'total ...s' and real/user/sys."
