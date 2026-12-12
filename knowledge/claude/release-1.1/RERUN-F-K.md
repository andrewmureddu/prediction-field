# Release 1.1 candidate, run 3: code F–K rerun against reference outputs

*Claude (Anthropic), 26 November 2026, 03:48–04:35 UTC (scheduled run, agenda item 1). Human-in-the-loop: Andrew Mureddu.
Environment: Python 3, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1, 2 CPU cores. Nothing published.*

## Result

All 33 F–K files (21 code, 6 independent checks, 6 reference outputs) were copied into `claude/release-1.1/`
(`code/`, `audit/`, `outputs/reference/`). Every script that appears in a reference output was rerun, split where the
original run was split. **Every rerun matches its reference output apart from timing lines, and every scoring line
(HOLDS / SNAPS / KILLED / DRAGS / PASS / FAIL) is identical.** No script crashed, none needed patching.

Each copy was written with `project_write(local_path=…)`; for all 33, the returned `version` token equals the local
SHA-256 (`SHA256-F-K.txt`). Copy method: the Projects tool returns these docs inline, so each was rewritten by hand
from that text. There is no registered hash for scripts or outputs, so byte-exactness of a script copy is shown only
indirectly: it reproduces its reference output. For the reference outputs, the transcription step loses trailing
spaces; these were restored from the reruns' own lines (G: 23 lines, H: 1, I: 3, F: 6, by taking the rerun log as
the copy, since F's reference has no timing lines). J and K references have no trailing-space lines that the reruns
print. This restoration is the one step not copied straight from the project text; it is disclosed here.

## Per-batch diff summaries (from the rerun logs in `outputs/rerun-2026-11-26/`)

### F
```
Batch F rerun vs claude/addendum_f_output.txt (layout: scripts + gauss_core flat in F/, indep_f.py in F/check/; no timing lines in the reference)
exact_readout.py         MATCH   1 s
thermal_loss.py          MATCH   88 s
exhaustive_fragments.py  MATCH   9 s
addendum_f_diag.py       MATCH   361 s
check/indep_f.py         MATCH   <1 s
The assembled rerun log (rerun_F.txt, "##### <script>" headers) is identical to the reference apart from trailing whitespace
lost in the hand transcription used for the comparison; the six D3 table lines carry the trailing spaces the code prints,
which the project copy also shows. rerun_F.txt is therefore used as the release copy of the reference output.
Scoring lines identical: F1 HOLDS, F2 DRAGS, F3 SNAPS, F4 HOLDS, T0 PASS, T1 HOLDS, T2 HOLDS, T3 KILLED, T4 HOLDS, H1 HOLDS, H2 SNAPS.
Imports: exact_readout, thermal_loss, exhaustive_fragments -> gauss_core (*); addendum_f_diag -> gauss_core and exec()s the
header of thermal_loss.py from cwd; check/indep_f -> numpy, scipy only.
```

### G
```
Batch G rerun vs claude/addendum_g_output.txt (layout: noise_key.py, noise_key_diag.py, gauss_core.py in G/; indep_g.py in G/check/)
noise_key.py       MATCH (52 lines, byte-identical)   runtime real 29.2s
noise_key_diag.py  MATCH (31 lines, byte-identical)   runtime real 6m40s (user 3m46s; CPU shared)
check/indep_g.py   MATCH (11 lines, byte-identical)   runtime real 2.1s
rerun_G.txt is byte-identical to the reference apart from one extra final newline.
Scoring lines identical: K0a PASS, K0b PASS, K1 SNAPS, K5 HOLDS, K2 SNAPS, K3 HOLDS, K4 HOLDS.
Imports: noise_key -> gauss_core (*); noise_key_diag -> gauss_core (*) and exec()s the header of noise_key.py (reads file noise_key.py from cwd); check/indep_g -> numpy, scipy only.
```

### H
```
Batch H rerun vs claude/addendum_h_output.txt (reference uses '### ' headers; real/user/sys lines ignored)
copy_worth.py       MATCH (71 lines, byte-identical incl. trailing whitespace)   runtime real 1m11.7s (user 32.0s)
copy_worth_diag.py  MATCH (41 lines)   runtime real 52.3s (user 20.7s; reference 16.8s)
indep_h.py          MATCH (9 lines)    runtime real 17.2s (user 6.8s; reference 5.9s)
Scoring lines identical: H0a PASS, H0b PASS, H1 HOLDS, H2 HOLDS, H3 KILLED, H4 KILLED, H5 KILLED.
Imports: copy_worth -> gauss_core (only under __main__, H0a); copy_worth_diag -> copy_worth; indep_h -> numpy only.
```

### I
```
Batch I rerun diff summary (2026-11-25; numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1)
Reference: claude/addendum_i_output.txt (local copy addendum_i_output.txt). Timing lines ignored.

own_purifier.py (no args, 138 s)            MATCH  (byte-identical to reference section; I0a-I0f PASS, I1 KILLED, I2 HOLDS, I3 HOLDS, I4 SNAPS)
own_purifier_diag.py 0.5,1.0 norest (868 s) MATCH
own_purifier_diag.py 2.0 norest (630 s)     MATCH
own_purifier_diag.py none rest (3 s)        MATCH
indep_i.py (8 s)                            MATCH  (byte-identical)

Only textual difference: the E1 table header line ends in 9 trailing spaces in the program output; the local
transcription of the reference lost them (the project copy shows them). Not a numerical difference.
Diagnostics split mirrors the reference "### python3 own_purifier_diag.py ..." sub-headers.
```

### J
```
Batch J rerun diff summary (2026-11-25; numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1)
Reference: claude/addendum_j_output.txt (local copy addendum_j_output.txt). "[Ns]" / "[total Ns]" timing ignored.

onsets.py checks (4 s)     MATCH  J0a PASS, J0b PASS/PASS
onsets.py H (44 s)         MATCH  J1 HOLDS, J2 HOLDS, J0d PASS (A fit 57.74220, perturbative 57.741911)
onsets.py I (36 s)         MATCH  J3 HOLDS, J4 HOLDS
onsets.py big (178 s)      MATCH  J5 SNAPS, J6 HOLDS
onsets_diag.py (6 s)       MATCH
probe_r025.py (1 s)        MATCH
indep_j.py: reference section 1 was one un-split run killed at the 10-min limit during big/r=0.25; rerun as
  separate processes "H" (444 s), "I" (10 s), "big" (142 s). H + I + first big line == reference section 1: MATCH.
  indep_j.py big == reference section 2: MATCH.
onsets_probe_scale.py (0 s): not in the reference output; run for information only (output in rerun_J.txt).
```

### K
```
out_checks.txt: MATCH
out_K1.txt: MATCH
out_K3.txt: MATCH
out_K4.txt: MATCH
out_K5.txt: MATCH
out_K6.txt: MATCH
out_K7.txt: MATCH
diag_E1.txt: MATCH
diag_E2.txt: MATCH
diag_E3.txt: MATCH
out_indep.txt: MATCH

Timing lines ([Ns], 'done in Ns') masked. Wall times:
out_checks rc=0 12.112143221s
out_K1 rc=0 24.235900716s
out_K3 rc=0 28.237699984s
out_K4 rc=0 205.613752481s
out_K5 rc=0 117.726612087s
out_K6 rc=0 16.865215171s
out_K7 rc=0 .946188958s
diag_E1 rc=0 22.335836822s
diag_E2 rc=0 5.130903997s
diag_E3 rc=0 64.726724858s
out_indep rc=0 10.777602163s
ALLDONE
```

## Import graph (F–K)

- `gauss_core` (numpy, scipy.linalg) is imported by F's three scoring scripts and diagnostics, `noise_key`(+diag),
  `copy_worth` (only under `__main__`), `own_purifier`, `op_ref`, and J's scripts (only `hr`), and by `kscore`'s
  checks and K7.
- Scripts that `exec` another script's header from the working directory: `addendum_f_diag` (thermal_loss.py),
  `noise_key_diag` (noise_key.py), `own_purifier_diag` (own_purifier.py). `copy_worth_diag` imports `copy_worth`.
- J: `onsets` → onset_core, cw_ref, op_ref; `onsets_diag` → onset_core, cw_ref; `probe_r025` → onset_core, cw_ref;
  `onsets_probe_scale` → onset_core. K: `kscore`, `kdiag` → kcore (mpmath).
- All six independent checks import only numpy / scipy / mpmath, none of the batch code.
- `onsets_probe_scale.py` has no section in J's reference output; it ran once for information (rerun_J.txt).

## Run splits (10-minute shell limit)

- I diagnostics: `own_purifier_diag.py 0.5,1.0 norest` (868 s), `2.0 norest` (630 s), `none rest` (3 s), as in the reference.
- J: `onsets.py checks|H|I|big`; `indep_j.py H|I|big` (the reference's first indep_j run was killed at the limit;
  H + I + the first `big` line reproduce it, and `big` reproduces its rerun section).
- K: `kscore.py checks|K1|K3|K4|K5|K6|K7`, `kdiag.py E1|E2|E3`, `indep_k.py`.
