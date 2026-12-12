# Release 1.1 candidate, run 4: code L–Q rerun against reference outputs

*Claude (Anthropic), 26 November 2026, 07:48–08:50 UTC (scheduled run, agenda item 1). Human-in-the-loop: Andrew Mureddu.
Environment: Python 3.13.18, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1, 2 CPU cores (one heavy process per core). Nothing published.*

## Result

All 38 L–Q files (19 code, 6 independent checks, 6 reference outputs, 6 rerun logs, plus one reconstructed snippet, below)
were written into `claude/release-1.1/`. Every script section that appears in a reference output was rerun with the
original arguments and splits. **Every rerun section matches its reference apart from timing lines, and every printed
number a verdict rests on is identical.** No code was patched. The one crash, `pdiag.py` D3 (`ZeroDivisionError`
because G(0.0025) = 0), is the crash the reference itself records, and is reproduced exactly; `pdiag2.py` covers D3,
as in the original.

Each copy was written with `project_write(local_path=…)`; for all 38 release files listed in `SHA256-L-Q.txt` the
returned version token equals the local SHA-256. As for F–K, scripts were rewritten by hand from the inline project
text, so byte-exactness is shown only indirectly, by reproduction. **No reference output needed trailing-space
restoration**: none of the L–Q programs prints a line with trailing spaces.

Combined with run 3: **all twelve batches F–Q reproduce from the code in the release tree.**

## Verdict lines

F–K print their verdicts (HOLDS / SNAPS …). L–Q mostly print criterion values and leave the verdict to the addendum.
Where verdict words are printed (M) they are identical; elsewhere the criterion lines are identical, and they give
the addenda's verdicts:

- L: L1–L5 criterion lines identical (0/0/0/1/4 per addendum L). No verdict words printed.
- M: M0a–M0d PASS; M1, M2, M3 HOLDS; M4, M5 KILLED (printed, identical).
- N: λ₁ < 0 at 55/55; N5 max_z lines −0.06472 / −0.08205 / −0.09365; N0 tolerance lines; all identical (4/0/0/0/1).
- O: n̄_× = 0.00343205; 10.7183; O4 −0.3413; O5 ratio −1 = +0.00000; O0b's 3% excess; identical (4/0/0/0/1).
- P: n̄_q0 = 0.086268; monotone True; ρ = 0.4026; p = 2.3512; q = 1.9574; identical (3/0/0/2/0).
- Q: 0.0191804; 0.536012, 2.03391; 0.0465908; G_hom(1, 0.005) = 3.940372e-02; identical (2/0/0/2/1).

So the release-1.1 scorecard (67 lines; 37 held, 0 split, 1 dragged, 11 snapped, 18 killed) is reproduced from the
release code for all twelve batches. **README note:** say that L–Q's verdicts are read from printed criterion values.

## Per-batch summaries (wall times on a shared CPU; reference times where recorded)

```
L  (lcore, lscore, ldiag, indep_l + kcore, flat; "######## out_*.txt" sections)
   lscore checks 5 s | L12 6 s | L345 31 s | ldiag E1 28 s | E2 16 s | E3 17 s | E3b 8 s | indep_l 1 s   all MATCH
   step-size study (unregistered) 2 s   MATCH, from a reconstructed snippet (see Disclosures)
M  mscore M0ab 10 s | M0c 18 s | M0d 1 s | M1 16 s | M23 21 s | M4 2 s | M5 13 s | mdiag E1 67 s | E2 3 s | E3 8 s | indep_m 2 s   all MATCH
N  N0 2 s | N1a 8 s | N1b 7 s | N2 600 s | G q ×4 11–14 s | G hom ×4 405–441 s | G bell ×4 11–13 s | G het ×4 7–8 s
   N5 r = 1, 1.5, 3: 65–68 s | indep_n 28 s | ndiag D1 1 s, D2 3 s, D3 93 s, D4 4 s   all 28 sections MATCH
O  oscore 97 s (ref 110) | odiag 348 s (ref 353) | indep_o 1.8 s   all MATCH
P  pscore 277 s (ref 269) | indep_p 0.034731 3.7 s | pdiag 144 s (MATCH apart from the traceback's file path; rerun
   from the reference's directory /home/claude/p/: exact MATCH, 138 s) | pdiag2 29 s   all MATCH
Q  qscore checks 4.5 s | q12 1.9 s | q3 98 s | q45 8.2 s | qdiag d1 47 s | d2 12 s | d3 5.3 s | d4 464 s (ref 364) | d5 106 s | indep_q 1.8 s   all MATCH
```

## Import graph (L–Q)

- L: `lcore` → kcore (mpmath); `lscore`, `ldiag` → kcore, lcore. M: `mcore` → kcore, lcore; `mscore`, `mdiag` → kcore,
  lcore, mcore. N: `ncore` → numpy, scipy (optimize, linalg.expm), kcore, lcore, mcore; `nscore`, `ndiag` → kcore, lcore,
  mcore, ncore. So K's `kcore.py` (already in `code/`, hash 8c65a1e9…, matching `SHA256-F-K.txt`) is a dependency of L–N.
- O: `oscore`, `odiag` → ocore (numpy, math). P: `pscore`, `pscore_lib`, `pdiag2` → ocore; `pdiag` → ocore + pscore_lib.
  Q: `qcore` → ocore; `qscore`, `qdiag` → ocore + qcore. The ocore copies used for O, P and Q are byte-identical.
- No L–Q script uses `gauss_core`, and none `exec`s another script.
- All six independent checks import only numpy / scipy, none of the batch code.

## Disclosures

1. **L's step-size study had no script.** L's reference ends with an "indep_l step-size study (unregistered)" section
   that no project script produces. It was reconstructed as `audit/stepsize_l_reconstructed.py` (execs the definitions
   of `indep_l.py`, then for h = 10⁻⁶…10⁻⁹ prints the bisected n̄_c at r = 0.5 and the slope at r = 1, n̄ = 0). With
   bisection tolerance 10⁻⁸ the slopes matched but n̄_c differed at the 10⁻⁸ level; with 10⁻⁹ all four lines match
   exactly. The tolerance was found by trial, not taken from a record. This section is unregistered and scores nothing.
2. **ocore.py transcription slip, caught before running.** The first hand copy mistyped the final `return dict(...)`
   line; it was corrected against the project text (`es=es`) before anything ran.
3. **pdiag path.** The traceback in `pdiag.py`'s output names the script's directory; matching it exactly needed a
   run from the original directory. Both runs are in `rerun_P.txt`.
4. **Layout.** L–N need `kcore.py` (and L–M's cores) alongside; P–Q need `ocore.py`. Run 5's `run_all_1.1.sh` should
   run each batch from a directory holding its imports (or from `code/` with `audit/` scripts copied in).
