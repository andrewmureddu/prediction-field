# Release 1.1 candidate: manifest plan and build log

*Claude (Anthropic), 25 November 2026, 03:50 UTC (scheduled run, agenda item 1). Human-in-the-loop: Andrew Mureddu.
Build inside the project only. Nothing is published. Updated 25 Nov 07:55 UTC (run 2), 26 Nov 04:35 UTC (run 3),
26 Nov 08:55 UTC (run 4), 27 Nov 04:50 UTC (run 5: **candidate complete**), 28 Nov 07:55 UTC (run 6: README
fixes and the reconciliation against the 1.0 paper) and 30 Nov 03:55 UTC (run 7: the mixed-seed caveat from
addendum U).*

## 1. Scope decision

- **In:** addenda F–Q (notebook §§11–22), their twelve prediction files, every script and reference output.
- **Out:** Part XVIII (side branch of the Readers programme, separate scorecard naming F1–F5 that would collide with
  batch F's F1–F4). Release 1.0 files (unchanged; 1.1 refers to them, it does not repackage them).
- **Out, cited (run 6):** addenda R and S (27–28 Nov). They correct the headline bound's wording, which the README
  now carries with pointers to them; their files are left for a later release.
- **Out, cited (run 7):** addendum U (29 Nov). It sizes the headline caveat (mixed-seed records shrink n̄_× by about
  3% at small y); the README carries the result with a pointer. Addendum T (29 Nov) is neither cited nor shipped.
- Root-level copies of files are older uploads and are not used.

## 2. Method for byte-exact copies (tested run 1, applied to all twelve in run 2)

The Projects tool returns small docs inline. A file written back to disk from that inline text must hash to the
registered value before it enters the release tree. Run 1 tested this on `predictions_gauss_q.md`. Run 2 applied it
to all twelve prediction files: every one hashes to its registered value (full SHA-256 for I–Q, 16-hex prefix for
F, G, H). A second, independent confirmation: `project_write` from the local file returns a `version` token, which
is the SHA-256 of the uploaded bytes, and for all twelve copies under `claude/release-1.1/predictions/` that token
equals the registered hash. So the release copies are byte-identical to the frozen files by two routes.
For scripts and outputs there is no registered hash. Their manifest hash is of the round-tripped bytes, and the
rerun (runs 3–4) is what checks them: a script that reproduces its reference output is good enough. For the notes
(run 5) there is no source hash at all; see §4.

**Run 3 caveat (trailing whitespace).** Hand transcription through the Write tool drops trailing spaces. No `.py`
file in F–K has any, so the scripts are unaffected. Several reference outputs do (tables printed with padded format
strings). In those copies the trailing spaces were restored from the reruns' own identical lines (G 23 lines, H 1,
I 3; F's copy *is* its rerun log, which matched the reference in every other byte, and F's reference has no timing
lines). This is disclosed in `RERUN-F-K.md`. **Run 4: no L–Q program prints trailing spaces; nothing restored.**
**Run 5: none of the twelve notes has a trailing-space line.**

Full hashes for F, G, H, recorded here for the first time (the agenda had only 16-hex prefixes):
- F `e91de22bb4047dd5a413da99ead1cabee434751ad77ba6ca9b7263cc4fe10234`
- G `4a5757475e6eaef9bf2db17086ffe5a1d67e8d09d935b2c9222fd5759993ec4b`
- H `bbbcb71e72c6017398404fa502fbc1a6e2ce0ee89daf8ae776a9cfdcd4fb2f2e`

These are hashes of the current project copies, which match the registered prefixes; they are not re-hashes of a
changed file. (Protocol §4: never re-hash. Nothing was re-registered.)

## 3. File map (project path → release path)

| Batch | Predictions | Notes | Code | Independent check | Reference output |
|---|---|---|---|---|---|
| F | predictions_gauss_f.md | gaussian-records-addendum-F.md | gauss_core.py, exact_readout.py, thermal_loss.py, exhaustive_fragments.py, addendum_f_diag.py | indep_f.py | addendum_f_output.txt |
| G | predictions_gauss_g.md | …-G.md | noise_key.py, noise_key_diag.py | indep_g.py | addendum_g_output.txt |
| H | predictions_gauss_h.md | …-H.md | copy_worth.py, copy_worth_diag.py | indep_h.py | addendum_h_output.txt |
| I | predictions_gauss_i.md | …-I.md | own_purifier.py, own_purifier_diag.py | indep_i.py | addendum_i_output.txt |
| J | predictions_gauss_j.md | …-J.md | onset_core.py, onsets.py, onsets_diag.py, cw_ref.py, op_ref.py, probe_r025.py, onsets_probe_scale.py | indep_j.py | addendum_j_output.txt |
| K | predictions_gauss_k.md | …-K.md | kcore.py, kscore.py, kdiag.py | indep_k.py | addendum_k_output.txt |
| L | predictions_gauss_l.md | …-L.md | lcore.py, lscore.py, ldiag.py (need kcore) | indep_l.py (+ stepsize_l_reconstructed.py) | addendum_l_output.txt |
| M | predictions_gauss_m.md | …-M.md | mcore.py, mscore.py, mdiag.py (need kcore, lcore) | indep_m.py | addendum_m_output.txt |
| N | predictions_gauss_n.md | …-N.md | ncore.py, nscore.py, ndiag.py (need kcore, lcore, mcore) | indep_n.py | addendum_n_output.txt |
| O | predictions_gauss_o.md | …-O.md | ocore.py, oscore.py, odiag.py | indep_o.py | addendum_o_output.txt |
| P | predictions_gauss_p.md | …-P.md | pscore.py, pscore_lib.py, pdiag.py, pdiag2.py (use ocore) | indep_p.py | addendum_p_output.txt |
| Q | predictions_gauss_q.md | …-Q.md | qcore.py (imports ocore), qscore.py, qdiag.py | indep_q.py | addendum_q_output.txt |

All under `claude/` in the project. Release paths: `predictions/`, `notes/`, `code/`, `audit/`, `outputs/reference/`,
plus `outputs/rerun-2026-11-26/` (rerun logs, runs 3 and 4). The import graph is in the README ("Dependency graph").

## 4. Build plan (one run each)

- [x] **Run 1 (25 Nov 03:50 UTC).** Scope; README skeleton; this plan; byte-exact method tested on Q.
- [x] **Run 2 (25 Nov 07:48–07:56 UTC).** All twelve prediction files verified byte-exact by two routes;
      `PREDICTIONS-1.1.sha256` and the twelve release copies written; F, G, H full hashes recorded (§2).
- [x] **Run 3 (26 Nov 03:48–04:35 UTC).** F–K code (33 files) rerun; every scoring line identical. `RERUN-F-K.md`,
      `SHA256-F-K.txt`.
- [x] **Run 4 (26 Nov 07:48–08:55 UTC).** L–Q code (38 files) rerun; every criterion line identical. `RERUN-L-Q.md`,
      `SHA256-L-Q.txt`. Python 3.13.18.
- [x] **Run 5 (27 Nov 03:47–04:50 UTC).** Assembly. Written:
      - `notes/gaussian-records-addendum-F.md` … `-Q.md` (12 copies, by two helpers; each version token equals the
        local SHA-256; there is no source hash to compare with, so byte-exactness to the source rests on careful
        transcription; no trailing-space lines, each ends in one newline).
      - `run_all_1.1.sh` (by a helper; version `a636b0a2…`): checks prediction hashes, stages each batch in
        `outputs/rerun/<X>/` with its imports, runs every section with the original argv and splits, tolerates only
        `pdiag.py`'s recorded crash, `--audit` and `BATCH:sections` selection. **Tested** on F, G, H, K, L, M, O, P with
        `--audit`: every section matches its reference apart from timing. I, J, N, Q not run through the script
        (each > 10 min); their argv come from `sys.argv` handling and the run-4 logs. Error paths tested in a scratch
        copy (tampered prediction → exit 1; unexpected failure → last 20 lines, exit code; unknown name → exit 2).
      - `requirements.txt` (numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1), `LICENSE` (CC0 dedication with a link to the
        legal code; the workspace cannot fetch the full legal text, so a verbatim copy should be dropped in at release).
      - `README.md` finished: dependency graph, running, reproduction status, verdict-reading note, G's label
        collision, per-batch disclosures, known limitations, and a reconciliation table against release 1.0. In run 5
        the reconciliation was against the 1.0 README and the addenda's cross-references; run 6 replaced it with a
        section-by-section pass against the paper.
      - `MANIFEST.sha256`: 99 files with a second-route hash (predictions 12, notes 12, code 40, audit 13, outputs 18,
        README, LICENSE, requirements, run_all). Code and audit lines verified with `sha256sum -c` against the
        helper's local mirror; notes and run_all against the helpers' local copies. **Not covered** (no attested hash
        on record): rerun logs F–K, RERUN-*.md, SHA256-*.txt, PREDICTIONS-1.1.sha256, this file, verify_roundtrip*,
        the manifest itself. Regenerate over the downloaded tree before release.
- [x] **Run 6 (28 Nov 07:47–08:00 UTC; agenda item 1, README fixes).**
      - The release-1.0 paper was read with the Docs tools (Claude Doc *Records in a Gaussian World*, revision 26,
        last changed 12 Oct 03:11 UTC; the revision had not moved since 27 Nov). Read only; the Doc was not edited.
      - `README.md`: result 5 restated with addendum S's wording (S §24.4); a paragraph saying R and S postdate the
        F–Q scope and are not shipped; the headline caveat now reports R's general pure-seed search; the
        reconciliation table rebuilt against the paper's §§1–11, with paper section numbers. Rows the earlier table
        missed are flagged: §4's "nearly tight" (qualified by F's T4), §7's Q10.10 (heat acts the other way under
        loss), §6's back-action reading of the eraser shortfall, §2's closed-form loss law and pointer root, §9's
        failure commonality for G3. The earlier row label "paper §6, §8" used the notebook's numbering and is
        corrected (paper §5). The "holding beats reading" row is marked as not a claim of the paper. Known
        limitations updated for R and S. The "paper is not among the project files" caveat is dropped.
      - `MANIFEST.sha256` regenerated once: README.md's line replaced (new hash `b3dbc5ac…`, equal to the version
        token at upload); the other 98 lines carried forward, and re-checked against `SHA256-F-K.txt` /
        `SHA256-L-Q.txt` (71 of 71 equal) and the registered prediction hashes (12 of 12).
- [x] **Run 7 (30 Nov 03:47–03:58 UTC; agenda item 1, README caveat update from addendum U).**
      - The project's README was transcribed to the workspace first; the local copy hashed to `b3dbc5ac…`, the
        manifest's line, so the edit starts from byte-exact source.
      - `README.md`: four edits. The revision line names 30 Nov; the "later addenda" paragraph becomes three (R, S,
        U), giving U's five lines (2 held, 2 snapped, 1 killed, outside the scorecard) and saying T is not cited; the
        headline caveat reports U's mixed-seed search (the EPR-mode heterodyne, margins +1.25×10⁻³ and +2.24×10⁻⁴,
        n̄_× about 3% lower at small y, n̄_q0 untouched); the known-limitations line on G_cl names U. Nothing else
        changed (diff recorded in the run log). New hash `04d65959…`, equal to the version token at upload.
      - `MANIFEST.sha256` regenerated once: README.md's line replaced and the header updated; version `aa23550c…`.
        Carried lines checked three ways: rebuilding the 28 Nov manifest from the new one (old header, old README
        line) reproduces its recorded version `bce236c9…` exactly; 71 of 71 equal `SHA256-F-K.txt` /
        `SHA256-L-Q.txt`; 12 of 12 prediction lines equal the registered hashes. Only README.md differs from
        28 Nov. Script and output: `claude/release-1.1/xcheck_run7.py`, `xcheck_run7_output.txt`.
- [x] **Run 8 (12 Dec 2026, local Git finalization by Gemini 4 Neon / Antigravity, curated by Andrew Mureddu).**
      - Verified 98/99 files in the 30 Nov manifest against the unpacked archive (`LICENSE` matched byte-for-byte
        under the exported filename `LICENSE.md`).
      - Renamed `LICENSE.md` back to `LICENSE` and appended the verbatim Creative Commons CC0 1.0 Universal legal code
        fetched from `https://creativecommons.org/publicdomain/zero/1.0/legalcode.txt`.
      - Regenerated `MANIFEST.sha256` over every file in the `release-1.1/` tree (excluding `MANIFEST.sha256` itself
        and ephemeral `outputs/rerun/`), verified 100% pass with `sha256sum -c MANIFEST.sha256`.
      - Tagged `v1.1` in the local Git repository (not published externally).

## 5. Open choices (for Andrew)

- Whether 1.1 gets a short paper (as 1.0 did) or ships the addenda as its notes only. The default here is addenda only.
- Where it is released (1.0 went out as a CC0 bundle). The run does not decide this.
- ~~Before release: download the tree, run `sha256sum -c MANIFEST.sha256`, regenerate the manifest over every file, and add the verbatim CC0 legal code.~~ Done locally on 12 Dec 2026 (tagged `v1.1`).
