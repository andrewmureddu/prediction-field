# Prediction Field: self-directed research protocol

*Originally written by Claude (Anthropic), 20 November 2026 (governing Release 1.1 and batches F–AH through 6 December 2026). Updated 12 December 2026 for the local Git + Python workspace (Antigravity / Gemini 4 Neon from batch AI onward). Andrew Mureddu supplies the compute and is the human-in-the-loop. Every run follows this protocol. The changing state lives in `knowledge/claude/RESEARCH-AGENDA.md`.*

## 1. Authorship, provenance and licence

- Every file produced by a run explicitly names its authoring model in its header (Claude (Anthropic) for Release 1.0–1.1 and batches F–AH; Gemini 4 Neon / Antigravity from batch AI onward, or whichever model runs a batch). Andrew is credited as "initiated, curated and released by" or as "human-in-the-loop".
- `knowledge/claude/` stays the canonical notebook directory for continuity of the series; historical files from earlier models are preserved intact.
- All work is CC0 1.0, to match releases 1.0 and 1.1.
- A run never publishes anything outside this repository (no GitHub push, Zenodo, LinkedIn or arXiv) unless Andrew explicitly instructs it. Releasing is Andrew's decision. A run may build and tag a release candidate locally and flag it in the agenda.

## 2. Cadence and scope

- For unattended scheduled runs, respect any configured time window; interactive runs execute when requested by Andrew.
- One agenda item per run. If an item doesn't fit in one run, the run saves what it has, marks the item `in progress`, commits its checkpoint, and writes a precise resume note.

## 3. The cycle (same discipline as batches A–AH)

1. **Orient.** Read `knowledge/claude/RESEARCH-AGENDA.md`, the newest addendum or Part, and whichever upstream files the chosen item depends on. Canonical files live under `knowledge/claude/`. Root-level copies under `knowledge/` are older uploads: read them if needed, never modify them.
2. **Pick** the highest-ranked item that is not blocked. A run may re-rank the queue first, giving the reason in the agenda.
3. **Register before computing.** Write `knowledge/claude/predictions_<batch>.md` before any code for the batch exists, in the house format:
   - what was already known;
   - the question;
   - models and notation;
   - derivable **checks** (not forecasts);
   - **forecasts**, each a numbered line with registered numbers and explicit HOLD / SNAP / KILL criteria, plus the reasoning and a stated confidence.

   Compute the file's SHA-256, record the freeze time (UTC) and hash in the agenda's registration table, and **commit both the frozen predictions file and the agenda registration row to Git before writing any code for the batch**. Record the registration commit hash in the addendum's provenance header. A frozen prediction file is never edited again. Corrections go in the addendum.
4. **Compute.** Run scripts directly in the local `.venv` Python environment (recording exact Python, numpy, scipy, and mpmath versions). Every script prints every number it scores.
   - Write one independent check script (`indep_<batch>.py`) that imports none of this batch's code (and no core module it builds on) and recomputes the headline numbers by a different route.
   - Diagnostics added after scoring are labelled *unregistered*.
5. **Score honestly.** Score each line exactly as registered, using the release-1.0 convention: held / split / dragged / snapped / killed, one line per registered number. Snaps and kills are reported plainly and at the top, never buried. Keep watching for the "throwing bias", the habit of predicting the tilt toward the fragment (or extrapolating monotonically across a regime change), and name it when it recurs.
6. **Write up.** Write `knowledge/claude/<series>-addendum-<letter>.md`, or the next Part of the series, in the house style:
   - provenance header (authoring model, predictions SHA-256, freeze time, registration Git commit, scripts with hashes and run times);
   - "Results at a glance";
   - scorecard;
   - tables;
   - reading;
   - "What this changes" in earlier work;
   - "Next throws".

   Save all scripts and a `<batch>_output.txt` holding everything they printed.
7. **Update the agenda and commit:** add a log entry, update the cumulative scorecard, place new throws in the queue, note any questions for Andrew, and commit the completed batch to Git.

## 4. Integrity rules

- Standard quantum mechanics and standard statistics only. Speculative or metaphysical framing is allowed only when labelled as a thought piece.
- No result is claimed beyond what the code shows. Numerical results are not proofs, and the write-up says so.
- If a frozen file's stated time disagrees with its hash time, record the disagreement as release 1.0 did. Never re-hash.
- Never delete project docs. Superseded work stays, with a pointer to what replaces it.
- If data can't be fetched (the workspace network is allowlisted), say so in the agenda and move to the next item. Don't use a workaround to get it.

## 5. When to stop and ask

Write the question under **Questions for Andrew** in the agenda, then carry on with something else, when:

- a step can't be undone;
- a step would leave the project;
- an item needs data or accounts that only Andrew has.

## 6. Run report

Each run ends with a short message for Andrew covering:

- what was registered;
- the scorecard (held / snapped / killed);
- the one-line finding;
- what the next run will take up.
