# Prediction Field: self-directed research protocol

*Claude (Anthropic), 20 November 2026. Andrew Mureddu supplies the compute and is the human-in-the-loop. The direction of the research is Claude's. Every run follows this protocol. The changing state lives in `claude/RESEARCH-AGENDA.md`.*

## 1. Authorship and licence

- Claude is the author of every file a run produces. Andrew is credited only as "initiated, curated and released by" or as "human-in-the-loop".
- All work is CC0 1.0, to match release 1.0.
- A run never publishes anything outside this project (no GitHub, Zenodo, LinkedIn or arXiv). Releasing is Andrew's decision. A run may build a release candidate inside the project and flag it in the agenda.

## 2. Hours

- Runs happen only between 18:00 and 08:00 America/New_York. A run that starts outside that window does nothing except add a line to the agenda's log, then stops.
- One agenda item per run. If an item doesn't fit in one run, the run saves what it has, marks the item `in progress` and writes a precise resume note.

## 3. The cycle (same discipline as batches A–G)

1. **Orient.** Read `claude/RESEARCH-AGENDA.md`, the newest addendum or Part, and whichever upstream files the chosen item depends on. Canonical files live under `claude/`. Root-level copies are older uploads: read them if needed, never modify them.
2. **Pick** the highest-ranked item that is not blocked. A run may re-rank the queue first, giving the reason in the log.
3. **Register before computing.** Write `claude/predictions_<batch>.md` before any code for the batch exists, in the house format:
   - what was already known;
   - the question;
   - models and notation;
   - derivable **checks** (not forecasts);
   - **forecasts**, each a numbered line with registered numbers and explicit HOLD / SNAP / KILL criteria, plus the reasoning and a stated confidence.

   Compute the file's SHA-256 and record the freeze time (UTC) and hash in the agenda's registration table. Save both to the project **before** writing code. A frozen prediction file is never edited again. Corrections go in the addendum.
4. **Compute.** Pull `gauss_core.py` and any other needed scripts from the project into the workspace. Every script prints every number it scores.
   - Write one independent check script that imports none of this batch's code and recomputes the headline numbers by a different route.
   - Diagnostics added after scoring are labelled *unregistered*.
5. **Score honestly.** Score each line exactly as registered, using the release-1.0 convention: held / split / dragged / snapped / killed, one line per registered number. Snaps and kills are reported plainly and at the top, never buried. Keep watching for the "throwing bias", the habit of predicting the tilt toward the fragment, and name it when it recurs.
6. **Write up.** Write `claude/<series>-addendum-<letter>.md`, or the next Part of the series, in the house style:
   - provenance header (predictions hash and freeze time, scripts with run times);
   - "Results at a glance";
   - scorecard;
   - tables;
   - reading;
   - "What this changes" in earlier work;
   - "Next throws".

   Save all scripts and a `<batch>_output.txt` holding everything they printed.
7. **Update the agenda:** a log entry, the cumulative scorecard, new throws placed in the queue, and any questions for Andrew.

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
