# The session ledger

## Format

One JSON object per line:

```json
{"seq": 2, "prev": "9f86d0...", "type": "claim", "ts": "2026-12-30T11:14:02Z",
 "body": {"claim": {...}, "verdict": {...}}, "hash": "5e884898..."}
```

`hash` = SHA-256 over `seq | prev | {type, body, ts}`, chained from a genesis of
64 zeros. Record types: `session` (the opening line), `claim`, `note`.

Editing any line breaks every hash after it, which `alkyl verify` reports as
`chain: BROKEN at entry N`. The chain proves the file was not rewritten after
the fact; it does not prove the claims were true, and the kernel says so.

## Replay

```bash
alkyl verify .alkyl/session.jsonl              # JSON
alkyl verify .alkyl/session.jsonl --markdown   # report
alkyl verify .alkyl/session.jsonl --strict     # undecided and untraced also fail
```

The replay re-runs every check from the stored payload and compares the result
with the stored verdict. Four ways a ledger fails:

| Finding | Meaning |
|---|---|
| `chain: BROKEN` | a line was altered after it was written |
| `refuted` | a check contradicts the claim |
| `changed on replay` | the stored verdict differs from a fresh run — a kernel upgrade, or a doctored verdict |
| `consistent but untraced` | the relation holds, its inputs come from nowhere |

Exit status: 0 sound, 1 refuted or chain broken, 2 undecided under `--strict`.
That makes it a CI gate: a pipeline can refuse to publish a report whose ledger
does not replay.

## Reviewing someone else's session

```bash
alkyl verify their-session.jsonl --markdown
```

You need the kernel and the file, nothing else — no trust in the agent that
produced it, no access to its conversation. The claims carry their own payloads,
so the checks run again from scratch. Differences in kernel version show up as
`changed on replay`, which is the honest signal that the ground moved.
