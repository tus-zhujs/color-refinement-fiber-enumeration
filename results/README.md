# Recorded computational results

These CSVs contain the measurements used in the manuscript (v2.1).

| File | Contents |
|---|---|
| `general_comparison.csv` | 4,260 rows: one per comparison input and method (426 × 10). |
| `measurements.csv` | 10,924 selected campaign records, including ordinary performance, diagnostic, delay, specialist and cardinality/verification measurements. |
| `external_baselines.csv` | Supplemental geng records and 13 earlier SMS records, including failure reasons. |

The general comparison is the authoritative source for the ordinary
performance and general-purpose external-generator comparison. The
measurement ledger includes runs with different purposes, repeated
instances, alternate representatives and verification/counting records;
it must not be treated as a set of independent ordinary performance runs.
The `panels`, `campaign`, `run_role`, `profile`, `variant_id` and related
fields identify the experiments.

The source method identifiers are retained:

| Identifier | Method |
|---|---|
| `pairing-native` | Endpoint Pairing |
| `equitable` | Equitable Blocks |
| `equitable-prefix` | Equitable Prefix |
| `matrix` | TKE–Matrix |
| `matrix-orbit` | TKE–Orbit |
| `star` | TKE–Star |
| `star-twin` | TKE–Swap |
| `selective` | TKE–Adaptive |
| `streaming-orbit` | Streaming Orbit |
| `tke-delay` | TKE–Delay |
| `integrated` | TKE+Native |
| `geng`, `sms`, `genreg`, `graphcovers`, `cover-centralizer` | External and specialist methods |

- `status=complete` and `exhausted=True` denote normal completion of an
  ordinary enumeration. `timeout`, `memory_limit`, `failed` and
  `inapplicable` distinguish other outcomes. Some memory-related failures
  are listed as `failed`; see the reason in the external baseline table.
- `runtime_seconds` and output timing fields are in seconds.
  `peak_group_rss_mib` is sampled process-group memory in MiB.
- `recorded_outputs` is the number recorded at termination or interruption,
  not necessarily the cardinality of the fiber. `exact_fiber_cardinality`
  and `exact_evidence` are separate fields. Blank cells are unreported or
  inapplicable, not zero.
- `verification_status` reports the outcome of separate verification.
  `run_id`, `exact_evidence` and other evidence identifiers link records
  within the archived measurements. Output files from the original large
  campaign are not included.

The summary script reconstructs the overall and restricted completion counts,
the per-group completion counts, and the paired median running-time ratios.
The plotting scripts use the measurement ledger to regenerate the four
experimental figures.
