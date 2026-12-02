# Entry 16: Phase 0's calls with both lists of known clades

Made by rescore_entry16.py v0.1 (call_lineages.py v0.3) on 2026-12-02 00:33 UTC, from the committed tables listed at the end.
Phase 0's list (`KNOWN_CLADE_GENERA`, as locked): a route lineage in Glomeribacter, Moeniiplasma or Mycoavidus is a known endosymbiont clade. The survey's list (`SURVEY_CLADE_GENERA`, entry 16) adds CGIF01 as CaMg/MRE. Phase 0's verdicts are the ones made with Phase 0's list; this report changes none of them.

## What changes

| Test | Part | Calls with signal | Call changes | Basis only | Now resident |
|---|---|---|---|---|---|
| T1 | all runs | 82 | 0 | 0 | - |
| T2 | held_out | 153 | 3 | 0 | D. epigaea S1: CGIF01 (route); R. irregularis A2: CGIF01 (route); Rhizophagus sp. LPA8: CGIF01 (route) |
| T2 | kept_in | 48 | 1 | 0 | D. epigaea S1: CGIF01 (route) |
| T3 | ottawa | 63 | 0 | 0 | - |
| T3 | hyphosphere | 109 | 0 | 0 | - |
| T3 | added_bacterium | 46 | 0 | 0 | - |
| T4 | T1 full | 35 | 0 | 0 | - |
| T4 | T2 kept_in | 27 | 0 | 0 | - |
| T4 | T2 held_out | 73 | 2 | 0 | R. irregularis A2: CGIF01 (route); Rhizophagus sp. LPA8: CGIF01 (route) |
| T5 | all runs | 43 | 0 | 0 | - |

## Verdicts

| Check | Phase 0's list | The survey's list |
|---|---|---|
| K1 (T1) | passed | passed |
| K2 (T2) | passed | the same: K2 fails only on absent, no call or no lineage, which the list never changes |
| K3 (T3), outside sets | passed | passed |
| K3 (T3), spikes and the lab kit spike | passed (t3/T3.md, all of K3) | not called again. Ottawa lines where a spike could make a CGIF01 call resident: none; spikes that changed a CGIF01 call: 0 |
| T4: K1 on Logan (reported) | would pass | would pass |
| T4: K2 on Logan (reported) | would pass | the same: K2 fails only on absent, no call or no lineage, which the list never changes |
| T4: calls the same as on raw reads | 86 of 257 | 85 of 257 |
| T4: the switch | the survey runs on raw reads | the same: it uses levels only |
| T5 (reported): Mycoavidus | as expected (wild type resident, cured line no call) | as expected (wild type resident, cured line no call) |

## Calls that change

| Test | Part | Line | Lineage | Present / low / informative runs | Phase 0's list | The survey's list | Basis with the survey's list |
|---|---|---|---|---|---|---|---|
| T2 | held_out | D. epigaea S1 | CGIF01 (route) | 6 / 0 / 6 | unresolved | resident | known endosymbiont clade, present in 6 runs |
| T2 | held_out | R. irregularis A2 | CGIF01 (route) | 4 / 0 / 4 | unresolved | resident | known endosymbiont clade, present in 4 runs |
| T2 | held_out | Rhizophagus sp. LPA8 | CGIF01 (route) | 3 / 0 / 3 | unresolved | resident | known endosymbiont clade, present in 3 runs |
| T2 | kept_in | D. epigaea S1 | CGIF01 (route) | 4 / 1 / 6 | unresolved | resident | known endosymbiont clade, present in 4 runs |
| T4 | T2 held_out | R. irregularis A2 | CGIF01 (route) | 4 / 0 / 4 | unresolved | resident | known endosymbiont clade, present in 4 runs |
| T4 | T2 held_out | Rhizophagus sp. LPA8 | CGIF01 (route) | 3 / 0 / 3 | unresolved | resident | known endosymbiont clade, present in 3 runs |

## Inputs

| File | md5 |
|---|---|
| `t1/calls_entry10.tsv` | 7295c83da01fef5f1a1821c4f84dc0e2 |
| `t1/levels_entry10.tsv` | 2842225f58dee6ba089cc21498d17ac7 |
| `t1/runs.tsv` | 7117924486a967272f4c1817e6942769 |
| `t1/T1_ENTRY10.md` | 63e4a31f6ddcff1738387b374caa46b3 |
| `t2/calls.tsv` | 54ffea78a79eb214974e6abbc579635b |
| `t2/T2.md` | 13bf0bcfd80eb2dc8380a6e42710b5ff |
| `t3/calls.tsv` | 67f55490ef4200866df4d984f76e39c3 |
| `t3/runs.tsv` | df66d9520740c3d1be9e6f53e4feff56 |
| `t3/spikes.tsv` | c8b9e1eced3a00bce65f91c54b390144 |
| `t3/lab_spike.tsv` | 0b83944a8bbe94b1c22fe4b409f31936 |
| `t3/T3.md` | 4cc89180037ce11e811adb6de0295cdf |
| `t4/calls.tsv` | c39f1711ec1d7c32720a5467bbad626a |
| `t4/levels.tsv` | d205187ac80a7a776e6d6b2f4b295d01 |
| `t4/T4.md` | 5e64c502a93bf6bd8ef0c22a40a2aa4f |
| `t4/compare.tsv` | cd7897358fe3105783a86994660e1a11 |
| `t5/calls.tsv` | 5b067bc6df1cf5e841caf050b2e6f684 |
| `controls.tsv` | 5578b6c4ac15cd09047d7995bb97cdaa |
| `t5/runs.tsv` | 3f711e2d78339ba64d6db890fb5855d8 |

`both_ways.tsv` gives every call with signal with both lists (columns ending in _survey: the survey's list). A route lineage in CGIF01 changes category; in the order of PROTOCOL.md 4.1 only the step "known endosymbiont clade, present in 2 or more runs" can then change its call.
