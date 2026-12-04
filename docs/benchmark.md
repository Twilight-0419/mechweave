# Historical evaluation

## DeepSeek Harness experiments

The archived benchmark comprises 60 organic mechanism problems, with 20 easy, 20 intermediate and 20 difficult problems. The reported settings are DeepSeek Flash, DeepSeek Harness 0.2.2-rc.5 and low reasoning. The original experiment compared DeepSeek alone and OrgSyn-DS v1.0 on the same problems. The follow-up executed v1.1 only and refers back to the earlier two groups. This page reproduces the project aggregates supplied for the rebrand. No new model responses or scoring enter these tables.

| Configuration | Easy | Intermediate | Difficult | Fully correct | Evaluable | Unanswered |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| DeepSeek baseline | 19/20 | 6/20 | 3/20 | 28/60 | 50/60 | 10/60 |
| OrgSyn-DS v1.0 | 18/20 | 12/20 | 4/20 | 34/60 | 44/60 | 16/60 |
| OrgSyn-DS v1.1 | 19/20 | 7/20 | 2/20 | 28/60 | 56/60 | 4/60 |

![Four comparisons from the historical DeepSeek benchmark](../assets/historical-benchmark.svg)

### Pairing, completion and statistics

The primary metric is the count of fully correct mechanisms among all 60 questions. An unanswered or partially correct question contributes zero to this metric. Evaluable answers are counted separately.

In the original comparison v1.0 finished with six additional fully correct mechanisms, an observed 10 percentage point difference, and six fewer evaluable answers. Intermediate questions accounted for the largest observed gain, from 6/20 to 12/20. The reported two-sided exact McNemar p-value for the original 60 pairs was about 0.210, above a 0.05 significance threshold. McNemar's exact test uses the count of discordant pairs, splitting them by which arm was correct under a binomial null with probability 0.5.

The following is the contingency table consistent with the two archived marginals and the reported rounded exact p-value, assuming rounding to three decimal places and the usual exact two-sided binomial calculation. It is a reconstruction from aggregates. The raw per-problem grade file was unavailable in the checked workspace, so the table cannot establish which questions changed outcome.

| Original pair | v1.0 fully correct | v1.0 below fully correct |
| --- | ---: | ---: |
| Baseline fully correct | 23 | 5 |
| Baseline below fully correct | 11 | 21 |

Among the 41 questions with evaluable answers in both original groups, the scores were 25/41 for baseline and 33/41 for v1.0. Completion selects this subset, so it is secondary to the 60-question result. In the follow-up, v1.1 delivered 56 evaluable answers, up from 44 for historical v1.0. Fully correct mechanisms were 28 for v1.1 and 34 for v1.0. The earlier arms were not rerun. Their results are historical comparators for v1.1.

### Time and estimated cost

| Configuration | Accumulated seconds per problem | Estimated total cost |
| --- | ---: | ---: |
| DeepSeek baseline | 54.42 | $0.4324 |
| OrgSyn-DS v1.0 | 102.21 | $0.8876 |
| OrgSyn-DS v1.1 | 88.80 | $0.5485 |

Accumulated processing time includes retries. Costs are estimates from recorded token usage and applicable rates. Billing statements were not used for reconciliation.

### Grading and interpretation

DeepSeek produced the evaluated answers. ChatGPT scored anonymized answers via an LLM evaluation workflow. The scores lack independent expert-human gold-standard grading. The problem set was reused from earlier project evaluations, and foundation-model exposure to public questions is possible. Answer completion, run-to-run variation, budgets and grading variability limit causal and generalization claims. The bundled historical aggregates omit question text, references and answer keys.

### Source fingerprints

| Artifact | Identity |
| --- | --- |
| Frozen local OrgSyn-DS v1.0 source ZIP | `4917b1e8b829cfa2095f18b6547fd6d7da8f0d8c718a4ae353a59b6108b722f2` |
| GitHub v1.0.0 text edition derived from that source | `bbd3dd3b38d398f19171837a77ae52678ed7c610` |
| Frozen local OrgSyn-DS v1.1 source ZIP | `79e84f09e73ac7dddb2feafe957ea5d97b92bfc0a5434277973e5eaff05a6ab7` |

The v1.0.0 GitHub edition excludes figure output. These fingerprints identify checked source artifacts. The raw run-to-artifact records for the full 60 problems were unavailable in the checked workspace.

## Separate Codex experiments

Earlier work evaluated the model-independent toolkit with Codex. These were separate from DeepSeek Harness.

| Problem set | Codex alone | Codex with toolkit |
| --- | ---: | ---: |
| 60 mixed-difficulty questions | 56/60 | 57/60 |
| 30 additional difficult questions | 30/30 | 27/30 |

These observations informed the focus on DeepSeek. Each experiment retains its own denominator and results.
