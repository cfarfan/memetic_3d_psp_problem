# Reproducibility across worker counts: a claim that was too strong

## What was claimed

The README said parallel refinement "reproduces its serial counterpart bit for bit, which a test
asserts", and `refiners.py` says "a parallel run reproduces a serial run exactly". A test does
assert it — `test_parallel_refinement_reproduces_the_serial_run_exactly` — over **2 generations,
4 agents, 2 workers**. At that scale the claim holds. It was then repeated as if it held at any
scale, which is not something anything had checked.

## What was observed

Two runs of the five-seed set differ, same seed 2015, same published parameters, same commit,
1RPV to 835 generations:

| workers | energy (kcal/mol) | evaluations | CA-RMSD |
| --- | --- | --- | --- |
| 20 | −1433.30 | 31,275,461 | 2.26 Å |
| 10 | −1431.62 | 31,239,930 | 2.29 Å |

The evaluation counts differ by 0.11%, so the searches took different paths; this is not a
last-digit difference in a shared result.

## The diagnostic

2EVQ, seed 99, 30 generations, vacuum, annealing. Two runs at 2 workers and one at 4:

| run | energy | evaluations | CA-RMSD |
| --- | --- | --- | --- |
| 2 workers, a | 526.00 | 796,564 | 1.73 Å |
| 2 workers, b | 526.00 | 796,564 | 1.73 Å |
| 4 workers, a | 527.50 | 793,557 | 1.73 Å |

Comparing `generations.jsonl` record by record:

- **Same worker count** — `best_energy`, `evaluations`, `pockets_stored` and `pockets_swapped`
  agree at every generation. Only `mean_pocket_energy` differs, from generation 19, in its 12th
  significant digit (122192.92051328826 against 122192.9205129159). The search takes the same
  path; a reported diagnostic mean wobbles. **The answer is reproducible; one diagnostic field is
  not bit-identical.**
- **Different worker counts** — generation 9 shows `best_energy` differing in its 8th significant
  digit (555.1843706339386 against 555.1843737110426) with evaluation counts still identical: a
  floating-point difference, no path change yet. By generation 10 the paths have separated —
  260,885 evaluations against 260,321, 10 pockets stored against 9. The search is chaotic, so a
  difference at the 8th digit becomes a different trajectory within one generation.

## What has been ruled out

- **OpenMM thread non-determinism.** The CPU platform is pinned to `Threads: 1` in both the main
  process and the workers; force summation order is fixed.
- **The incremental coordinate cache.** `reset_cache()` clears the cached coordinates, the cached
  angles *and* `_since_rebuild`, and both refinement paths call it before each agent, so a task
  cannot inherit drift from whatever ran before it in the same worker.
- **Result ordering.** `pool.map` returns in submission order, so folding results back is order-
  stable regardless of how many workers there are.
- **Random streams.** Drawn from `(seed, agent_id, generation, purpose)`, with no dependence on
  which process does the work.

## What has not been established

**Why a worker count changes a floating-point result at all.** Each task resets its cache, draws
its own stream and evaluates a pure function of its angles, so two pools of different size running
the same task ought to return the same number. They do not, and this write-up stops at the
symptom rather than guessing at the cause.

## What this does and does not affect

- **The five-seed run is unaffected.** It uses 10 workers throughout, so every arm, target and
  seed in it is directly comparable.
- **"Five seeds" will be described accurately.** A seed does not by itself determine a run across
  worker counts, so the spread reported from that set mixes seed variation with this effect. For
  error bars that is arguably the more honest quantity, but it has to be named rather than
  presented as seed variation alone.
- **The earlier claim that worker counts gave bit-identical results stands corrected.** It was
  checked on a 5-generation run, where it is true, and asserted generally, where it is not.
