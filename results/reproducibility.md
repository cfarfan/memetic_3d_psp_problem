# Reproducibility across worker counts: the symptom, the cause and the fix

Two runs of the five-seed set differed with the same seed, the same parameters and the same
commit, and the only difference between them was how many worker processes refined each
generation. This file records what was measured, how the cause was isolated, and what the fix
does and does not settle. The dead ends are listed with the rest: six of the eight things
checked were not the cause, and knowing they were checked is part of the answer.

## The symptom

1RPV, seed 2015, published parameters, 835 generations:

| workers | energy (kcal/mol) | evaluations | CA-RMSD |
| --- | --- | --- | --- |
| 20 | -1433.30 | 31,275,461 | 2.26 A |
| 10 | -1431.62 | 31,239,930 | 2.29 A |

The evaluation counts differ by 0.11%, so the two searches took different paths. A smaller case
reproduced it on demand -- 2EVQ, seed 99, 10 generations, vacuum, annealing, 13 agents:

| run | best energy at generation 10 | evaluations |
| --- | --- | --- |
| 2 workers, a | 547.0191360863014 | 260,885 |
| 2 workers, b | 547.0191360863014 | 260,885 |
| 4 workers | 547.0191360863014 | 260,321 |

Two runs at the same worker count agree record for record. At a different count the first
disagreement is always at generation 9, agent 5, and always the same pair of numbers:
555.1843706339386 against 555.1843737110426 -- a relative difference of 5.5e-9. By generation 10
the evaluation counts have separated.

## What was ruled out, and how

Each of these was a plausible cause and each was tested rather than argued about.

- **OpenMM thread non-determinism.** The CPU platform is pinned to `Threads: 1` in the main
  process and in every worker; the property was read back from the live context to confirm it.
- **The incremental coordinate cache.** `reset_cache` clears the cached coordinates, the cached
  angles and `_since_rebuild`, and both refinement paths call it before each agent. The run logs
  recorded `_since_rebuild` and a digest of the cached coordinates at the end of every task: both
  agreed across worker counts at the point of divergence, and the measured drift was 0.0.
- **Result ordering.** `pool.map` returns in submission order, so folding results back is
  order-stable whatever the pool size.
- **Random streams.** Drawn from `(seed, agent_id, generation, purpose)`, with no dependence on
  which process does the work. The input digests at the divergence were identical.
- **Array alignment.** The reference chain was rebuilt from buffers placed at nine different byte
  offsets mod 64; the coordinates and the energy were bit-identical every time.
- **Hash-seed-dependent system construction.** Six independent interpreters, with six different
  string hash seeds, gave bit-identical energies for the same coordinate file.
- **Accumulated context work.** One fixed structure was evaluated after 0 to 12 real refinement
  tasks in the same process, 24,000 evaluations in all: the energy never moved.
- **Approach path.** The same structure was evaluated from a fresh context, after a neighbour
  0.01 degrees away, after a different fold, after the extended reference and after fifty near
  neighbours. One value throughout.

## What the divergence actually looked like

Logging every payload in and every result out located it exactly. At generation 9, agent 5:

| | 2 workers | 4 workers |
| --- | --- | --- |
| input angles (digest) | `eca3eb06b9b0edac` | `eca3eb06b9b0edac` |
| output angles (digest) | `855d242cab3db29b` | `855d242cab3db29b` |
| evaluations in the task | 2071 | 2071 |
| jump radius | 24.52414725351562 | 24.52414725351562 |
| coordinates of the result (digest) | `cb71a98c7605ae0b` | `cb71a98c7605ae0b` |
| **energy** | **555.1843706339386** | **555.1843737110426** |
| the worker's task number | 55 | 28 |

Identical input, identical output, identical coordinates to the last bit, a different energy.
That is not a search taking a different path; it is the same structure being scored differently.

## The reproducer

Replaying that one captured payload in a fresh single-worker pool, varying only which task ran
before it:

| condition | energy |
| --- | --- |
| alone, three separate processes | 555.1843706339386 (all three) |
| after agent 0's task | 555.1843737110426 |
| after agent 1's task | 555.1843680696852 |
| after agent 2's task | 555.1843706339386 |
| after agent 4's task | 555.1843706339386 |
| after agents 0 and 1 | 555.1843680696852 |

The output structure is identical in all six. Only the energy moves, only some predecessors move
it, and the last predecessor is the one that counts. Recording every evaluation inside the task
showed the difference present at **evaluation 1 of 2071** -- same angles, same coordinates, same
`_since_rebuild`, 566.2318162748417 against 566.2318126279035.

A canary made the frequency visible: one fixed coordinate array, evaluated at the start of every
task before the cache reset, took **9 distinct values across the 130 tasks of a single run**. 122
tasks saw the canonical value and 8 did not, so roughly one task in sixteen inherits a perturbed
context.

## The cause

`reset_cache` cleared this package's coordinate cache but not OpenMM's. An OpenMM `Context` keeps
working structures tied to the positions it last saw and refreshes them only when atoms have moved
far enough; whether a given predecessor triggers that refresh depends on how far its final
structure sat from the next one. A structure that inherits a stale context is scored over the same
interactions in a different order, which lands in the eighth significant figure. The search is
chaotic, so that is enough to change a Metropolis acceptance and, from there, the whole
trajectory.

Worker count enters only at the last step: it decides which agent is refined after which inside a
process, and so which agents inherit a stale context. That is why two runs at the same count
agreed and two runs at different counts did not -- the worker count was the symptom's index, never
its cause.

## The fix

`reset_cache` now calls `context.reinitialize(preserveState=False)` as well as dropping the
coordinate cache, so an agent's refinement is a function of its own starting point alone.
`relax` and `minimize` read their minimised state before resetting rather than after, since the
reset now discards the positions the minimiser just produced.

Cost, measured on 2EVQ: a reinitialise takes 1.432 ms against 0.553 ms for an energy evaluation,
and a refinement task runs about 2000 evaluations, so it adds **0.13% to a task**.

After the fix:

- The replay above gives 555.1843706339386 in all eight conditions.
- The 2-worker and 4-worker runs of 2EVQ are **identical over all 140 logged records** -- every
  generation's best energy, evaluation count, pocket bookkeeping, and every agent's input,
  output and energy.
- `test_reset_cache_clears_openmm_s_own_state_too` pins it, and fails without the fix.

## What this does not establish

- **The OpenMM internal responsible is identified by behaviour, not by reading its source.** What
  is established is that some context state survived the old reset, that it depended on the
  previous conformation, and that reinitialising removes the dependence. Which structure inside
  the context it is has not been confirmed against OpenMM's implementation.
- **Only 2 against 4 workers on a 12-residue target over 10 generations has been checked end to
  end.** 10 against 20 workers over 835 generations, the case the symptom was first seen in, has
  not been rerun; it would cost hours.
- **The canary still varies after the fix**, as it must: it is deliberately measured before the
  reset, so it samples exactly the inherited state the reset then discards. It is evidence the
  underlying context dependence is still there, not evidence the fix failed.

## What it means for results already published here

`results/multiseed.md` was produced before the fix. Every arm, target and seed in it used 10
workers, so the comparisons within it are sound and nothing in its conclusions turns on this. Two
qualifications stand:

- **It will not reproduce bit for bit against the fixed code.** Reruns should be expected to shift
  slightly.
- **Its spreads were seed variation after all.** This file previously warned that they "mix seed
  variation with this effect". That was wrong, and the investigation is what shows it: at a fixed
  worker count a run reproduces exactly, so seed to result was already a deterministic mapping and
  the spread across five seeds measured the seed alone. What depended on the worker count was
  which deterministic mapping you got, not how noisy it was. The caveat should never have been
  attached to the error bars.
