# Duality-screened annealing with an exact column-generation LP (08-network)

Submitter: Yihao WANG. Date: 2026-12-30. Problem: 08, network design (minimum
congestion over 2-in/2-out digraphs). Paradigm: classical, CPU only.

Four instances: `network19`, `network22`, `network23`, `network24`. Each submitted value is
strictly below the best-known value in `08-network/solutions/README.md` at commit
`55384509a` **and** below every value in every open pull request that touches
`08-network`, read on 2026-12-30 at 07:48 UTC (pull requests 104, 106, 109, 112, 130,
with 130 at its updated head `adece989`).

No published solution, best-known value or solution file is read at any point by the
search; every run starts from a random strongly connected 2-in/2-out digraph.
We do not claim optimality: the method produces no lower bound over topologies,
so `Optimality Bound` is `N/A` everywhere.

## Results

Objective values are scaled by 1000, as in the reference model.

| Instance | `main` table | best open PR (source) | this submission | vs `main` | vs best open PR |
| :-- | --: | --: | --: | --: | --: |
| network19 | 492924 | 477241 (PR #109) | **475206** | -17718 | -2035 |
| network22 | 618135 | 593106 (PR #109) | **591300** | -26835 | -1806 |
| network23 | 659369 | 634593 (PR #109) | **629928** | -29441 | -4665 |
| network24 | 663688 | 655265 (PR #109) | **653389** | -10299 | -1876 |

## Method

The problem separates: choosing the digraph is combinatorial, routing on a fixed
digraph is a min-congestion multicommodity flow, i.e. a linear program. The search
moves over topologies only and scores each one with the *exact* LP value.

**Screening.** For arc lengths `w >= 0` with `sum_a w_a = 1`, LP duality gives
`z(A) >= sum_{s,t} T[s][t] * dist_w(s,t)`, so any `w` is a certificate that rejects a
neighbour whose bound already exceeds the Metropolis threshold. The threshold is drawn
*before* the candidate is evaluated, so the test is one-sided and exact: it never
changes an accept/reject decision, it only avoids paying for one that is already
determined. A proposal passes through three stages — a Zobrist-hashed cache of proven
bounds; one AVX-512 Floyd–Warshall pass with the parent's dual lengths; then at most 60
steps of exponentiated-gradient (entropic mirror) dual ascent with a Polyak target aimed
at the threshold and deflected by the previous gradient, each step one all-pairs
shortest-path and shortest-path-tree load pass.

**Exact LP.** Survivors reach a path-flow LP solved by column generation with a primal
simplex written for this problem: one *key path* per demand pair carries the convexity
row implicitly (a GUB reduction), so the working basis is only `2n x 2n` whatever the
number of paths, and the whole basis of the parent topology is reused as the warm start.
The LP itself is cut off as soon as its own dual bound passes the threshold. Over a long
run about 2–5 % of proposals reach an LP and under 2 % reach an exact optimum.

**Annealing.** Degree-preserving 2-exchanges (60 %), 3-exchanges (30 %) and exact vertex
relabelings (10 %, a graph isomorphism that changes which node plays which role in the
demand matrix). Loops, parallel arcs and non-strongly-connected candidates are rejected.
Cooling is geometric in a *work-unit* clock — screening work rather than proposal count —
so the schedule does not depend on machine speed. A basin is reheated from its incumbent
until it stalls; some runs are reheats seeded from the pool of basin optima of earlier
runs on the same instance (this is what produced `network22`, `network23` and `network24`).

**Integral routing.** The best topology is routed integrally by solving the reference
model `d3ver0int.zpl` with `x` fixed and integer flows (HiGHS MILP). On all three
instances the integral optimum of the chosen topology equals the ceiling of its exact LP
value: 475205.128205 → 475206, 591300.000000 → 591300 (integral already), 629927.927928 →
629928, 653388.888889 → 653389.

## What differs from the earlier dual-screened submission in this folder

PR #112 (`20261210_DualScreenedSA_Bahadori`) also screens with LP duality. Three things
here are our own: (1) the exact LP is a purpose-written key-path column-generation
simplex with a `2n x 2n` basis warm-started from the parent, instead of a general LP
solver, which makes an exact evaluation about 500 µs at n = 24 on one core; (2) the
ascent is exponentiated-gradient with a deflected Polyak target aimed at the drawn
threshold, not plain subgradient steps; (3) the cooling clock counts screening work, and
reheat runs are seeded from a pool of basin optima collected across runs. The search also
uses exact vertex relabelings as a third move class.

## Runs and protocol

Single-threaded runs, two at a time on two cores of the machine below. A run is a chain
of about 160 s segments that checkpoint to disk and resume, so a run's budget is its
cumulative search time. Per instance: `network19` 4 runs / 1154 s of search,
`network22` 6 runs / 895 s, `network23` 3 runs / 473 s, `network24` 10 runs / 1603 s. The per-instance CSV reports
`# Runs`, how many reached the submitted value, and the cumulative time including the
MILP routing. Individual improvements were not timestamped, so `Time to Solution` is the
wall clock of the run that reached the submitted value, an upper bound. The runs are not
independent of each other where a run was reheated from the pool of an earlier run, and
the CSV remarks say so per instance.

Further runs over `network20` and `network21` did not reach the best open value (best
reached: 508795 and 552601 against 505189 and 549040), and a probe of `network18` reached
466750 against 463122; nothing for those instances is submitted. On `network22` the search
sat at 593198 (just above the open best of 593106) for most of the session and reached
591300 only in the last reheat round.

## Hardware and software

Search: AMD Ryzen 7 H 260 (Zen 4, AVX-512), 2 of 4 cores used, 3 GB RAM, Linux VM
(Ubuntu 22.04) on Windows 11; C++ compiled with gcc 11.4 `-O3 -march=native`.
Integral routing and verification: 2-core Intel Xeon cloud VM, Python 3.13,
SciPy 1.18.1 (HiGHS MILP), checker built with `cargo build --release`.

Solver source, build commands and the run protocol: [`misc/solver/`](misc/solver).

## Verification

Every solution file was checked with the unmodified `08-network/check` at commit
`55384509a` (`EXIT_CODE=0`, computed maximum flow equal to the stated `z`) and with an
independent checker written separately (`misc/solver/route.py`), which re-tests
in- and out-degrees, flow conservation for every commodity and node, that flow only uses
existing arcs, strong connectivity, and recomputes the maximum arc load. Checker output
and file hashes: `verification.log` next to this submission.

## AI disclosure

generated — Claude Code (Claude Opus 5.6) generated the optimization code, candidate solutions through solver runs, and the initial write-up. OpenAI Codex (GPT-6) independently checked the proposed flows, reran the official checker, and prepared the submission files and disclosure. Neither language model is a component of the optimization algorithm.
