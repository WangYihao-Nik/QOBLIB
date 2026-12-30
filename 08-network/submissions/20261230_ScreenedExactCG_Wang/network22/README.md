# Submission for network22

| Field | Value 1 |
| --- | --- |
| Problem | network22 |
| Submitter | Yihao WANG |
| Affiliation | School of Economics and Management, Tsinghua University |
| Date | 2026-12-30 |
| Reference | Solver source and run protocol are included with this submission under misc/solver/ (README.md documents the method and the runs). |
| Best Objective Value | 591300 |
| Optimality Bound | N/A |
| Modeling Approach | Reference integer multicommodity-flow model d3ver0int.zpl (08-network/models/integer_lp), unchanged. The search is decomposed: a candidate 2-in/2-out digraph is scored by the exact min-congestion multicommodity-flow LP, solved by path column generation with a GUB-reduced primal simplex written for this problem; the integral routing of the final topology is recovered by solving the reference model with x fixed (HiGHS MILP). |
| # Decision Variables | 10165 |
| # Binary Variables | 462 |
| # Integer Variables | 9703 |
| # Continuous Variables | 0 |
| # Non-Zero Coefficients | 49434 |
| Coefficients Type | Integer |
| Coefficients Range | 1 - 1000000 |
| Workflow | Pre-processing: none. Main search: simulated annealing over simple 2-in/2-out digraphs with degree-preserving 2-exchanges (60%), 3-exchanges (30%) and exact vertex relabelings (10%). Three-stage rejection of a proposal, driven by the Metropolis threshold which is drawn before the candidate is evaluated: (1) a Zobrist-hashed cache of previously proven lower bounds; (2) one AVX-512 Floyd-Warshall pass with the parent's dual arc lengths, giving the weak-duality bound sum_st T[s][t]*dist_w(s,t) / sum_a w_a; (3) at most 60 steps of exponentiated-gradient (entropic mirror) dual ascent with a Polyak target aimed at the threshold, deflected by the previous gradient, each step one all-pairs shortest-path and shortest-path-tree load pass. Only survivors reach the exact LP, which is solved by path column generation warm-started from the parent's basis (key-path GUB reduction keeps the working basis 2n x 2n); the LP is itself cut off as soon as its own dual bound exceeds the threshold. Every rejection is one-sided and exact, so no accept/reject decision is changed. Cooling is geometric in a work-unit clock (screening work, not proposals) so the schedule does not depend on machine speed; a basin is reheated from its incumbent until it stalls, then a new random basin starts. Some runs are reheats seeded from the pool of basin optima of earlier runs on the same instance. Post-processing: the best topology is routed integrally by HiGHS MILP (minimise the maximum arc load with integer flows, x fixed), the solution file is written in the reference Gurobi .sol format and verified with 08-network/check and with an independent checker. No published solution, best-known value or solution file is read at any point by the search. |
| Algorithm Type | Stochastic |
| Paradigm | Classical |
| # Runs | 6 |
| # Feasible Runs | 6 |
| # Successful Runs | 1 |
| Success Threshold | 0 |
| Hardware Specifications | Search: AMD Ryzen 7 H 260 (Zen 4, AVX-512), 2 of 4 cores used, one single-threaded process per core, 3 GB RAM, Linux VM (Ubuntu 22.04, gcc 11.4, -O3 -march=native) on Windows 11. Integral routing and verification: 2-core Intel Xeon cloud VM, Python 3.13, SciPy 1.18.1 / HiGHS MILP, Rust checker built with cargo --release. |
| Total Runtime | 1135.0 |
| Time to Solution | 145.0 |
| CPU Runtime | 1130.0 |
| GPU Runtime | N/A |
| QPU Runtime | N/A |
| Other HW Runtime | N/A |
| Remarks | Objective scaled by 1000 as in the reference model. Heuristic: the method produces no lower bound over topologies, so the optimality bound is N/A. 6 single-threaded search runs on this instance (1 from random starts, 5 reheated from the pool of basin optima of earlier runs), each a chain of about 150 s segments with checkpoint/resume, 895 s of search in total; Total Runtime is that cumulative search time plus 240 s of HiGHS MILP integral routing. The submitted value was first reached in the run with seed 16000; the two later runs that also report it were seeded from a pool that already contained it, so they are not independent successes and # Successful Runs is 1. Time to Solution is the wall clock of the run segment that reached the value (an upper bound: individual improvements were not timestamped). The exact LP value of the submitted topology is 591300.000000 and the integral optimum of that topology equals it, 591300. Verified with 08-network/check (exit 0) and an independent checker. |
