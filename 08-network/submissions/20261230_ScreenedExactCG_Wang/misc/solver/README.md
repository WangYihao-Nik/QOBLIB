# Solver sources

| File | Contents |
| :-- | :-- |
| `core.h` | AVX-512 all-pairs shortest paths and shortest-path-tree arc loads for 2-in/2-out digraphs (n <= 24), and the exponentiated-gradient dual ascent used for screening |
| `cg.h` | exact min-congestion LP by path column generation with a GUB-reduced primal simplex (key path per demand pair, working basis 2n x 2n), warm-started from the parent topology |
| `net.cpp` | annealing driver: proposals, three-stage screening, work-unit cooling clock, basin reheats, checkpoint/resume |
| `route.py` | integral routing of a fixed topology (HiGHS MILP), solution-file writer, and the independent checker |

Build and run (search):

    g++ -O3 -march=native -DNN=24 -o net24 net.cpp
    ./net24 demand.txt ckpt.txt pool.txt 160 <seed>        # env: T0 T1 TR P0 P1 STALL P3 PV INIT

`pool.txt` collects one line per basin optimum: the LP value followed by the 2n arc heads
(0-based, arc 2i and 2i+1 leave node i). Integral routing of a topology:

    python3 route.py 24 "<comma-separated heads>" demand.txt network24_solution.sol 300
