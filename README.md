# Bounds on the number of triangulations of planar point sets

Three notes on straight-line triangulations of n points in the plane, no three on a line.

| | before | here |
|---|---|---|
| every set has at least | 2.631^n (Aichholzer et al., 2016) | **2.719^n** |
| no set has more than | 30^n (Sharir, Sheffer, 2011); 27.27^n announced in 2026 | **26.4^n** |
| no chain has more than | no bound known to me | **9.15^n** |

The best known sets are Koch chains with about 9.083^n triangulations (Rutschmann, Wettstein). They are chains, so the last line says that chains cannot give much more.

## Files

- `lower/`: every set has at least 2.719^n. The new step is an inequality with a half-page proof. `bound.py` computes the constant, `exact.py` repeats it in whole numbers, `check.py` tests the inequality on small sets.
- `upper/`: no set has more than 26.4^n. The proof ends in a finite check of 138 cases, done by two separate programs, `split.cpp` and `check.cpp`. `gen.py` and `planted.cpp` test them on real point sets.
- `chains/`: no chain has more than 9.15^n. `proof_cone.py` checks the finite list in whole numbers.

Each folder has its note as a PDF.

## Running

    python lower/bound.py 70130
    python lower/bound.py 70130 old          # the 2016 method, gives 2.631034
    python lower/exact.py 6000 2713000
    python lower/check.py 60 1 8

    g++ -O3 -march=native -std=c++17 -pthread upper/split.cpp -o split && ./split 4 .88 .183 26.4 40000
    g++ -O3 -march=native -std=c++17 -pthread upper/check.cpp -o check && ./check 4 880 183 26400

    python chains/proof_cone.py 9.15 1017/500 100000
