# Bounds on the number of triangulations of planar point sets

Three notes on straight-line triangulations of n points in the plane, no three on a line.

| | before | here |
|---|---|---|
| every set has at least | 2.631^n (Aichholzer et al., 2016) | **2.719^n** |
| no set has more than | 30^n (Sharir, Sheffer, 2011); 27.27^n announced in 2026 | **26.4^n** |
| no chain has more than | 9.15^n (version 1) | **9.0832^n** |
| no set formed from pieces of at most 8 points by convex and concave sums has more than | no bound known to me | **9.085^n** |

The best known sets are Koch chains, with about 9.083^n triangulations (Rutschmann, Wettstein). Since they are chains, chains cannot give much more.

## Files

- `lower/`: every set has at least 2.719^n. The new step is an inequality with a half-page proof. `bound.py` computes the constant, `exact.py` repeats it in whole numbers, `check.py` tests the inequality on small sets.
- `upper/`: no set has more than 26.4^n. The proof ends in a finite check of 138 cases, done by two separate programs, `split.cpp` and `check.cpp`. `gen.py` and `planted.cpp` test `check.cpp` on real point sets.
- `chains/`: proves that no chain has more than 9.0832^n triangulations. `closed_list.cpp` builds a finite list of chains, and `closed_check.py` checks it separately. `pieces.cpp` and `pieces_check.cpp` do the same for sets formed from pieces of at most 8 points. `proof_cone.py` checks the 9.15^n bound from version 1 in whole numbers.

Each folder has its note as a PDF.

## Running

The Python programs use NumPy, SciPy and PyTorch.

    python lower/bound.py 70130
    python lower/bound.py 70130 old          # the 2016 method, gives 2.631034
    python lower/exact.py 6000 2713000
    python lower/check.py 60 1 8

    g++ -O3 -march=native -std=c++17 -pthread upper/split.cpp -o split && ./split 4 .88 .183 26.4 40000
    g++ -O3 -march=native -std=c++17 -pthread upper/check.cpp -o check && ./check 4 880 183 26400

    g++ -O3 -march=native -std=c++17 -fassociative-math -fno-signed-zeros -fno-trapping-math -fno-math-errno -pthread chains/closed_list.cpp -o closed_list
    ./closed_list 9.0832 2.00034 2.5e-8 14000 .0035 14000 list.txt
    python chains/closed_check.py list.txt 20000

    g++ -O3 -march=native -std=c++17 -fassociative-math -fno-signed-zeros -fno-trapping-math -fno-math-errno -pthread chains/pieces.cpp -o pieces
    g++ -O2 -march=native -std=c++17 -pthread chains/pieces_check.cpp -o pieces_check
    ./pieces 9.085 2.0036 4e-7 1800 .0035 3000 list8.txt 8
    python chains/closed_check.py list8.txt 20000
    ./pieces_check list8.txt 8

    python chains/proof_cone.py 9.15 1017/500 100000
