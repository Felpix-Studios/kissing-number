# A twenty-dimensional kissing configuration with 512 movable points

[Paper](paper.pdf) · [TeX source](paper.tex) · [Exact points](d20/data/D20-19448.txt) · [Coordinate generator](build_points.py)

The 19,448 points tie the dimension-20 count of Cohn and Li ([Theorem 1.1 and §2](https://arxiv.org/abs/2411.04916v3)). The difference is geometric: exactly 512 points have no contacts. With the other 18,936 held fixed, each of the 512 can be replaced independently and simultaneously by **any unit vector at chord distance at most 1/50** from its listed position. This is not a numerical improvement or a priority claim.

## Exact data

Ignoring lines beginning with `#`, a row is `q x_1 ... x_20`. Its unit point is `x / sqrt(q)`. Rows are ordered as 760 roots, 16,640 odd-signed octad vectors (both squared norm 8), then 2,048 flats (squared norm 20). The flats are sorted by their binary sign mask: bit zero corresponds to the first coordinate, and a set bit means a minus sign. Within the flats the movable rows are precisely the words in the span `I` defined in Section 2, **not** the first 512 rows.

## Reproduce

Run from this folder with Python 3.10 or later (standard library), a C++17 compiler, and pdfLaTeX:

```sh
tmp=$(mktemp -d)
python3 -I build_points.py > "$tmp/points.txt" && cmp "$tmp/points.txt" d20/data/D20-19448.txt
c++ -O2 -std=c++17 -pthread ../../checker/check_kissing.cpp -o "$tmp/check_kissing"
"$tmp/check_kissing" d20/data/D20-19448.txt --threads 4
pdflatex -halt-on-error -output-directory="$tmp" paper.tex
pdflatex -halt-on-error -output-directory="$tmp" paper.tex
```

The [shared checker](../../checker/README.md) reports `PASS`: dimension 20, 19,448 points, 189,102,628 of 189,102,628 unordered pairs checked, zero violations and zero same-direction pairs. The roots span the ambient space. The generator also checks the four-coset distance table; the paper uses it and the odd parity on each octad to prove the uniform motion bound, which is not a test performed by the shared checker.
