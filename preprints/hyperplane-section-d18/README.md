# Kissing configurations of 8358 points in eighteen dimensions

`paper.tex` and `paper.pdf` are the manuscript. The endpoint is unchanged: Kravatskiy's repository attained 8358 first; the Cohn–Li paper gives 7654. The nonflat construction comes from the `kissing_D17_D18_D20_research` contribution, and the two-chart witness from the project's sign-fibre investigation. The comparison is with the named configurations and the stated 32-replacement family, not a classification of all ties.

## Reproduce the checks

Run from this folder. Set `PYTHON` to a Python 3.10+ interpreter with NumPy. Use an ordinary interpreter (no `-O`) for the interval proof. The C++ checker needs C++17 and no third-party libraries.

```sh
set -eu
build=$(mktemp -d)
c++ -O2 -std=c++17 -pthread ../../checker/check_kissing.cpp -o "$build/check_kissing"
for name in D18-8358 D18-8358-six-design D18-8358-kravatskiy D18-8358-two-chart; do
  "$build/check_kissing" "d18/data/$name.txt" --threads 4
done
"$PYTHON" -B d18/nonflat/rebuild.py
"$PYTHON" -B d18/nonflat/check.py --controls
"$PYTHON" -B d18/nonflat/verify_family.py
"$PYTHON" -B d18/two-chart/rebuild.py
"$PYTHON" -B d18/two-chart/check.py --controls
"$PYTHON" -B d18/two-chart/export.py > "$build/two-chart.txt"
cmp "$build/two-chart.txt" d18/data/D18-8358-two-chart.txt
latexmk -pdf -halt-on-error -outdir="$build" paper.tex
```

- **Nonflat.** `d18/nonflat/D18_nonflat_8358_exact.npz` contains 8326 integer rows in the metric `diag(1,...,1,2,6)` and 32 integer heads. Append `(3,-1) sqrt(5591/6)` to each new head and normalize each ray in this metric. The saved member uses `t=97`; `rebuild.py` compares every archive field and the complete undeformed parent ray set with the published six-design. The local checker handles the extra radical absent from the shared checker: 8358 distinct rays, rank 18, 34,923,903 pairs, no violations, nine malformed controls rejected. Separately, `verify_family.py` covers all 1,065,728 retained-row/word/plane triples on the closed interval `[94,100]`; Section 7 proves compatibility between independently varying new rows.
- **Two charts.** `d18/two-chart/points.txt.gz` stores 16 integer head coordinates followed by `u v U V`; the physical unit coordinates are `(head,u+U sqrt(3),3V+v sqrt(3))/24`. The row blocks have lengths 4320, 6, 768, 3072, 192. `rebuild.py` reconstructs every row from `witness.json` and the finite construction rules. `export.py` emits the shared-checker text file in exactly the same order, omitting only the common normalization by 24. Both representations pass all 34,923,903 pairs. The local reader additionally checks rank 18, squared norm 576, maximum product 288, the 1,625,478 contacts by block, and 3699 antipodal pairs; eight negative controls must fail.

## Source archive

The TeX file builds by itself (inline bibliography). For a replayable supplement include this README, **all** of `d18/data/`, `d18/nonflat/` and `d18/two-chart/`, and the repository's `checker/check_kissing.cpp`. Preserve the relative layout `preprints/hyperplane-section-d18/` and `checker/`, or adjust the single compiler input path above. No private project files, generated LaTeX auxiliaries, Python caches or compiled checker are needed.
