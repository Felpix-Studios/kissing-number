# Kissing numbers

Preprints and improved kissing number constructions.

## Layout

Preprints are grouped by method. Each method folder holds a `paper.pdf` and one dimension folder per result. Each dimension folder has a `data/` folder with the points. See the [checker guide](checker/README.md) for exact pairwise verification and any construction-specific checks.

- [`preprints/hyperplane-section-d18`](preprints/hyperplane-section-d18): cut a 19-dimensional odd-sign configuration by a hyperplane and add 960 projected points to tie Kravatskiy’s 8,358. A hexagon of tail directions and six bent families give a second construction. The paper also describes a family with 32 independently variable parameters and a two-chart example outside that family; the latter has 1,625,478 contacts.
- [`preprints/odd-sign-d19-d21`](preprints/odd-sign-d19-d21): start from the Cohn-Li odd-sign configurations. In d19, cut the 20-dimensional configuration by the hyperplane orthogonal to a tetrad T and add one reshaped projected sign vector for each of the 1792 head patterns of the punctured Golay code with a nonzero tail; a choice of half in each of 112 cosets of the tetrad code makes them fit. In d21, keep every base point and add 3840 sign vectors of punctured Golay code words, weighted 2 on one line of the projective plane of order 4 and 3 elsewhere. Preprint posted on Hexagon: [hexagon:2610.00248v1](https://hexagonmath.org/2610.00248v1).
- [`preprints/rattler-d20`](preprints/rattler-d20): a 19,448-point configuration matching the Cohn–Li bound. With the other 18,936 points fixed, each of 512 points can move independently anywhere within chord distance $1/50$ on the unit sphere, including when all 512 move at once.

## Bounds

| Dimension | Best published | Our lower bound | Method | Folder |
|---:|---:|---:|---|---|
| 18 | 7654 (Cohn-Li) | 8358 (tie with Kravatskiy's repository) | Hyperplane section; six bent families on a hexagon | [d18](preprints/hyperplane-section-d18/d18) |
| 19 | 11948 (Ho) | 12460 | Odd-sign hyperplane section plus reshaped projected sign vectors | [d19](preprints/odd-sign-d19-d21/d19) |
| 20 | 19448 (Cohn–Li) | 19448 (tie) | Nonlinear sign vectors; 512 independently movable points | [d20](preprints/rattler-d20/d20) |
| 21 | 29768 (Cohn-Li) | 31560 | Odd-sign base plus line-weighted Golay sign vectors | [d21](preprints/odd-sign-d19-d21/d21) |

## References

- Boon Suan Ho, [A new lower bound for the kissing number in 19 dimensions](https://arxiv.org/abs/2603.10425).
- Henry Cohn and Anqi Li, [Improved kissing numbers in seventeen through twenty-one dimensions](https://arxiv.org/abs/2411.04916).
- Rustem Takhanov and Stanislav Yun, [New lower bounds for kissing numbers in dimensions 25–31](https://arxiv.org/abs/2609.21591).
- Chengdong Ma et al., [Finding Kissing Numbers with Game-theoretic Reinforcement Learning](https://arxiv.org/abs/2511.13391).

## Other GitHub repositories

- [alexlegeartis/KissingNumbers](https://github.com/alexlegeartis/KissingNumbers)
- [k-nic/kissing_d25-31](https://github.com/k-nic/kissing_d25-31)
- [griffinwork40/D21-Kissing](https://github.com/griffinwork40/D21-Kissing)
