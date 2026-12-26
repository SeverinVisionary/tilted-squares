# Tilted Squares Win: certificates and programs

In this folder "the paper" means the complete proof, `../proof/squares78-proof.pdf`. Numbers of lemmas and propositions are those of that text.

For the paper "Tilted Squares Win: The Largest Squares Covered by Seven and Eight Unit Squares" by Hanyu Yang.

**Theorem.** The largest square that seven unit squares can cover has side 3/2 + sqrt(2)/2, and for eight it is 1 + sqrt(2). Both best coverings, found by Trevor Green in 2000, are the only ones up to symmetry.

| command | checks | needs | time |
|---|---|---|---|
| `./verify.sh` | all certificates with the first program, in whole numbers: Propositions 3, 4, 8 and 9 for seven and eight tiles, and the known case of three tiles | bash, g++, python3 | about a minute |
| `./altered.sh` | certificates altered on purpose are rejected | bash, g++, python3 | about two minutes |
| `./second.sh points` | Propositions 3 and 4 with a second program, in exact arithmetic | python3, numpy | about a minute |
| `./second.sh search7` | Propositions 8 and 9 for seven tiles with the second program, which finds its own boxes and inequalities; floating-point numbers rounded outwards | python3, numpy, scipy, python-flint | 9 core-minutes |
| `./second.sh search8` | the same for eight tiles | the same | 70 core-minutes |

`./verify.sh` ends with `ALL ACCEPTED`. `./second.sh points` prints `pattern classes refuted: 17` and `19` and twice `chain ok`. The searches of the second program end with `SECOND CHECK PASSED`.
Used with Python 3.13, numpy 2.5, scipy 1.18, python-flint 0.9 and g++ on 64-bit Linux (the C++ programs need 128-bit integers).

In this folder a *pattern* is a matching in the 3 x 3 grid graph, as in section 2 of the paper.

- `first/`: first program (`src/exact.cpp`, `exact/leafcheck.cpp`, the four `check_*.py`, and `exact/wellformed.py`, which refuses malformed files), and `altered.py`.
- `second/`: second program, written separately. It shares no code with the first. Its two searches rest on the lists of Proposition 4 and on the hand-proved parts of the paper, as the first program does.
  With the environment variable `SLACK=k`, `second/points.py` accepts only if every weight inequality holds with more than `k` to spare. It accepts all files for seven tiles with `SLACK=7599` and all for eight with `SLACK=453`.
- `certs/`: for seven, eight and three tiles the weights and forced points of the excluded patterns, the chain of forced points, and the search tree with its multipliers. The programs that found the certificates are not included; nothing depends on them.

**Format.** Points of a chain or pattern file are numbers `q` for the point `(i,j)` with `i = 2*(q // 49)`, `j = 2*(q % 49)`, in units of side/96. A tree node is `lp` (refuted by the weights that follow), `pt` (some points are forced, then a point that no tile can hold), `br` (which tile holds this point? one child for each tile that the weights have to exclude and one that continues; all other tiles are excluded by geometry) or `green` (end of the chain).
In `local.json.gz` a node has rounds of bounds `[variable, sign, bound, multipliers]`, or a contradiction (`empty`: a combination that is negative; `pt`: a point that no tile can reach), and is then split. Bounds are integers in units of 2^-40; the variables are the two coordinates and the angle of each tile, in the order given in `check_local.py`, and the side.
The entry `"closed": false` in a chain file is not used. It says that the search which wrote the file ended with a surviving list of points, as it should.

The checker `check_local.py` also accepts a slightly weaker hypothesis than Lemma 7 for crossings on a side of the container (function `inside`). The certificates for seven and eight tiles do not use this; the test with three tiles does, and there the checker also uses the mirror symmetry of the covering. A pair of two sides of the container in a list of crossings stands for a corner of the container, where Lemma 6 applies.

**How this was made.** The arguments and all programs were produced by large language models (Claude, by Anthropic), directed by the author. No person has checked the proof.

Licence: MIT.
