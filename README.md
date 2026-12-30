# A lower bound for monochromatic four-term progressions in two-colored intervals

**Kenny Choi · Preprint v1.0 · Computational companion**

[Read the preprint and download the archived companion](https://doi.org/10.5281/zenodo.25790553)

In any two-coloring of the integers from 1 to n, count each monochromatic progression of length four once, with positive step. Minimize the count over colorings, divide by n² and take the limit inferior. The paper gives a lower bound of **0.006353578801739**, greater than 1/158. This result concerns the fixed length four. The general question in Erdős Problem 1186 remains open.

## Start with sixteen signs

Two collections of progressions may each admit a cheap coloring while requiring incompatible signs where they meet. Section 2 illustrates the obstruction on a word of length 16. In units of 1/10000, the minimum for steps 1 through 4 is 47442, and the minimum at step 5 is zero. The joint minimum is 53792. The program enumerates the 32768 words with first sign positive. The gap is 6350. Section 6 proves why it contributes on an interval of steps.

Use a new output directory for each command. From this directory, with Python 3.12 and the two local files described below, run

```sh
python3 -B run.py --inputs inputs --out small --example
```

Only Python's standard library is needed for this example. The final line of `small/example.log` should read `gap in units 1/10000 6350`.

## External inputs

The data are from elcontemplador, [Three matchings on a four-term progression](https://github.com/elcontemplador/erdos-1186-progressions/blob/a5ce153b19e2e518b6b30b8480a8626f80a71eda/four/FOUR.md), commit `a5ce153b19e2e518b6b30b8480a8626f80a71eda`. They supply the matching weights, the fine-grid diagonal and the signed prices. The sixteen-step decomposition, lane relaxation, transfer rule and ordinary interpolation mesh also follow that work. See Sections 1, 4, 5 and 7 for their role and the earlier contributions of Dano and David Rosa.

The files remain external. Save the **raw bytes** of the two linked JSON files in `inputs/` with these names. The runner checks both SHA-256 digests before creating the output directory.

| File | SHA-256 |
| --- | --- |
| [weights.json](https://github.com/elcontemplador/erdos-1186-progressions/blob/a5ce153b19e2e518b6b30b8480a8626f80a71eda/four/weights.json) | `16a49f7c19794200bfae1c66017be8ee6ec9748b68edb11674b85c0ea718a071` |
| [transfers.json](https://github.com/elcontemplador/erdos-1186-progressions/blob/a5ce153b19e2e518b6b30b8480a8626f80a71eda/four/transfers.json) | `4c0c0df398a2068c2c71b1484569fd0e95232a25f776d6368e98cf820d6c1ce5` |

Alternatively, replace `--inputs inputs` with `--fetch` to request the same pinned files from raw.githubusercontent.com. A network failure or a mismatch stops the run. An HTML page or a reserialized copy of a JSON file will fail the check. A local copy of the exact inputs permits offline verification. Preserve it separately if long-term access matters.

## Reproduce the bound

The tested system used 64-bit little-endian macOS on arm64, CPython 3.12.14, NumPy 2.3.5 and Apple Clang 17.0.0. Use a POSIX environment with a C++17 compiler supporting `__int128` and `-ftrapv`. Set `CXX` to one compiler executable if `c++` is unsuitable. Allow several GB of available memory for the dense matrices. A complete test took about a minute on the reference system. Hardware and numerical libraries affect the runtime.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B run.py --inputs inputs --out results
```

Skip the first three commands if the dependency is installed. Keep assertions enabled. The runner copies the checked inputs and verification sources into the new directory. It compiles the programs and regenerates all jobs, bounds and matrix factors. No saved minima or precomputed search lists are read. Two `reject 0 0` messages are expected from intentionally damaged matrix factors, one per grid. Require exit status zero and the final `Checks passed` line. After a failure, inspect the logs and use a fresh directory for any retry.

### What to compare

All lower estimates below are rounded down to 15 places. The decimal approximations on the console have extra digits. Compare the integer floors in `report.log` at scale 10¹⁵.

| Calculation on the 5760-cell grid | Lower estimate | Printed integer |
| --- | ---: | ---: |
| Reconstructed comparison from the cited matching method | 0.005777842920327 | 5777842920327 |
| Joint minimization with the same error allowance | 0.006352329602746 | 6352329602746 |
| Joint minimization with integrated boundary loss | 0.006353578801739 | 6353578801739 |

Over 99% of this gain comes from requiring a consistent coloring, first within ordinary short words and then across selected multiples of the step. A smaller gain comes from computing the coefficient discrepancy more tightly. The comparison uses the same interval count and normalization throughout. It makes no claim of priority.

| Paper | Programs under `code/` | Evidence in the output directory |
| --- | --- | --- |
| §2 | `example.py` | `example.log` includes the winning words and counts. |
| §§3–6 | `plan.py`, `words.cpp`, `combine.py` | `jobs.in`, `minima.dat`, `total5760.log` contain the mesh jobs, minima, short witnesses and exact rational totals. |
| §§4–6 | `second.py`, `second.cpp` | `second.in`, `second.dat`, `second.log` cover the reverse search, comparison of 10024 cases and Simpson integration. |
| §7 | `matrix.py`, `gram.cpp`, `residue.py` | `gram2880.log`, `gram5760.log`, `residue.log` record six integer tests, two corruption controls and residue checks. |
| §8 | `area.py`, `overlap.py` | `area96.log`, `area2880.log`, `area5760.log`, `overlap.log` give the two error integrations. |
| §§3–9 | `attack.py`, `report.py` | `attack.log` tests small cases and boundary errors. `report.log` checks the gain by integrating the excess over separate minima and prints the final comparisons. |

The first search reads literal signs. The second extends suffixes in the opposite direction using relative signs. They share the mathematical model and inputs. Witnesses establish attainability. The recurrence and pruning argument give the lower certificates. The two integration methods agree as rational numbers. Floating-point Cholesky only proposes integer factors, which are streamed to an exact verifier and discarded. Different numerical libraries can yield different factors and squared norms. Each factor must pass the strict inequality of Section 7. A failed proposal leaves that run inconclusive. The programs use integer or rational arithmetic for all decisive comparisons.

## Rebuild the paper

The typesetting source and layout are in [paper/](paper/). With Tectonic 0.17.0 and a populated TeX cache, run

```sh
cd paper
SOURCE_DATE_EPOCH=1798588800 tectonic -C --untrusted paper.tex
```

The epoch fixes the build timestamp. Omit `-C` if standard TeX packages must be obtained. The tested system had STIX Two Text, Georgia and Helvetica. Font substitutions and engine differences can change page breaks or PDF bytes. The mathematical check is separate from typesetting.

## Citation, provenance and review

Kenny Choi. *A lower bound for monochromatic four-term progressions in two-colored intervals*. Preprint v1.0. [https://doi.org/10.5281/zenodo.25790553](https://doi.org/10.5281/zenodo.25790553) · [ORCID](https://orcid.org/0009-0005-0184-8323) · [Citation file](CITATION.cff).

Kenny Choi directed the work. OpenAI Codex (GPT-6) developed the consistency argument, wrote and ran the programs and prepared the manuscript. Both calculations were produced in the same conversation with prior exposure to the result. This is computer-assisted work checked by self-review. No independent verification or formal peer review has taken place.

See [NOTICE.md](NOTICE.md) for credit and license scope. The original paper and explanatory documentation use CC BY 4.0. The original software uses the [MIT license](LICENSE). These terms do not license the external inputs.
