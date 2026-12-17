# Family bounds and structural checks

Use a C++17 compiler and Python 3.14 or a compatible version.

1. Compile: g++ -O3 -std=c++17 verify-cut-bounds.cpp -o verify-cut-bounds
2. Run: ./verify-cut-bounds cut-boundary-candidates.txt > rebuilt-cut-bounds.txt
   Compare the resulting 142 rows to cut-bounds.txt. The program identifies
   two rejected end-flagged candidates on stderr; neither row is assumed in
   any proof here. The 142 certified rows use only the seven-letter vector
   excluded by the eleven-letter replay. Actual cut tests use the published
   length-101 witness as a positive control.
3. Obtain Kumar Aman's literal witness file from
   https://oeis.org/A062714/a062714_1.txt and save it under the basename
   2026-12-15--uw-family-A062714-witnesses.txt in this directory.
   The required SHA-256 is
   6972c2bb7440d19c3458b3f3a87cc07a25d8276f4b95afc8cc1d3288ff67ab2e.
   See https://oeis.org/A062714 and the OEIS CC BY-SA 4.0 terms.
   The archive does not redistribute Aman's checker; transfer.py reads
   only literal list values with Python's AST parser, not executable code.
4. Run each command on its shipped output to compare the exact scientific
   data. A temporary name instead regenerates the JSON.

python -B 2026-12-15--uw-family-length117-excluded.py 2026-12-15--uw-family-length117-excluded.json
python -B 2026-12-15--uw-family-paired-projection-composition.py 2026-12-15--uw-family-paired-projection-composition.json --max-n 30
python -B 2026-12-15--uw-family-pointed-lattice-dual.py 2026-12-15--uw-family-pointed-lattice-dual.json
python -B 2026-12-15--uw-family-mixed-gap-path.py 2026-12-15--uw-family-mixed-gap-path.json

The first command proves the minimum-frequency prerequisite with five
arbitrary-pivot traces and excludes all 336 length-117 cases. The weaker
scalar test deliberately leaves three cases, a control showing why the
additional cuts are used. The next command recomputes the bound matrix.
The third checks pointwise residuals, bridge ranks, and interval optimization
on finite controls. The last checks the six mixed (2,3) skeleton types,
their exact finite certificates, and the five-step shift. The proofs of the
all-size claims are in the article.
