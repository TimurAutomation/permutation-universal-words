# Eleven-letter proof: excluding length 99

Run python -B replay.py from this directory. The six RUP refutations are checked
with Python and python-sat (tested with Python 3.14 and python-sat 1.9.dev25).
The option --witness-only uses only the standard library. The published upper
witness is by Kumar Aman, OEIS A062714, https://oeis.org/A062714.

Smaller exact values and complementary cuts use Jason Davies's ten-letter
proof, https://hexagonmath.org/2611.00630v1. The proof here independently
establishes the sole seven-letter frequency obstruction it uses; it neither
redistributes nor relies on accepting Davies's profile catalogue. The final
direct verifier checks all ten surviving cuts from their actual gap columns.
The length-100 existence question remains open.
