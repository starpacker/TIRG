# Timing diagnostics only

`python -B speed_diagnostic.py inline alias` compares the original vector kernel
with forced inlining and disjoint output pointers. The auxiliary Horner
variant uses `horner.cpp` for the inner loop. Under seed 1856257 the
three blocks of 128 rows agreed bytewise on all coefficients, metadata
and final 1,001 columns. CPU seconds measured on the shared Windows
machine were:

| block | original kernel | alternate kernel | original grid | alternate grid |
|---|---:|---:|---:|---:|
| 1 | .1875 | .484375 | .109375 | .015625 |
| 2 | .640625 | .53125 | .09375 | .015625 |
| 3 | .640625 | .53125 | .078125 | .000 |

Process times have coarse resolution. The final .000 is below one
timer tick. This does not prove arithmetic equivalence on other data.
The formal run retained the frozen source throughout. Restricting the
three active workers to the three performance cores on logical
processors 6, 8 and 10 at 14:26:44 local time on 2026-12-16 brought
the subsequent wall times down from 321 to 88–106 seconds per block
under the then-current shared load. This setting only applied to the
worker processes and does not enter any scientific calculation.
