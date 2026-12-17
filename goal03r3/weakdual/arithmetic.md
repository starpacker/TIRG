# Integer accumulation correction

The last paragraph of the historical `freeze.md` incorrectly claims
that a signed int64 sum is safe for the full block. The stated guard
only gives $65536\cdot10\cdot2^{46}=5\cdot2^{63}$.
On 2026-12-16 at 14:13 local time the formal main sample had no blocks
and its stage had not started. The independent tail stage was active.
Before launching the main sample the original source was retained at
`center.frozen` with the digest recorded as `center.py` in
`freeze.sha256`. The corrected source is listed in `arith.sha256`.

The same signed log scores, floor lattice, random seeds and statistical
test are used. The modified code checks every block's minimum and
maximum against $11\cdot2^{46}$ in absolute value, saves them alongside
the log digest, and adds 1,024 rows at a time. Each partial sum and
every intermediate subsum has magnitude at most $11\cdot2^{56}<2^{63}$.
Totals are Python arbitrary-precision integers stored as decimal
strings. `center.bounds` already converts the stored entries to Python
integers before summing. This correction uses no new statistical event.
