# One template for infinitely many sequences: V(1, m, m+2)

**Standing:** proved for every $m \ge 7$ by an exact computer-assisted argument (`checks/family.py`); not yet
refereed. Independently confirmed by regenerating the sequences for $7 \le m \le 130$.

Most regular sequences are found one at a time. This family is regular for every $m \ge 7$, and every member is
described by the same finite picture: seven blocks of residues whose endpoints move linearly with $m$.

## The theorem

For $m \ge 7$ put $P = 18m - 3$. Then $V(1, m, m+2)$ has least period $P$ and earliest onset $16m - 1$:
```math
V(1,m,m+2) = T \cup \lbrace n \ge 16m - 1 : n \bmod P \in R \rbrace,
```
where, writing $[x, y]$ for the integers from $x$ to $y$,
```math
R = [m+1,\, 2m-1] \cup \lbrace 4m \rbrace \cup [7m-1,\, 8m-2] \cup \lbrace 10m-1,\ 11m-2 \rbrace \cup [13m-2,\, 13m-1] \cup [16m-2,\, 17m-4],
```
```math
T = \lbrace 1, m \rbrace \cup [m+2,\, 2m-1] \cup \lbrace 2m+2,\ 4m-1 \rbrace \cup [4m+1,\, 4m+3] \cup [5m-1,\, 5m] \cup [7m-1,\, 7m] \cup [7m+2,\, 8m-3] \cup \lbrace 8m-1,\ 10m,\ 11m-2,\ 13m-2 \rbrace \cup [13m,\, 14m-3],
```
with $|R| = 3m + 3$ and $|T| = 3m + 7$. The density is $(m+1)/(6m-1)$, which tends to $1/6$. For $3 \le m \le 6$ the
template fails.

**The generating graph** has one cycle, of length $2m$ and winding 1. It climbs the run $[m+1, 2m-1]$ by steps
of 1, jumps by $5m$ to $7m-1$, by $4m-1$ to $11m-2$ and by $5m$ to $16m-2$, climbs to $17m-4$, and returns to
$m+1$ by $2m+2$. The increments add up to $P$. Every other residue hangs in a tree off this cycle. Since $P$ is
odd, the family has infinitely many even terms. Doubled to modulus $2P$, the cycle has $4m$ terms, exactly half
of them even.

## Two clocks

Membership becomes periodic at $16m - 1$. The *reasons* settle exactly $m$ steps later. Give each integer its
**count class**: no representation, exactly one, or more than one.

**Theorem (two clocks).** The count classes are periodic from $17m - 1$ on. Between $16m - 1$ and that point the
only integer whose class differs from the class one period later is $h = 17m - 2$. It has no representation,
while $h + P$ has four. Neither is a member.

For $m = 12$ ($P = 213$), the integers $202, 415, 628, 841, 1054$ have $0, 4, 6, 8, 10$ representations, and none
of them is admitted. Membership at these places is constant, while the counts beneath it keep growing. (The
pattern $2j + 2$ at $h + jP$ is checked for $j \le 7$ and $m \le 130$. The theorem itself asserts only
$j = 0, 1$.)

## The shape of the void

A large integer can fail to be admitted in two ways: it has no representation, or it has too many. Membership
hides the difference. For $n \ge 5P$ the residue of $n$ decides which (see the proof below).

**Theorem (the void).** For $n \ge 5P$ the number of representations depends only on $n \bmod P$ whenever it is
bounded, and the residues fall into five classes:

| Representations for $n \ge 5P$ | Number of residues | Which |
|---|---:|---|
| 0 | $3m - 8$ | $H$ |
| 1 | $3m + 3$ | $R$, the occupied classes |
| 2 | 7 | $m,\ 4m+1,\ 10m-2,\ 10m,\ 13m,\ 16m-3,\ 17m-3$ |
| 4 | 1 | $7m - 2$ |
| unbounded, growing with $n$ | $12m - 6$ | $R + R$ |

Moreover $H$ is a reflection of the occupied set. Let $I$ be the occupied residues whose two neighbours are also
occupied: the runs of $R$ with their endpoints removed. Then
```math
H = (12m - 1) - I \pmod P,\qquad\text{so}\qquad |R| - |H| = 11.
```
A three-point local test on the membership pattern, followed by a reflection, locates every residue where
addition fails completely. The interiors $[m+2, 2m-2]$, $[7m, 8m-3]$ and $[16m-1, 17m-5]$ reflect to
$[10m+1, 11m-3]$, $[4m+2, 5m-1]$ and $[13m+1, 14m-3]$.

Because a reflection reverses every difference, $H$ and $I$ have identical pair statistics at every lag. A single
oriented triple tells them apart: the pattern $(x,\ x + 6m - 2,\ x - 3m)$ occurs $m - 3$ times in $I$ and never in
$H$ (checked for $7 \le m \le 130$).

## How it is proved

*From finite to infinite.* Put $S = T \cup [16m-1, 17m-4]$, the candidate below $P$; then $S \subset (0, P)$. Let
$n \ge 5P$. No two elements of $S$ sum to $n$. A pair with one element $s \in S$ has its partner $n - s > 4P$ in
the periodic part, so the number of such pairs depends only on $n \bmod P$. A pair of two terms $\ge P$ exists only
if $n \bmod P = r + r'$ with $r, r' \in R$. In that case write $n = r + r' + jP$. As $r + r' < 2P$, $j \ge 4$, and
```math
\lbrace r + P,\ r' + (j-1)P \rbrace \quad\text{and}\quad \lbrace r + 2P,\ r' + (j-2)P \rbrace
```
are two such pairs. They are different, since equality would force $r - r' = (j - 3)P$ with $|r - r'| < P$. Hence
the count, capped at 2, is periodic from $5P$ on. It is therefore enough to check the rule for $m + 3 \le n < 6P$,
and induction on $n$ does the rest. The same argument, with the count capped at 5, reduces the clock and the void
to finite ranges.

*Counting on intervals.* Below $6P$ the candidate is 50 intervals: the 15 of $S$ and five translates of the seven
of $R$. For intervals $[l, u]$ before $[v, w]$, an integer $n$ has at least $j + 1$ representations $x + y$ ($x$ in
the first, $y$ in the second) exactly when $l + v + j \le n \le u + w - j$ and both intervals have more than $j$
elements. For one interval paired with itself ($x \le y$) the range is $[2l + 2j,\ 2u - 2j]$, provided
$u - l \ge 2j$. Every capped count is a sum of indicator functions of such ranges.

*All $m$ at once.* The endpoints are affine in $m$. `checks/family.py` sweeps the breakpoints for each
$m = 7, \dots, 47$ and then once symbolically for $m = 48 + q$, with $q$ standing for every integer $q \ge 0$. Two
affine breakpoints are compared only if their order is the same for all $q$, and the program stops otherwise.
The sweep proves membership (the rule at every $n < 6P$), the clock (counts at $t$ and $t + P$ for
$16m - 1 \le t < 5P$) and the void (the class of every residue, from $R + R$ and the multiset $T + R$). The
program also checks the following:

- the seeds open $T$, and nothing else of $T$ lies below $m + 2$;
- the least period, from $[7m-1, 8m-2]$, the unique longest run of $R$ on the circle;
- the earliest onset, from $16m - 2 \in R \setminus T$;
- the generating graph, from one parent for each run start, read off as one cycle of length $2m$ and winding 1.

*Controls.* The script moves each lower end, each upper end and each whole interval of $T$ and $R$ by one, in
both directions, and checks that all 82 changed descriptions fail, with the size test switched off. The `--brute`
option regenerates the sequences by the greedy rule and compares every statement, and confirms that the template
fails for $m = 3, \dots, 6$. `make check` covers $m \le 40$ and `make long` covers $m \le 130$.

## Where it sits

This is a three-seed family, so it lies outside Kuca's conjectures, which concern pairs. Its value is as a
calibration object: an infinite family whose every member is known exactly. It also shows that a regular
sequence can carry a second, slower clock and a void with a geometry of its own.
