# Open questions

Each claim carries one of six standings: *observation*, *hypothesis*, *conjecture*, *verified within bounds*,
*proved* or *disproved*. Only the last two close a question, and everything proved here is unrefereed. A question
that comes with no claim is marked *open*. When a count is quoted as evidence, its denominator is the population
that can actually carry evidence.

## Kuca's conjectures

**1. Is every pair in Kuca's list regular?** — *conjecture* (Kuca, Conjecture 1.1, the direction that survives).
The list is $(1,2)$, $(1,3)$, and $a$ even with $b > 2a$ odd. Kuca proves the case $V(2,n)$ with $n - 1$ not a power
of two. Other pairs can be certified one at a time with `vscan` and `verify.py`, but no further infinite subfamily
is settled.

**2. Does $V(2,n)$ have exactly the three even terms $2$, $2n$ and $2n^2 + 2$ when $n - 1$ is a power of two?** —
*conjecture* (Kuca, Conjecture 3.1). True for $n = 5$: $V(2,5)$ is regular from 2,078 with period 694, and its even
terms are 2, 10 and 52 (`certificates/2-5.json`). Open from $n = 9$ on.

**3. Is $V(4,5)$ the only regular pair with infinitely many even terms?** — *observation*: it is the only one we
know.

## Generating cycles

**4. Is every generating cycle of a regular pair $V(a,b)$ made of odd residues only?** — *hypothesis*. For pairs
with finitely many even terms this is automatic: the period is even and no tail residue is even. So the
evidence-carrying population is the regular pairs with infinitely many even terms. That population has one member,
$V(4,5)$, and its only cycle is all-odd. With three seeds every combination occurs:

- $V(1,14,19)$ has a single cycle of mixed parity, with winding 3;
- $V(8,13,14)$ has four cycles, two all-odd and two all-even;
- $V(2,7,10)$ has two mixed cycles and one all-even.

See `certificates/` and `checks/graph.py`.

**5. Can a cycle wind around the period more than once?** — *proved*, by example. $V(6,17)$ has one cycle of 94
residues with winding 2 and $P = 2{,}224$. $V(6,19)$ has one cycle of 298 with winding 2 and $P = 7{,}274$. Both
certificates are included.

## Families

**6. Do the formulas for $V(8,\ 10 + 16k,\ 19 + 24k)$ hold for every $k \ge 0$?** — *conjecture*, verified for
$k \le 3$. The conjectured values are:

- $P = 540 + 736k$ and onset $624 + 888k$;
- $107 + 142k$ occupied classes, $48 + 66k$ of them even;
- one all-odd cycle of length $44 + 32k$ and winding 1, and depth $39 + 24k$;
- exactly **one** edge that changes parity, from $529 + 712k$ to $66 + 80k$ with increment $77 + 104k$.

Since the cycle is odd, every one of the even classes descends through that single edge. Like $V(4,5)$, these
sequences have an even period, infinitely many even terms and an all-odd cycle. `make check` confirms all the values
for $k = 0, \dots, 3$. A uniform proof is open.

**7. Does $V(42, b)$ split into two infinite branches?** — *verified within bounds*. For $b$ coprime to 42 the
proposal is $P = 2b$ and:

- for $b \equiv 1 \pmod 4$, $b \ge 185$: onset $7775b + 8233$ and $(b - 81)/2$ occupied classes;
- for $b \equiv 3 \pmod 4$, $b \ge 391$: onset $16941b + 16633$ and $(b - 183)/2$ occupied classes.

In both branches the even terms are exactly the 24 numbers $2b$, $42 + 4ib$ ($0 \le i \le 10$), $42 + (50 + 8i)b$
($0 \le i \le 4$) and $126 + (102 + 4i)b$ ($0 \le i \le 6$). Each case is a finite check by Lemma 2 with witness bound
$m = 180b$, for example `build/kuca_pairs 42 853 6640308 1706 153540`. We have checked $b = 853, 1009, 2017, 4001$
and $859, 1019, 2003, 4003$. A proof for all $b$ is open.

**8. Does the second clock of $V(1,m,m+2)$ occur elsewhere?** — *open*. Membership settles $m$ steps before the
count classes (none, one or many representations) do ([family.md](family.md)). We do not know how common such a lag
is.

## Bricks and the random model

**9. What is the generating function of the brick catalogue?** — *open*. The counts through width 26 are in
[bricks.md](bricks.md). The random model gives $F(1/2) = 1/2$ for $F(x) = \sum_W N_W x^W$, since the trees are finite
almost surely. The radius of convergence is $1/2$, and $F'$ diverges there because the expected width is infinite.

**10. Do the tails of height and size in the three-dot model decay like $h^{-1/2}$ and $s^{-1/3}$, up to
logarithms?** — *conjecture*. The lower bound $c/\sqrt h$ for height is proved in [bricks.md](bricks.md). For size,
the trivial bound $\text{size} > \text{height}$ gives only $c/\sqrt s$. The upper bounds are open.

**11. Do three masks of empty pairs determine a ring?** — *verified within bounds*. The exceptions are the rotations
of $01$ and $011$. Checked for every ring of length up to 20. A proof for all lengths is open here.
