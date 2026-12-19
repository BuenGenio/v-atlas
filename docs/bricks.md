# Bricks: the finite pieces of a binary tail

**Standing:** the local rules, the rank theorem, the uniqueness of words, the count law, the occurrence of every
brick, the address lemma and the lower bound on tree height are proved below. They are checked by
`checks/bricks.py` and `checks/catalogue.c`. The upper bounds in the random model are a conjecture. Nothing here
has been refereed. The closest prior work is Salo's, and Salo and Schabanel's, on independent and filling sets of
cells in the three-dot system (see the end of this page).

## The binary tail of V(2, n)

For odd $n \ge 5$ with $n - 1$ not a power of two, $V(2,n)$ has exactly two even terms, $2$ and $2n$
[[Kuca](references.md), Theorem 1.1]. So, beyond its onset, an odd $y$ is admitted iff exactly one of $y - 2$
and $y - 2n$ is a member. Writing $X(t) = [\,y_0 + 2t \in V(2,n)\,]$ for the odd positions,
```math
X(t) = X(t-1) \oplus X(t-n).
```
The tail is a linear recurrence over $\mathbb F_2$. Its state is the window of $n$ consecutive bits, and one period
of the odd terms runs once through one **orbit** of states. Let $d$ be the degree of the minimal polynomial $g$ of
$X$. For the seven certified examples in `certificates/` ($n = 7, 11, 13, 15, 19, 21, 73$), $d = n$. The orbit is
**full** when it consists of all $2^n - 1$ nonzero states, as for $n = 7$ and $15$.

Each occupied position $t$ has exactly one occupied **parent**: $t - 1$ if $X(t-1) = 1$, and $t - n$ otherwise,
since $X(t) = 1$ forces exactly one of $X(t-1)$ and $X(t-n)$ to be 1. Reversed, these edges form the generating
graph of [certificates.md](certificates.md), with increments $2$ (*short* steps) and $2n$ (*long* steps).
Position $t$ has a short child iff $X(t+1) = 1$, and a long child iff $X(t+n-1) = 0$.

A **brick** is the complete subtree below an occupied position off the cycles: all its descendants, with the
record, at every node, of which children are present and which are absent. Let $A$ and $B$ be the largest numbers
of short and of long steps on a path from its root, possibly attained on different paths, and call
$W = A + B + 3$ its **width**.

## Local rules and forbidden shapes

From $X(t) = X(t-1) \oplus X(t-n)$ alone:

- **Rule A.** If $p$ has a short child, that child has a long child iff $p$ has none. *Proof:* the child $p + 1$
  has a long child iff $X(p+n) = 0$, and $X(p+n) = X(p+n-1) \oplus X(p) = X(p+n-1) \oplus 1$ is 0 iff $p$ has no
  long child.
- **Rule B.** If $p$ has a long child, that child has a short child iff $p$ has none. *Proof:* the child $p + n$
  has a short child iff $X(p+n+1) = 1$, and $X(p+n+1) = X(p+n) \oplus X(p+1) = 1 \oplus X(p+1)$.

Consequences:

- **No lone leaf.** By the two rules, a node with exactly one child has a grandchild. So no off-cycle node has a
  leaf as its only child, and no brick has exactly two nodes.
- **No growth by single leaves.** Deleting one leaf of a brick never leaves a brick. Delete a short leaf below
  $p$: the short-child condition of $p$ flips. If $p$ has a long child, Rule B then forces that child's short-child
  condition to flip too. If $p$ has none, Rule A says the deleted leaf had a long child after all. Long leaves are
  symmetric. So bricks only grow by acquiring a parent.

(Independently of these rules, no generating graph contains a diamond, since every node has one parent.)

## The rank of a brick

"Brick $S$ hangs at position $r$" is a set of linear conditions on the state of the recurrence. The **root
condition** is $X(r) = 1$. In addition every node $v$ contributes two **probes**, $X(v+1)$ for its short child and
$X(v+n-1)$ for its long child, each with its prescribed value. The **rank** of $S$ is the dimension of the span of
all these conditions, root condition included, as linear functionals on the states.

**Theorem 1.** A brick of width $W$ has rank $\min(d, W)$.

*Proof.* Let $x$ be the shift. The recurrence gives $x^n = x^{n-1} + 1$, so $x^{n-1}(1 + x) = 1$. Put $z = 1 + x$.
A node reached by $a$ short and $b$ long steps sits at offset $a + bn$, and
```math
x^{a + bn} = x^{a+b}\,\bigl(x^{n-1}\bigr)^{b} = (1 + z)^{a+b} z^{-b},
```
a Laurent polynomial in $z$ whose lowest term $z^{-b}$ and highest term $z^{a}$ both have coefficient 1. The short
probe of that node sits at "$a+1$ short, $b$ long" and spans exponents $-b, \dots, a+1$. The long probe sits at
"$a-1$ short, $b+1$ long" and spans exponents $-b-1, \dots, a-1$. So all the conditions lie in the $W$-dimensional
space $z^{-B-1}\langle 1, z, \dots, z^{W-1} \rangle$.

They span all of it. The root and its two probes give $1$, $1 + z$ and $z^{-1}$, which span the exponents $-1$ to
$1$. Now add the nodes in parent-before-child order. A new node can raise the short maximum or the long maximum by
one, never both. When it raises $A$, its short probe has the new top exponent $A + 1$ with coefficient 1, and all its
other exponents are already spanned. A raised $B$ is handled by the long probe in the same way. By induction the
conditions span exactly the exponents $-B-1, \dots, A+1$.

On the orbit, functionals are polynomials modulo $g$. Since $g$ divides $x^n + x^{n-1} + 1$, its constant term is 1
and $g(1) = 1$, so both $x$ and $z = 1 + x$ are invertible modulo $g$. The span is $z^{-B-1}$ times the polynomials of
degree $< W$ in $z$, which are the polynomials of degree $< W$ in $x$. Their image modulo $g$ has dimension
$\min(d, W)$. $\square$

A tree may have hundreds of nodes, yet it carries exactly as much information as its two path maxima allow, until
the dimension of the state space caps it. In particular the rank is at most $|S| + 2$, because the two paths
that attain $A$ and $B$ have at most $|S| - 1$ edges between them.

**Count law.** On a full orbit, a brick of rank $r$ occurs exactly $2^{\,n - r}$ times per period. Its conditions
are a consistent affine system of rank $r$, so exactly $2^{n-r}$ states satisfy them, and the root condition
excludes the zero state. Every one of these states is a position where $S$ hangs: the conditions grow the tree node
by node, and a cycle position never has a finite subtree. In $V(2,15)$ there are 4,096 leaves, 1,024 two-leaf forks,
and so on down. All 3,616 brick types satisfy the law.

## Words and the catalogue

The proof shows more. The conditions of a brick of width $W$ fix exactly $W$ consecutive bits, the brick's
**word**. The cleanest setting is the **infinite model**, the limit $n \to \infty$, where nothing wraps around.
It is the three-dot system of Ledrappier: a first row of bits, each later row the XOR of neighbouring bits of the row
before (cellular automaton Rule 60/102). In it a node reached by $a$ short and $b$ long steps sits at level $a + b$
and column $a$, its short child is at column $a + 1$ and its long child at column $a$ of the next level, and the word
of a brick is the first-row segment at the columns $-B-1, \dots, A+1$. Conversely the word determines the brick.

**Theorem 2.** In the infinite model, different bricks have different words. In particular a word never contains
two complete bricks.

*Proof.* Suppose one word contains bricks with $B_1 < B_2$. Index columns relative to the word, so that a site
reached by $a$ short and $b$ long steps from a root with long maximum $B$ sits at level $h = a + b$ and column
$u = a + B$. A short step moves one column right, a long step stays put, and every site satisfies
$h \le u \le W - 3$. In the first brick take a path attaining its short maximum. It ends in the last column
$u = W - 3$. In the second take a path attaining its long maximum. It ends on the diagonal $u = h$. At level 0 the
first path is strictly to the left. When either path ends, the first is at least as far right as the second.
Columns change by 0 or 1 per level, so the paths meet. At the first meeting the site has two different occupied
parents, which is impossible: two occupied parents give an empty child. So $B_1 = B_2$, the roots coincide, every
probe agrees and the bricks are equal. $\square$

**Every brick occurs.** The conditions $(1 + z)^{a+b} z^{-b}$ do not depend on $n$. When $W \le d$ they are
independent modulo $g$, so on a full orbit of order $n \ge W$ every brick of the infinite model occurs, exactly
$2^{n-W}$ times.

Bricks can therefore be listed before any seed is chosen. `checks/catalogue.c` tries every first-row word and
placement and counts bricks by exact shape. It also confirms that no shape arises twice, and it checks the table
below.

| Width $W$ | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Bricks | 1 | 0 | 1 | 2 | 2 | 4 | 7 | 10 | 19 | 32 | 55 | 104 |

| Width $W$ | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Bricks | 184 | 338 | 631 | 1,166 | 2,184 | 4,100 | 7,695 | 14,518 | 27,444 | 51,930 | 98,532 | 187,246 |

That makes 396,205 bricks through width 26. The bricks of width at most 15 in $V(2,15)$ are exactly the 421 of the
catalogue, shape by shape, and likewise the 6 of width at most 7 in $V(2,7)$ (`make check`). Neither this sequence
nor its partial sums was in the OEIS as of December 2026. A recurrence or generating function is open.

## Every leaf has an address

**Lemma 3.** Follow the occupied parent back $n - 1$ steps from an occupied position and record 0 for a step of 1
and 1 for a step of $n$. Different positions in one least period get different words. On a full orbit every word
of length $n - 1$ occurs exactly once.

*Proof.* After $j$ steps, $b_j$ of them long, the ancestor sits at offset $-(j + b_j(n-1))$, which is
$x^{-j} z^{b_j}$ in the notation above. Multiplied by $x^{n-1}$ this becomes $x^{\,n-1-j}(1+x)^{b_j}$, whose lowest
power $x^{n-1-j}$ has coefficient 1 and whose degree is at most $n - 1$. For $j = 0, \dots, n-1$ these are
triangular, so they span all polynomials of degree $< n$. Hence the $n$ conditions "this ancestor is occupied"
determine the whole $n$-bit state. Equal words therefore mean equal states, hence equal phases modulo the least
period. On a full orbit there are $2^{n-1}$ occupied states and $2^{n-1}$ words, so the map is onto. $\square$

In the seven certificates all 343,038 occupied positions have distinct addresses. In $V(2,15)$ every 14-bit word
occurs exactly once. A leaf that looks like thousands of others from above is unique when seen from its ancestry.

## The random model: finite trees with infinite mean

Take the infinite model with a first row of independent fair bits. Every later row is then again made of
independent fair bits. Every occupied site still has exactly one occupied parent, and the descendants of a random
occupied root form a random brick.

**Known.**

- *Every tree is finite almost surely.* This is Quint's Proposition 5.3 [[Quint](references.md)].
- *The expected number of descendants at each depth is exactly 1*, by mass transport: each occupied site has
  exactly one ancestor at each earlier level. So the expected size is infinite.
- *$\Pr(\text{height} \ge h) \ge c/\sqrt h$.* Row $t + 1$ determines row $t$ up to complementing the whole row, and
  the two preimages are equally likely, whatever the later rows are. Going back from an occupied site, each step to
  the occupied parent is therefore an independent fair choice between two neighbours. Its ancestor $h$ rows up is a binomial displacement, so a fixed site
  at depth $h$ and offset $\lfloor h/2 \rfloor$ descends from a given occupied root with probability
  $\binom{h}{\lfloor h/2 \rfloor} 2^{-h} \sim \sqrt{2/(\pi h)}$. That event forces height $\ge h$. Hence the expected
  height is infinite, and so is the expected width, since $W \ge \text{height} + 3$.
- *Each brick of width $W$ fixes $W$ independent fair bits*, so
  $\Pr(W \le w \mid \text{occupied root}) = \sum_{j \le w} N_j\, 2^{1-j}$, with $N_j$ the counts in the table above.

**Conjecture.** $\Pr(\text{height} \ge h) \le C\sqrt{\log h / h}$ and
$\Pr(\text{size} \ge s) \le C\, s^{-1/3}(\log s)^{1/3}$.

These are the exponents of the Scheidegger river network and of coalescing random walks. Roy, Saha and Sarkar proved
them for Howard's drainage model [[Roy–Saha–Sarkar](references.md)]. The heuristic: the boundary of a tree is
traced by two neighbouring ancestral lines, whose distance behaves like a lazy random walk until it hits zero. A
proof is open. In simulation (`build/threedot 1600000 2048 1`: about 800,000 roots, a nonlinear random generator):

- $\sqrt h\,\Pr(\text{height} \ge h)$ is 1.37, 1.78, 2.07 and 2.20 at $h = 8, 32, 128, 512$. It is still rising slowly.
- The size tail falls by local exponents $-0.27$, $-0.31$ and $-0.33$ over the decades up to $s = 10^4$.
- The width distribution matches the catalogue formula above to within 0.0006 at every odd $w \le 17$.

The catalogue grows like $N_W \approx 0.37 \cdot 2^W W^{-3/2}$ near $W = 26$, which is what a $W^{-1/2}$ width tail
predicts.

## What the gaps determine

Take a ring of $L$ bits and mark where it has two adjacent zeros. Do the same for the next two rows of the XOR
update. These three masks determine the ring, except for the rotations of the periodic patterns $\dots0101\dots$
($L$ even) and $\dots011011\dots$ ($3 \mid L$). This is checked for every ring of length up to 20
(`checks/rings.py`); no general proof is included here. Rule 60 is known to describe the ground states of the
Newman–Moore triangular spin model [[Newman–Moore](references.md), [Carmona-Pírez et al.](references.md)]. Through
that link, this is a statement about recovering a spin configuration from where one local pattern occurs.

## Prior work

Salo and Schabanel characterise which cell sets fill a triangle in triangle-shaped subshifts such as Ledrappier's
[[Salo–Schabanel](references.md), Theorem 9.5]. The conditions of a brick form a connected set of cells that touches
all three sides of one triangle of side $W$, so their filling results offer another route to the rank $W$ in the
infinite model. Salo's *Cutting corners* treats independent sets in the same system [[Salo](references.md)]. Whether
the word theorem and the catalogue are new needs a specialist's eye. We make no priority claim for them.
