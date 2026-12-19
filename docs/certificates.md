# Finite certificates for infinite sequences

## The rule

Fix positive integers $s_1 < \dots < s_k$ with greatest common divisor 1. The sequence $V(s_1,\dots,s_k)$
starts with exactly these numbers. Every integer $n > s_k$ is then examined in increasing order and admitted
when it has **exactly one** representation $n = x + y$ with $x \le y$ and both earlier terms. Equal summands are
allowed: $8 = 4 + 4$ is a representation in $V(4,5)$. With two seeds this is Kuca's $V$-sequence $V(a,b)$
[[Kuca](references.md)]. The classical Ulam sequences $U(a,b)$ require $x < y$ instead.

A sequence is **regular** when its membership indicator is eventually periodic. For a regular sequence we
write $P$ for the least eventual period, $n_0$ (or $s$) for the earliest integer from which membership repeats
with period $P$, and $N$ for the number of terms in one period. Kuca calls $N$ the *period* and $P$ the
*fundamental difference*. We use $P$ for the period because membership is what we compute.

## Certificates

A **certificate** proposes
```math
\mathcal A = T \cup \lbrace n \ge n_0 : n \bmod P \in R \rbrace,\qquad T \subset [1, n_0),\quad R \subseteq \mathbb Z/P,
```
where $T$ starts with exactly the seeds and $n_0 > s_k$. In the lemma, $n_0$ is any such threshold and $P$ any
period; whether they are the earliest and the least is checked separately (below). Put
$R + R = \lbrace r + r' \bmod P : r, r' \in R \rbrace$ and $f(c) = |\lbrace t \in T : c - t \in R \rbrace|$.

**Lemma 1.** Let $L \ge \max(2\max T + 1,\ \max T + n_0)$ and suppose that

1. the rule holds for $\mathcal A$ at every $n \in (s_k, L]$, members and non-members alike;
2. for every residue $c$: $c \in R$ if and only if $c \notin R + R$ and $f(c) = 1$;
3. every $c \in R + R$ has two tail terms $x \in \mathcal A$ with $n_0 \le x \le \lfloor (L+1)/2 \rfloor$ and $c - x \in R$.

Then $\mathcal A = V(s_1, \dots, s_k)$.

*Proof.* Induction on $n > L$, assuming that $\mathcal A$ and the sequence agree below $n$. Since $n > 2\max T$, no
two terms of $T$ sum to $n$. Let $c = n \bmod P$.

- If $c \in R + R$, take the two terms $x_1 < x_2 \le \lfloor (L+1)/2 \rfloor \le n/2$ of condition 3 and put
  $y_i = n - x_i$. Then $y_i \ge n/2 \ge x_2 \ge n_0$ and $y_i \equiv c - x_i \in R$, so $y_i \in \mathcal A$ and
  $y_i < n$. The pairs $\lbrace x_1, y_1 \rbrace$ and $\lbrace x_2, y_2 \rbrace$ have different smaller elements,
  so $n$ has two representations and is rejected. By condition 2, $c \notin R$, so $n \notin \mathcal A$.
- If $c \notin R + R$, no two tail terms sum to $n$. Every representation therefore pairs some $t \in T$ with
  $y = n - t$. As $n > \max T + n_0$ we have $y > n_0$, so $y \in \mathcal A$ exactly when $c - t \in R$. Different
  $t$ give different pairs, because $t < n_0 < y$. The number of representations is $f(c)$. So $n$ is admitted iff
  $f(c) = 1$, which by condition 2 holds iff $c \in R$, that is, iff $n \in \mathcal A$. $\square$

When $L \ge 2n_0 + 4P$, condition 3 holds automatically: for $c = r + r'$, the least $x \ge n_0$ with $x \equiv r$,
and $x + P$, both lie below $n_0 + 2P \le \lfloor (L+1)/2 \rfloor$. That is the original form of the lemma, and
lemmas of this kind are used elsewhere for Ulam-type sequences (compare [[Shostka](references.md), Lemma 10.3], for
distinct summands). Condition 3 matters when $P$ is large. For $V(2,19)$, with $n_0 = 39$ and $P = 826{,}770$, the
original bound asks for a check through $3{,}307{,}158$, while condition 3 already holds with $L = 298$. The
committed certificate uses the larger bound anyway.

Nothing in the proof uses the number of seeds, so the lemma covers $V(s_1,\dots,s_k)$ unchanged.

## When there are only finitely many even terms

Storing $T$ is impractical when the transient is long: $V(15,23)$ has nearly fifteen million terms before its
onset. When the even terms are finite in number, the certificate can be replaced by regeneration.

**Lemma 2.** Let $a < b$ be coprime seeds. Let $s > b$, let $P > 0$ be even, $m > 0$, $H = s + m$ and
$L = H + P - 1$. Compute the true membership $A$ of $V(a,b)$ through $L$ and suppose that

1. every even member found is less than $s$ and at most $m$;
2. $A(i) = A(i + P)$ for $s \le i < H$;
3. every even $n \in [H, L]$ has two distinct odd members $x \le m$ with $2x < n$ and $A(n - x) = 1$.

Then $A(n) = A(n + P)$ for every $n \ge s$.

*Proof.* Extend the block $[s, s + P)$ periodically. By condition 2 the extension agrees with $A$ through $L$, even
when $m > P$. By condition 1 it contains no even term at or beyond $s$. Every target beyond $L$ is $n + jP$ for
some $n \in [H, L]$ and $j \ge 1$, and $n + jP$ has the parity of $n$ because $P$ is even.

- For odd $n$, every representation pairs one of the finitely many even terms $e \le m$ with the odd term
  $n - e \ge s$. That partner stays in the extension under shifts by $P$, so the count at $n + jP$ equals the
  count at $n$.
- For even $n$, the two witnesses of condition 3 persist at $n + jP$, since their partners $n - x \ge s$ shift
  with the target. Every such target is rejected, consistent with the extension having no late even terms.

So the extension obeys the rule at every later target, and induction finishes the proof. $\square$

**Least period and earliest onset.** $P$ is the least period iff the block of length $P$ is not invariant under a
shift by $P/q$ for any prime $q \mid P$. The onset is the earliest iff membership at $n_0 - 1$ and at
$n_0 - 1 + P$ differ, because every eventual period is a multiple of the least one. Both are checked for every
certificate and every case here (`verify.py --strict`, `kuca_pairs`).

## The generating graph

Under condition 2 each $c \in R$ has exactly one $t_c \in T$ with $c - t_c \in R$. Draw the edge $c - t_c \to c$
and give it the *increment* $t_c$. Every residue has in-degree one, so the reversed graph is a function on $R$:
each component is one directed **cycle** with trees hanging from it. Around a cycle the increments add up to $kP$
for some **winding** $k \ge 1$. In the integers, following $n \mapsto n - t_{n \bmod P}$ walks down a tree to the
cycle, and one turn of the cycle descends by exactly $kP$. Viewed modulo $qP$, a cycle of length $\ell$ and
winding $k$ splits into $\gcd(k, q)$ cycles of length $q\ell/\gcd(k,q)$.

**Parity.** A residue modulo an even $P$ has a parity. Modulo an odd $P$ it does not, since $n$ and $n + P$
differ. A regular sequence has infinitely many even terms iff $P$ is odd or $R$ contains an even residue. With an
odd $P$ and winding 1, the doubled cycle has exactly half its terms even.

## The programs

| Program | Role |
|---|---|
| `src/vscan.c` | The search. It generates the sequence through a limit (bitset or scan engine), finds the eventual period, tests conditions 2 and 3 by exact number-theoretic transforms and writes a certificate. It is **not trusted**. |
| `src/verify.py` | The checker. It reads a certificate and the definition of $V$ and nothing else, and uses the Python standard library only. It counts representations exactly, from the square of the membership polynomial computed in decimal arithmetic, and cross-checks with nested loops for small $L$. It tests conditions 1–3, the least period and the earliest onset (`--strict`), and the parity of the tail. |
| `checks/kuca_pairs.c`, `checks/kuca_pairs.py` | Lemma 2 by regeneration. The C program handles the seven odd-seed pairs of [kuca.md](kuca.md) or any pair given on the command line. The Python program is a second implementation for the smaller pairs. |
| `checks/graph.py` | The generating graph of a certificate: cycles, windings, depth, increments, parity. |

The search and the checker share no code. A certificate is JSON (`certificates/`), from 388 bytes for $V(2,7)$ to
1.4 MB for $V(2,19)$. Its fields are `seeds`, `n0`, `period`, `verified_through` (the bound $L$), `prefix` (the
list $T$) and `residues` (the list $R$).
