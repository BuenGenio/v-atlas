# Counterexamples to two conjectures of Kuca

**Standing:** proved by finite computation (Lemmas 1 and 2 of [certificates.md](certificates.md)); not yet
refereed.

## The conjectures

Borys Kuca's paper *Structures in additive sequences* introduces the $V$-sequences and proves that $V(2,n)$
is regular for odd $n \ge 5$ with $n - 1$ not a power of two [[Kuca](references.md), Theorem 1.1]. It also records
Finch's theorem: *a $V$-sequence with only finitely many even terms is regular* (Theorem 2.3). Two conjectures in
the arXiv text (v1, 2018) concern us here.

> **Conjecture 1.1.** Let $a, b$ be relatively prime. Then $V(a, b)$ is the union of finitely many arithmetic
> progressions if and only if $(a, b) = (1, 2)$, $(a, b) = (1, 3)$ or $a$ is even and $b > 2a$ is odd.

> **Conjecture 2.1.** Let $a < b$ be relatively prime positive integers. Then the Ulam sequence $U(a, b)$
> (respectively, the $V$-sequence $V(a, b)$) is regular if and only if $U(a, b)$ (respectively, $V(a, b)$) has
> finitely many even terms.

In Conjecture 1.1 we read "the union of finitely many arithmetic progressions" as *eventually periodic*. A finite
set is itself a finite union of one-term progressions, so the literal wording says the same thing. This reading
agrees with Kuca's Definition 2.1 of regularity and with his Theorem 1.1, whose sequences have finitely many
isolated even terms. We have not seen the journal version (Acta Arithmetica 186, 2018), and its wording should be
compared before these statements are quoted from it.

## The result

**Theorem.** The eight sequences below are regular with the stated parameters. $V(4,5)$ has infinitely many even
terms. Each of the other seven has only finitely many, listed in full.

| Seeds | Onset $s$ | Period $P$ | Terms per period $N$ | Terms below $s$ | Even terms |
|---|---:|---:|---:|---:|---|
| (4, 5) | 433 | 202 | 33 | 86 | infinitely many |
| (7, 9) | 170,520 | 2,218 | 334 | 24,798 | 14, 16, 18, 60, 68, 136 |
| (7, 13) | 14,062,568 | 575,430 | 77,928 | 1,903,890 | 14, 20, 26, 68, 92, 96, 226 |
| (9, 13) | 16,434 | 404,918 | 58,593 | 2,366 | 18, 22, 26, 80, 96, 116 |
| (9, 17) | 5,781,016 | 23,120 | 3,088 | 775,396 | 18, 26, 34, 88, 120, 124, 160 |
| (11, 19) | 6,368,910 | 8,921,640 | 936,344 | 669,088 | 22, 30, 38, 104, 136, 148, 192, 212, 236, 280, 362, 406 |
| (15, 17) | 112,012,438 | 768 | 138 | 13,467,889 | 30, 32, 34, 124, 132, 184, 200, 244, 268 |
| (15, 23) | 136,642,014 | 23,466,656 | 2,558,217 | 14,888,166 | 30, 38, 46, 136, 168, 196, 256, 260, 316, 352, 376 |

In every row $P$ is the least period and $s$ the earliest onset.

**Consequences.**

- *Conjecture 2.1, $V$ part, is false in the direction "regular $\Rightarrow$ finitely many even terms".*
  $V(4,5)$ is regular and contains $470 + 202k$ for every $k \ge 0$. The other direction is Finch's theorem. The
  question for Ulam sequences $U(a,b)$ is untouched.
- *Conjecture 1.1 is false in the direction "regular $\Rightarrow$ $(a,b)$ is in the list".* $V(4,5)$ has
  $b < 2a$, and the other seven have an odd first seed greater than 1. The converse, that every pair in the list
  is regular, remains open beyond $a = 2$ ([questions.md](questions.md)).

$V(4,5)$ was first observed to be regular on 12 December 2026. That date is a private record. The public
timestamp is the first commit of this repository.

## $V(4,5)$ in detail

From 433 on, $n \in V(4,5)$ if and only if $n \bmod 202$ is one of the 33 residues

    9  17  22  29  41  53  59  61  66  67  72  73  79  85  91  97  99 104
    105 110 111 117 123 129 135 143 148 155 167 179 187 192 199

so the density is $33/202$. Seven of the classes are even: 22, 66, 72, 104, 110, 148 and 192. The even terms
have density $7/202$.

The generating graph ([certificates.md](certificates.md)) uses only the increments 5, 8, 12 and 42. It has a single
cycle of 16 residues, all odd. Around the cycle the increments are five 8s, ten 12s and one 42, which add up to
$202 = P$, so the winding is 1. Every even class is a leaf, reached from an odd class by adding 5. The even terms
recur forever, yet none of them is ever the parent of a later term.

## How it is checked

| Claim | Check |
|---|---|
| $V(4,5)$ | `certificates/4-5.json` passes `src/verify.py --strict`. The greedy rule is checked through 1,674, and the residue criterion in all 202 classes. `checks/graph.py --expect v45` confirms the graph. |
| The seven odd pairs | `checks/kuca_pairs.c` regenerates each sequence from its seeds through $s + m + P - 1$, with $m = 20{,}000$, and checks Lemma 2, the least period and the earliest onset. All seven take a few seconds. The largest, $(15,23)$, runs through 160,128,669. |
| Second implementation | `checks/kuca_pairs.py` counts representations directly from the definition, in plain Python, and certifies $(7,9)$ (in `make check`) and $(9,13)$ (in `make long`). |

The parameters were first found with `vscan`. Lemma 2 needs only the seeds and the proposed $(s, P)$, so it is an
independent route.

$V(15,23)$ also shows how large a finite object can be. Its 2,558,217 occupied classes hang from a single
generating cycle of 133,695 residues. Off the cycle there are 954,792 leaves, 883,448 vertices with one child and
586,282 with two or more, and the deepest tree has height 198
(`build/kuca_pairs 15 23 136642014 23466656 20000 graph`).
