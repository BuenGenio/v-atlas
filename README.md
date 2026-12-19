# V-Atlas

**Exact results on Kuca's modified Ulam sequences, each with a finite check you can run yourself.**

Start with two numbers, say 4 and 5. Go up the integers one by one and keep a number when it can be written as a
sum of two numbers already kept in **exactly one** way. Equal summands count: $8 = 4 + 4$.

    V(4,5) = 4, 5, 8, 9, 10, 12, 15, 21, 22, 23, 28, 29, 35, 41, 42, 53, 54, 59, 61, 67, 72, 73, 78, 79, ...

These are Kuca's *V-sequences*, close relatives of the Ulam sequence 1, 2, 3, 4, 6, 8, 11, ... The rule is
local and simple, yet the behaviour ranges from strict periodicity to apparent disorder, and nobody can predict
which from the seeds. This repository collects what can be **proved**. Each result comes with a finite computation
that settles an infinite statement, written so that the checking code trusts nothing but the definition.

## Results

| | Result | Standing |
|---|---|---|
| [Kuca's conjectures](docs/kuca.md) | $V(4,5)$ is eventually periodic, with period 202 from 433, yet has infinitely many even terms. This disproves one direction of Kuca's Conjecture 2.1 for $V$-sequences. Seven further pairs, among them $V(7,9)$ and $V(15,23)$, are regular although outside the list of Conjecture 1.1. | proved by finite computation |
| [A parametric family](docs/family.md) | $V(1, m, m+2)$ has period $18m - 3$ from $16m - 1$ for **every** $m \ge 7$, by one explicit template. Its count classes (none, one or many representations) settle exactly $m$ steps after its membership does. Its permanent holes are a reflection of the interior of its occupied runs. | computer-assisted proof |
| [Bricks](docs/bricks.md) | For odd $n \ge 5$ with $n - 1$ not a power of two, the tail of $V(2,n)$ is a binary linear recurrence. A complete finite subtree of its generating graph, however large, carries exactly $\min(d, A + B + 3)$ bits, where $A$ and $B$ are its two path maxima and $d$ is the dimension of the recurrence. It is determined by a word of that length, and its ancestry gives every position a unique address. There are 396,205 such bricks of width at most 26. | proved; catalogue computed |
| [Random trees](docs/bricks.md#the-random-model-finite-trees-with-infinite-mean) | In the infinite random version (Ledrappier's three-dot system) every tree is finite, yet its expected size, height and width are infinite. The tails appear to follow the river-network exponents $-1/2$ and $-1/3$. | known and proved lower bounds; upper bounds conjectured, with simulations |
| [Open questions](docs/questions.md) | Kuca's surviving conjectures, cycle parity, two conjectured families, the brick generating function. | open |

None of this has been refereed yet. Proofs that rest on computation say exactly which computation, and the code
is here.

## Check it yourself

You need a C compiler and Python 3.9 or later, with the standard library only. Nothing touches the network.

    make check    # under a minute
    make long     # a few minutes more: catalogue to width 26, random trees, every brick, wider brute force

`make check` runs the following.

- **Certificates.** Every certificate in `certificates/` passes the independent checker `src/verify.py`, which also
  confirms the least period and the earliest onset.
- **Conjecture 1.1 counterexamples.** The seven odd-seed pairs are regenerated from their seeds and certified by
  `checks/kuca_pairs.c`. $V(15,23)$ alone runs through 160 million integers. $V(7,9)$ is certified a second time
  by separate Python code (`checks/kuca_pairs.py`), and `make long` adds $V(9,13)$.
- **$V(1,m,m+2)$.** `checks/family.py` proves the theorem, the two clocks, the void and the generating graph for all
  $m \ge 7$, runs a mutation control, and regenerates the sequences for $m \le 40$ as a cross-check.
- **Bricks.** On the seven two-even tails $V(2,n)$, `checks/bricks.py` checks addresses, ranks, the forbidden shape
  and the count law. It covers every brick for $n \le 21$ and samples of 1,000 for $n = 19$ and $73$; `make long`
  checks all of them. On the full orbits it compares the bricks with the catalogue shape by shape.
  `checks/catalogue.c` lists the catalogue through width 20 and checks it against the published table.
- **Graphs.** The generating graph of $V(4,5)$, and the conjectured formulas for $V(8, 10+16k, 19+24k)$ at
  $k \le 3$.

## Layout

| Path | Contents |
|---|---|
| `docs/` | The mathematics: [certificates](docs/certificates.md) (the lemmas and their proofs), [kuca](docs/kuca.md), [family](docs/family.md), [bricks](docs/bricks.md), [questions](docs/questions.md), [references](docs/references.md) |
| `src/vscan.c` | The search: generates a sequence, finds its period, writes a certificate. Untrusted by design. |
| `src/verify.py` | The checker: reads a certificate and the definition, and decides. It shares no code with the search. |
| `certificates/` | 18 certificates (JSON), from $V(2,7)$ at 388 bytes to $V(2,19)$ at 1.4 MB |
| `checks/` | Every other verification, one program per claim |

To certify a sequence of your own:

    make build/vscan
    build/vscan 4 5 4096 --cert v45.json      # or a seed list: build/vscan 1,7,9 100000 --cert out.json
    python3 src/verify.py --strict v45.json

## How this was made

V-Atlas is a project of Yevgen Trotsan. Most of the code and the proofs were written with Claude (Anthropic).
Some candidate results and proof ideas were first suggested by another AI system. They appear here only where they
were derived again and checked independently with the programs in this repository. Several claims did not survive
that process and were left out. Every proof has been checked by machine and by AI review, and by no human referee.
Corrections and counterexamples are welcome.

Copyright © 2026 Yevgen Trotsan. All rights reserved.
