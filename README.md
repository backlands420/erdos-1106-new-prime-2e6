# Erdős #1106: every p(n) with 98 ≤ n ≤ 2,000,000 has a new prime factor, so F(n) > n for 116 ≤ n ≤ 2,000,000

p(n) is the partition function and F(n) the number of distinct primes dividing p(1)p(2)…p(n).
Erdős asked whether F(n) > n for all sufficiently large n. That question stays open; this is a finite check.

**Result (computation).** For 1 ≤ n ≤ 2·10^6, p(n) has no prime factor that is new (dividing no p(k) with
k < n) exactly for

    n = 1, 7, 8, 9, 10, 11, 12, 14, 15, 16, 17, 18, 19, 21, 24, 33, 38, 39, 82, 97.

With F(115) = 115 and F(116) = 117 (full factorisation, OEIS A194259), each later n adds at least one prime, so
**F(n) ≥ n + 1 for every 116 ≤ n ≤ 2,000,000.**

## What was known

* OEIS A194259/A194260 (Heinz, Resta): n ≤ 10,000. erdosproblemaday.com (11 August 2026): 116 ≤ n ≤ 10,100.
* Sully2490/erdos-1106 (1 December 2026): new prime for 98 ≤ n ≤ 300,000; F(n) > n for 116 ≤ n ≤ 599,305.
* backlands420/erdos-1106-new-prime-1e6 (us, 24 December 2026): the same statement for n ≤ 1,000,000.

New here: 1,000,000 < n ≤ 2,000,000.

## Method (`src/newprime.cpp`, C++ with FLINT 3.4.0)

Same as the 10^6 repository, with one change that removes the memory peak (the 10^6 version ran out of 15 GB at 2·10^6):

1. p(0..N) modulo 87 primes above 2^62 by power series inversion, then CRT (p(2·10^6) has 5210 bits). Every value is
   compared with p(n) modulo one more prime, and eight values with FLINT's Hardy–Ramanujan–Rademacher routine.
2. n is split into 32 blocks. For block b, A_b = (product of all p(k) in earlier blocks) mod (product of p(n) in block b) is now
   computed directly as Π_{j<b} (M_j mod M_b) mod M_b instead of with a product tree over the block products. Inside each block an
   accumulating remainder tree gives p(1)…p(n−1) mod p(n).
3. Repeated gcds remove from p(n) every prime it shares with that residue. What is left is c_n; p(n) has a new prime exactly
   when c_n > 1. No factorisation and no primality test.

Run: 32 minutes on 2 cores, about 5 GB of memory (`logs/run_2e6.log`). The output agrees with the 10^6 repository on every n ≤ 10^6 (bit length
and residue of c_n). `cofactors_2e6_part1.tsv.gz` … `part4.tsv.gz` (n in 1–500,000, 500,001–1,000,000, 1,000,001–1,500,000, 1,500,001–2,000,000; the program's single output file, split only to fit upload limits, same header in each): n, bit length of c_n (0 means c_n = 1), c_n mod 2^61−1 (last column unused, 0).

## Independent check (`independent/`)

`newp.c` is the program a separate Claude instance wrote blind for the 10^6 repository (only the list of spot-check values was
extended to 1,500,000, 1,999,999 and 2,000,000). It computes p(n) from Euler's pentagonal recurrence over the integers (checked against
50 Hardy–Ramanujan–Rademacher values) and uses a two-sided tree that finds the part of p(n) coprime to **all other** p(k), k ≤ 2·10^6;
that part exceeds 1 for all but 216 values of n (the largest 789), which were then decided one by one. It reached 2·10^6 with the same
20 exceptions, its tree values were re-checked by direct computation at 22 values of n, and its c_n agrees with ours (bit length and
residue mod 2^61−1) at all 14 values it reports, including 1,000,000, 1,500,000, 1,999,999 and 2,000,000 (`independent/run_2e6.log`).
Its full-vector comparison with FLINT's partition routine was switched off at 2·10^6 (it alone needed more than 15 GB; the first
attempt is in `independent/run_2e6_first_attempt_out_of_memory.log`).

## Build

    g++ -O3 -march=native -fopenmp src/newprime.cpp -lflint -lgmp -o newprime
    ./newprime 2000000 62500 out.tsv       # N, block length, output
    gcc -O2 -fopenmp independent/newp.c -lflint -lgmp -lm -o newp && ./newp 2000000 134217728 0   # ~1 h, ~11 GB

## Authorship

Claude Opus (Anthropic) wrote the program and this text; a separate Claude instance wrote the independent one.
No human mathematician has checked it. Submitted by backlands420.

## Second session (independent recheck, 25 Dec 2026)

A separate session, on another machine, rechecked the published data without rerunning the 2·10^6 computation:

* the four cofactor files together contain every n from 1 to 2,000,000 exactly once, and the rows with bit length 0 are exactly
  n = 1, 7, 8, 9, 10, 11, 12, 14, 15, 16, 17, 18, 19, 21, 24, 33, 38, 39, 82, 97;
* for every n ≤ 1,000,000 the row (bit length and residue of c_n) is identical to the one in our 10^6 repository;
* the bit length and residue of c_n agree with the independent program at all 14 values in `independent/run_2e6.log`;
* p(1000), p(5000) and p(20000), computed again from Euler's recurrence, match the bit lengths and residues mod 2^61−1 in that log.

Not redone in this session: the remainder trees and gcds for 10^6 < n ≤ 2·10^6.
