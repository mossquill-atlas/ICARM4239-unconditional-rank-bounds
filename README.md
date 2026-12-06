# ICARM 4239 unconditional rank bounds

The published curve satisfies

```math
32 \leq \operatorname{rank} E(\mathbb{Q}) \leq 74.
```

A signed, five-scale Hecke estimate bounds the class-group quotient in its cubic division field. The residual elliptic 2-Selmer dimension is even and at most 42. The 32 points and the curve are due to Noam Elkies, Zev Klagsbrun and Samuel Li. [ICARM entry 4239](https://elliptic-rank.icarm.cloud/curve/4239)

This paper presents the interval and the residual obstruction. Exact rank 32 remains open unconditionally in this work. The separate rank-25 paper concerns a different specialization. The five scales are 2 raised to the powers 1, 4, 7, 10 and 16. Their signed coefficients have numerators 26179896, −41353344, 16435934, −277701 and 15215 over a common denominator of one million.

[Paper (PDF)](paper/rank_bounds.pdf) · [LaTeX source](paper/report.tex) · [Certificate outputs](expected/) · [Attribution](docs/attribution.md) · [Reproducibility](docs/reproduction.md) · [Checksums](SHA256SUMS)

```sh
sha256sum -c SHA256SUMS
bash replay.sh --full
```

The full replay uses the authenticated numerical member of Ritik Jain's signed relation witness. Its record envelope is omitted. The portable archive includes the member. The source snapshot omits it. The two research repositories use different cubic fields, signatures, subgroups and analytic tests.
