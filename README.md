# Even-linked double stars without a polarized pair and an exact Ramsey range

**Cunzhe Li · December 1, 2026**

Let $S_{2p}(n,m)$ be the tree obtained by attaching $n$ and $m$ leaves to the ends of a path on $2p$ vertices. Set $N=\max(2n+2p-1,n+2m+3p-1)$. A polarized pair consists of two vertices with a common set of $n+1$ other vertices joined to the first in red and to the second in blue.

The manuscript proves that every red/blue coloring of $K_N$ without a polarized pair contains a monochromatic copy of the tree, for all $p\ge2$ and $n\ge m\ge2$. In the long-chain range $2\le m\le p-3$, the exact value is $N$ whenever $\max(n,2m+p)\ge2p-3$ and $2(p-n-1)\le\min(n,m+1)$. An extra cycle entry handles the case with just $p-2$ accessible vertices outside. A maximum-edge partition into red paths handles short leaf sets. Combined with the published small-$n$ theorem of Liu and Chen, the full slices $m=2$, $p=5,6,7$ follow. At $p=7,m=3$, the proof covers $n=4,5$ and above. The case $n=3$ remains open in this manuscript.

The proof includes a short cyclic-interval argument for the sharp broom bound $2e\le(m+j-2)v$. In the equality case of the stalled-path argument, the proof builds a new spine in a complete red cut. The manuscript gives the remaining open range for this approach and credits the polarized-pair framework to Karamchedu, Karamchedu, Klawe and Vindas-Meléndez.

## Read and reproduce

- [English manuscript (PDF)](paper/manuscript_en.pdf)
- [LaTeX source](paper/manuscript_en.tex)
- [Current verification suite](scripts/verify_r3.py)
- [File checksums (SHA-256)](verification/SHA256SUMS)
- [R2 cycle and broom checks](scripts/verify_r2.py)
- [Earlier arithmetic and embedding checks](scripts/verify_r1.py)
- [Coloring and certificate search](scripts/probe_small_cases.py)

From the release directory, run the following command with Python 3.10 or later and assertions enabled. The suite uses only the Python standard library.

~~~sh
python -B scripts/verify_r3.py
~~~

The suite runs the earlier checks, independently injects positive tree witnesses, reconstructs broom embeddings in complete and seeded random graphs, and checks the manuscript's inequalities on a finite integer grid. It prints counts for each group of checks and exits with status zero on success. The general results rely on the mathematical proofs and cited theorems.

To rebuild the PDF from the release directory, use Tectonic with its standard TeX resource bundle available.

~~~sh
tectonic paper/manuscript_en.tex
~~~

## Disclosure

An OpenAI Codex assistant helped develop the arguments, draft the manuscript, implement and run the Python checks, and typeset the PDF with Tectonic. Independent mathematical review is invited.
