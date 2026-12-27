# The Optimal Two-Lid Convex Body: Exact Minimum of $F^3/V^2$ and Uniqueness of the Rotated Curved-Triangle Can

**Alexander J. D. Russell** · [ORCID 0009-0005-1759-4460](https://orcid.org/0009-0005-1759-4460) · Version 1.0.0 · Zenodo DOI: [10.5281/zenodo.25690770](https://doi.org/10.5281/zenodo.25690770)

[Read the paper (PDF)](paper/twolid20.pdf) · [LaTeX source](paper/twolid20.tex) · [Verification code](code/) · [Citation metadata](ZENODO_METADATA.json)

## Main Results

Let $\mathcal{C}_2$ be the class of all compact convex bodies $K \subset \mathbb{R}^3$ with nonempty interior whose extreme points all lie in two parallel planes (allowing arbitrary lid shapes, lateral shifts, separations, and degenerate lower-dimensional lids), with total surface area $F$ (including both lids) and volume $V$. Answering Volume I, Question 20, Part 3 of *Forgotten Open Questions I* (extending Ernst Steinitz's 1927 to 1928 polyhedral prism isoperimetric problem to the continuous two-plane limit), we prove:

1. **Attainment and exact global minimum (Theorem 1.1):** The isoperimetric quotient $\mathcal{K}(K) = F^3/V^2$ attains its global minimum on $\mathcal{C}_2$ at
   $$\mathcal{K}_* = 729\,b_*^2\,M_{k_*}(v_*), \qquad 165.25646134 < \mathcal{K}_* < 165.25646136,$$
   strictly below the optimal right circular cylinder value $54\pi \approx 169.646003$, where $(b_*, u_*)$ is the unique root of the explicit two-equation elliptic-integral system (25) on $[0.630, 0.639] \times (0, 1)$ (numerically $\mathcal{K}_* = 165.25646134806051214531\dots$).
2. **Complete classification of minimizers:** Every global minimizer in $\mathcal{C}_2$ is, up to Euclidean similarity and exchange of the two parallel planes, the unique body formed by two congruent strictly convex curved triangles rotated by $\pi/3$ ($60^\circ$) relative to each other and joined by six developable conical patches.
3. **Structure of the proof:** Combines Blaschke-selection existence and a second-variation overlap bound (finite alternating curvature supports), an atom-exclusion proof eliminating all straight lid edges (rational $96$-gon cutoff, $10$-step Fourier bootstrap, and $1{,}257$-box exact rational cover), an invariant bound proving $T \le 1$ via a piecewise real-analytic zero-width vertex weight, and a global signed pair-action summation on $T \le 1$ certified by outward-rounded IEEE-754 interval arithmetic.

## Reproducing the Independent Exact and Interval Verifications

Each of the seven shell replay modules under `code/` is completely self-contained, compiles its C++20 interval verifiers with `-std=c++20 -O3 -fno-fast-math -ffp-contract=off -UNDEBUG` (no fast math, no fused multiply-add contraction, all assertions active, no library transcendentals), and runs Python 3 exact-integer checks. Run each module in an empty working directory:

```bash
for mod in B D E G H I X; do
  mkdir -p "/tmp/twolid20_replay/$mod"
  (cd "/tmp/twolid20_replay/$mod" && sh "$PWD/code/$mod/run.sh")
done
```

For an independent 48-digit `mpmath` reconstruction of the symmetric curved-triangle minimizer and its area/volume residuals (`< 3e-46`):

```bash
python3 code/triangle/reconstruct.py
```

Total runtime across all 8 modules is approximately 150 seconds on Apple silicon, with all assertions passing with exit code 0.

## Verification Scope

All variational, convex-analytic, Fourier, and differential-equation reductions in Sections 2 to 6 of `paper/twolid20.pdf` are proved in full in the text. All finite rational and interval-arithmetic bounds (exact $96$-gon and $768$-gon hull cutoffs, $1{,}257$-box edge exclusion, Gauss-Legendre rational node/weight brackets, unique triangular root isolation, high-$T$ scalar and pair covers, and $T \le 1$ pair deficit and local Jacobian injectivity covers) are independently compiled and verified from source by the 8 self-contained modules in `code/`.

## Acknowledgements and Use of Automated Tools

The author directed the investigation, proof design, and verification and takes full responsibility for the mathematical content. Large language models and automated reasoning tools were used to assist with proof search, computational verification, and manuscript drafting. All analytic derivations, exact rational scripts, and C++20 interval-arithmetic verifiers were independently compiled and verified from source by the author.

## License

Dual license: CC-BY-4.0 for the manuscript and explanatory prose; MIT (see [LICENSE-CODE.txt](LICENSE-CODE.txt)) for the verification scripts and C++20 source code.
