# PC-000905 · Entropy and rigidity in finite unitary networks

For any fixed unitary scattering matrix $S$, randomize each row by an independent uniform circle phase. In this basis the **mean Shannon entropy of a uniformly chosen eigenvector equals the expected log squared Vandermonde per channel**. This equality concerns expectations, not individual samples. The same ensemble admits a uniform comparison with the variance of actual arc counts.

The argument draws on rank-one unitary perturbations, Clark measures and Aleksandrov disintegration (Simon, *Orthogonal Polynomials on the Unit Circle*; Ivrii–Urbański, arXiv:2308.16063 §3.2; Abakumov–Chalendar–Poltoratski, arXiv:2611.02159 §2.9) and the eigenvector–minor identity (Denton–Parke–Tao–Zhang, arXiv:1908.03795 §2.1). [PROOF.md](PROOF.md) gives independent Poisson-information and resolvent-residue derivations.

## Results

Write $U=\operatorname{diag}(z_j)S$, $p_{ja}=|v_a(j)|^2$ for normalized eigenvectors with eigenvalues $\lambda_a$, and $H_N=-\mathbb E\sum_{ja}p_{ja}\log p_{ja}/N$. Logs are natural. Set $K_n=\mathbb E|\operatorname{Tr}U^n|^2/N$ and $F(t)=\sum_{n\ge1}K_nt^n/n$. Let $V_N(s)$ be the count variance in an arc of mean count $s$, and $J_N=\int_1^{N/2}V_N(s)s^{-2}\,ds$.

1. Almost surely the spectrum is simple, and $H_N=E_N=N^{-1}\mathbb E\log\prod_{a<b}|\lambda_a-\lambda_b|^2$.
2. For $0<t<1$, $0\le F'(t)\le(1-t)^{-1}$ and $0\le H_N+\log(1-t)+F(t)\le (N-1)\log(1/t)/2$. Diagonal and cyclic matrices give sharp constants.
3. For every $N\ge2$, $-(2e/(e-1)+8e/3)\le R_N:=H_N+J_N-\log N\le1/2+e+8e/\pi^2$. Rounded endpoints: $[-10.412705,+5.421638]$.
4. For $N\asymp L^d$, $D_1=\lim H_N/\log L$ and $\chi_{\log}=\lim J_N/\log N$ exist together, with $\chi_{\log}+D_1/d=1$. If $V_N(N^u)/N^u\to\chi$ for almost every $0<u<1$, then $\chi_{\log}=\chi$.
5. For $m$ disjoint $m$-cycles, $N=m^2$, the ordinary iterated compressibility is one but the logarithmic mean is one half.

## Literature and scope

Bogomolny–Giraud, arXiv:1011.3686, *PRL* **106**, 044101 (2011), conjectured the exponent relation in Eq. (4). Their Eq. (8) Ruijsenaars–Schneider matrices are an **exact special case**: independent uniform row phases multiply a deterministic unitary Fourier multiplier. Jiricek–Hopjan–Kravtsov–Altshuler–Vidmar, arXiv:2506.11675v1, *PNAS* **123**, e2518027123 (2026), give numerical evidence using log-volume normalization. Chalker–Kravtsov–Lerner, cond-mat/9609039 Eq. (2), use the distinct correlation-dimension expression $(d-D_2)/(2d)$.

The finite bounds cover the balanced 2D class-A Chalker–Coddington (CC) torus with $N=2L^2$. Continuum criticality, $\nu$, and convergence of the ordinary fixed-$s$ limit for connected critical networks remain open.

## Reproduction

With Python 3 and NumPy, SciPy and SymPy installed, run from this directory:

```sh
python3 certify_anderson_crit.py
```

The verifier runs offline, reads no datasets and writes `results/certificate.json` (sorted keys, two-space indentation, final newline; empirical values rounded to 12 decimal places). For a fresh environment, provision the dependencies first; the reference run used Python 3.13.13:

```sh
python3 -m venv venv
. venv/bin/activate
python3 -m pip install numpy==2.5.5 scipy==1.18.1 sympy==1.14.0
python3 certify_anderson_crit.py
shasum -a 256 -c SHA256SUMS
```

Byte comparison assumes the same numerical environment; eigensolvers can differ across platforms. The success message is `ALL CHECKS PASSED` followed by the run size.

## Verified results

The coupled two- and three-channel integrals at $c=3/5,a=4/5$ give $\log(9/5)\approx0.5877866649021191$ and $1.0044212952912204$. Symbolic checks include cofactor and trace identities, diagonal windows, cycle sharpness, $R_{16}=3\log2-11/4$ for four cycles, and the uniform constants. Integer path enumeration gives $K_4=16/32=1/2$ on the $4\times4$ CC torus.

Seed 20261217; 4,096 phase draws per row. Each Haar row uses one fixed Gaussian-QR scatterer. SE is the paired standard error of the difference.

| Scatterer | N | H | E | H−E | SE | R |
|---|---:|---:|---:|---:|---:|---:|
| Haar | 2 | .351697 | .357254 | −.005557 | .007095 | −.341450 |
| Haar | 3 | .905580 | .907988 | −.002408 | .003633 | −.102777 |
| Haar | 4 | 1.012055 | 1.012621 | −.000566 | .004948 | −.171745 |
| Haar | 8 | 1.759999 | 1.755814 | .004184 | .002823 | −.049109 |
| Haar | 16 | 2.368450 | 2.369502 | −.001051 | .002338 | −.036675 |
| Haar | 32 | 3.062733 | 3.064294 | −.001561 | .001589 | −.008099 |
| CC | 32 | 3.105576 | 3.105708 | −.000132 | .003064 | .003471 |
| Four 4-cycles | 16 | 1.386294 | 1.361707 | .024587 | .017557 | −.663275 |
| Diagonal | 8 | 0 | −.006477 | .006477 | .018515 | −1.071319 |
| 8-cycle | 8 | 2.079442 | 2.079442 | 0 | 0 | .120542 |

For $t\in\{1/8,1/2,1-1/N,0.99\}$ the certificate records the entropy gap and $(1-t)F'(t)$ with standard errors. Tests of the identity and these expectation bounds allow six standard errors plus numerical tolerance; the measured $R_N$ is checked directly against the exact bounds. For unfolded shortest pair distances $d_{ab}$, two rotated inclusion arcs overlap in length $(s-d_{ab})_+$ when $s\le N/2$. The verifier integrates $s-s^2+(2/N)\sum_{a<b}(s-d_{ab})_+$ against $s^{-2}$ and compares with the Fourier integral through $32N$ modes. These sampling diagnostics complement the proofs.
