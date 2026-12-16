# Eigenvector entropy, spectral discriminants and logarithmic rigidity

## Model and antecedents

Fix any $S\in U(N)$ and put $U=\operatorname{diag}(z_1,\ldots,z_N)S$ with independent phases of law $dm=dx/(2\pi)$ on the circle. All expectations condition on $S$. Write $Uv_a=\lambda_a v_a$ in an orthonormal eigenbasis and $p_{ja}=|v_a(j)|^2$ in the phase coordinates. Both row and column sums of $p$ equal one. Use natural logarithms and $0\log0=0$. Define

$$H_N=-\frac1N\mathbb E\sum_{j,a}p_{ja}\log p_{ja},\quad K_n=\frac1N\mathbb E|\operatorname{Tr}U^n|^2,\quad F(t)=\sum_{n\ge1}\frac{K_n}{n}t^n.$$

Varying one row is a rank-one unitary perturbation. The mean spectral measure in Proof B is the finite-dimensional form of Aleksandrov disintegration for Clark measures. See Barry Simon, *Orthogonal Polynomials on the Unit Circle*, Part 1 (Aleksandrov families); Ivrii–Urbański, arXiv:2308.16063 §3.2 (atomic weights); and Abakumov–Chalendar–Poltoratski, arXiv:2611.02159 §2.9 (disintegration and Jensen). The eigenvector–minor step is the adjugate argument surveyed by Denton–Parke–Tao–Zhang, arXiv:1908.03795 §2.1, here used for a normal matrix. We derive both ingredients directly. Proof A also controls the approach to the spectral endpoint.

## Theorems 1 and 2

**1. Entropy–discriminant identity.** The spectrum is almost surely simple and the following expectation is finite:

$$H_N=E_N:=\frac1N\mathbb E\log\prod_{a<b}|\lambda_a-\lambda_b|^2.$$

**2. Form factor.** For every $0<t<1$,

$$0\le F'(t)\le\frac1{1-t},\qquad 0\le H_N+\log(1-t)+F(t)\le\frac{N-1}{2}\log(1/t).$$

**Simplicity for both proofs.** If an eigenvalue $\lambda$ has multiplicity $k>1$, choose a coordinate with positive projection weight $w$ on its eigenspace. Multiply that row by $q$ on the circle. By multilinearity, the new characteristic polynomial divided by the old one is

$$1-(q-1)[U(xI-U)^{-1}]_{jj}.$$

Indeed the rank-one change contributes the corresponding cofactor contraction. For $q\ne1$ the quotient has a simple pole of residue $-(q-1)\lambda w$, so the multiplicity drops to $k-1$. By continuity of roots, for sufficiently small changes the displaced root stays in this cluster and distinct clusters stay separated. Iteration gives a simple choice. Thus the characteristic discriminant is a nonzero polynomial in the phases; its circle-product zero set is null by induction on variables, applying one-variable root counting outside the common zero set of the coefficients.

### Proof A: Poisson noise, cofactors and Parseval

Set $r=\sqrt t$ and $P_r(x)=(1-r^2)/|1-re^{ix}|^2$. Expanding two geometric series gives Fourier coefficients $r^{|n|}$. Hence for $0\le q,r<1$,

$$\int P_q(x)\log|1-re^{ix}|\,dm=-\sum_{n\ge1}(qr)^n/n=\log(1-qr),\qquad \int P_r\log P_r\,dm=-\log(1-t).$$

For fixed angle $x$ set $M=I-re^{-ix}U$. The spectral theorem gives

$$f_j(x)=\sum_a p_{ja}P_r(\arg\lambda_a-x)=2\Re(M^{-1})_{jj}-1.$$

Fix the other phases. At $z_j=0$ row $j$ of $M$ is the coordinate row, so the constant coefficient of $\det M$ is exactly its $jj$ cofactor $A$. On the closed phase disk the operator multiplied by $r$ has norm at most $r<1$. Thus $\det M=A(1-bz_j)$ with $A\ne0$, $|b|<1$. The diagonal inverse is $1/(1-bz_j)$; on the circle $f_j$ is therefore a shifted Poisson kernel in the row phase. Writing $\mathbb E_j$ for integration in that phase gives

$$\mathbb E_j[f_j\log f_j]=-\log(1-|b|^2).$$

Consider the analytic branch from radius zero,

$$G=-\log\det M=\sum_{n\ge1}\frac{r^ne^{-inx}}n\operatorname{Tr}U^n=\sum_\alpha c_\alpha z^\alpha.$$

The trace series converges uniformly on the closed polydisk by $N\sum r^n/n<∞$. At fixed other phases the coefficient of $z_j^k$ is $b^k/k$ for $k>0$. Parseval in the other phases and then multiplication by $k$ and summation give

$$\sum_\alpha\alpha_j|c_\alpha|^2=\mathbb E_{-j}\sum_{k\ge1}|b|^{2k}/k=\mathbb E[f_j\log f_j].$$

Summing in $j$ counts total degree. Since $\operatorname{Tr}U^n$ is homogeneous of degree $n$, orthogonality gives

$$\sum_j\mathbb E\int f_j\log f_j\,dm=\sum_\alpha |\alpha||c_\alpha|^2=\sum_{n\ge1}\frac{t^n}{n}\mathbb E|\operatorname{Tr}U^n|^2=NF(t).$$

The squared sums are nonnegative; the last expression is independent of $x$. At fixed $r$ the densities are uniformly bounded above and away from zero.

Given $U,j$, draw label $a$ with probabilities $p_{ja}$ and observe its angle plus independent noise of density $P_r$. The output density is $f_j$. Averaging the expected log ratio of conditional to output density over $U$ and uniform $j$ gives mutual information

$$I(t)=-\log(1-t)-F(t).$$

For $r_1<r_2$ the first observation is obtained from the second by adding independent noise of radius $r_1/r_2$, by multiplication of Fourier coefficients. Its posterior label distribution is a conditional average of the cleaner posterior. Concavity of Shannon entropy thus makes $I$ nondecreasing. Since $K_n\le N$, differentiation inside the disk is valid; $I'\ge0$ and nonnegative series coefficients give both slope bounds.

At fixed simple spectrum, nearest-angle decoding errs with probability $\epsilon$ at most the noise mass beyond half the minimum separation, tending to zero as $r\uparrow1$. Conditioning on the error indicator bounds posterior entropy by binary entropy of $\epsilon$ plus $\epsilon\log N$. Posterior entropy is also at most $\log N$, so dominated convergence gives $I(1-)=H_N$ (the single-label case is immediate).

Expanding the trace square, the diagonal cancels and conjugate terms combine:

$$I(t)=\frac1N\mathbb E\sum_{a\ne b}\log|1-t\lambda_a\bar\lambda_b|,\qquad
I(t)-\frac{N-1}{2}\log t=\frac1{2N}\mathbb E\sum_{a\ne b}\log\left(|\lambda_a-\lambda_b|^2+\frac{(1-t)^2}{t}\right).$$

Each adjusted logarithm decreases as $t\uparrow1$. Apply monotone convergence to its bounded value at $1/2$ minus its later value. The finite left limit proves integrability and identifies $H_N=E_N$, counting each pair twice. The adjusted expression decreases to $H_N$ while $I$ increases to it, proving the remainder bounds.

For diagonal scattering $K_n=1$, $H_N=I=0$, attaining the upper slope and lower gap. For one cyclic permutation the phases rotate a regular polygon and eigenvectors have equal intensities. Then $K_n=N\mathbf1_{N\mid n}$, $F=-\log(1-t^N)$ and $I=\log\sum_{k=0}^{N-1}t^k$. Thus $(H_N-I)/\log(1/t)\to(N-1)/2$ at one; the upper coefficient is sharp. For $N>1$ the slope tends to zero at zero.

### Proof B: residues, phase averaging and Jensen

Let $Q(x)=\det(xI-U)$ and $Q_j$ be the monic characteristic polynomial of the compression deleting row and column $j$. Cofactors and the spectral theorem give

$$\frac{Q_j(x)}{Q(x)}=\sum_a\frac{p_{ja}}{x-\lambda_a},\qquad p_{ja}=\frac{Q_j(\lambda_a)}{Q'(\lambda_a)}.$$

Condition on all other phases. Then $Q_j$ is fixed and $\mu_j=\sum_a p_{ja}\delta_{\lambda_a}$ averages to $m$: every positive moment $(U^n)_{jj}$ contains $z_j$ and no negative powers, and negative moments are conjugates. Trigonometric polynomial density identifies the probability measure.

Every compression root $w$ satisfies $|w|\le1$ by contraction. Each factor has circle mean $\int\log|x-w|\,dm(x)=0$ by the log series in the interior and radial passage at the boundary: for $1/2\le\rho<1$, $|1-\rho e^{ix}|^2\ge 2\sin^2(x/2)$ and the logarithmic singularity is integrable. Hence $\int\log|Q_j|\,dm=0$ by Jensen's formula in this elementary form. Its positive part is bounded by $(N-1)\log2$, so both parts are integrable also under the averaged spectral measure, by truncation.

Ignore zero weights in taking logarithms. Summing the residue formula using unit column sums gives

$$-\sum_{j,a}p_{ja}\log p_{ja}=\sum_a\log|Q'(\lambda_a)|-\sum_j\int\log|Q_j|\,d\mu_j.$$

The last sum has mean zero. The first sum is integrable by this equality and equals the logarithm of the squared Vandermonde. Division by $N$ and averaging proves Theorem 1 independently.

## Theorem 3. Uniform logarithmic window

Let $V_N(s)$ be the variance of the number of eigenvalues in a fixed arc of fraction $s/N$ of the circle, $0\le s\le N$. For every $N\ge2$ and every fixed unitary $S$, put $J_N=\int_1^{N/2} V_N(s)s^{-2}\,ds$. Then

$$-\left(\frac{2e}{e-1}+\frac{8e}{3}\right)\le R_N:=H_N+J_N-\log N\le\frac12+e+\frac{8e}{\pi^2}.$$

The endpoints rounded to six decimals are $[-10.412705,+5.421638]$. The exact expressions govern the inequalities, including when $N=2$ and $J_N=0$.

**Proof.** Put $A(M)=\sum_{n\le M}K_n$. For integers $M\ge2$ take $t=1-1/M$. Since $t^{M-1}\ge e^{-1}$ by $\log(1+x)\le x$, Theorem 2 gives $A(M)\le eF'(t)\le eM$. Also $K_1=F'(0)\le1$. On $2^kM<n\le2^{k+1}M$ the inverse-square sum costs at most $2e\,2^{-k}/M$. Consequently

$$\sum_{n>M}K_n/n^2\le4e/M,\qquad \sum_{n\ge1}K_n/n^2=\sum_{n\ge1}A(n)(n^{-2}-(n+1)^{-2})\le e\pi^2/6.$$

For the last constant, Parseval for $x$ on $(-\pi,\pi)$ gives $\pi^2/3=2\sum_{n\ge1}1/n^2$.

Write $t_*=1-1/N$, $T=\sum_{n\le N}K_n/n$ and $F(t_*)=T-B+D$. Here

$$0\le B=\sum_{n\le N}(1-t_*^n)K_n/n\le A(N)/N\le e,\qquad
0\le D=\sum_{n>N}t_*^n K_n/n\le2e\sum_{k\ge0}e^{-2^k}\le\frac{2e}{e-1}.$$

Indeed $1-t_*^n\le n/N$ and on the same dyadic blocks starting at $N$, $t_*^n\le e^{-2^k}$ with $2^k\ge k+1$.

An independent common rotation preserves the ensemble. Given the levels, the rotated count has mean $s$ and nonconstant Fourier coefficients of modulus $|\operatorname{Tr}U^n|\,|\sin(\pi ns/N)|/(\pi|n|)$ by integrating the arc indicator. Parseval in the rotation, adding both signs, yields

$$V_N(s)=\frac{2N}{\pi^2}\sum_{n\ge1}\frac{K_n}{n^2}\sin^2(\pi ns/N).$$

For $0<s\le N/2$, split at $M=\lfloor N/s\rfloor\ge N/(2s)$. Using $|\sin x|\le\min(|x|,1)$ gives

$$V_N(s)\le 2s^2 A(M)/N+8eN/(\pi^2M)\le(2e+16e/\pi^2)s.$$

The full integral on the positive half-line of the $n$th kernel times $s^{-2}$ equals $K_n/n$: substitute $x=\pi ns/N$ and use $\int_0^{∞}(\sin x/x)^2dx=\pi/2$ from Parseval for the indicator of $[-1,1]$ with transform $2\sin x/x$. Only the individual kernels are extended beyond the circle. Complete just the first $N$ integrals; nonnegativity permits termwise integration. Thus $J_N=T-L-U_0+W$, where:

- $L$ removes $0<s<1$ for $n\le N$. Each term is at most $2K_n/N$, so $L\le2e$.
- $U_0$ removes $s>N/2$ for $n\le N$. Bounding the sine by one gives $4K_n/(\pi^2 n^2)$ per term, hence $U_0\le2e/3$.
- $W$ retains $1\le s\le N/2$ for $n>N$. Each term is at most $2NK_n/(\pi^2 n^2)$, giving $W\le8e/\pi^2$.

Finally $\delta=H_N-\log N+F(t_*)$ lies in $[0,1/2)$ since $(N-1)\log(1+1/(N-1))<1$. Keeping the signs in

$$R_N=\delta+B-D-L-U_0+W$$

gives the two stated constants.

## Theorem 4. Mesoscopic rigidity

For a sequence $N\asymp L^d$, $d>0$, $L\to∞$, the limits $D_1=\lim H_N/\log L$ and $\chi_{\log}=\lim J_N/\log N$ exist together and satisfy

$$\chi_{\log}+D_1/d=1.$$

If $V_N(N^u)/N^u\to\chi$ for almost every $0<u<1$, both limits exist and $\chi+D_1/d=1$.

**Proof.** Divide Theorem 3 by $\log N=d\log L+O(1)$. Substitution $s=N^u$ makes $J_N/\log N$ the integral on $(0,1)$ of the profile cut to zero above $1-\log2/\log N$. The linear variance bound gives an integrable constant majorant. Dominated convergence therefore yields $\chi$ in the constant case, or the integral of the limiting profile in the nonconstant case.

## Theorem 5. Failure of the fixed-window inference

For $N=m^2$, take $m$ disjoint permutation cycles of length $m$. Then $H_N/\log N=\chi_{\log}=1/2$, but $\lim_{s\to∞}\lim_{m\to∞}V_{m^2}(s)/s=1$.

**Proof.** Each independent phase product rotates one regular $m$-gon. Each eigenvector has $m$ equal nonzero intensities, so $H_N=\log m$. Traces vanish unless $m\mid n$, when independent centered phase powers give $K_n=m$. Each polygon contributes $\lfloor s/m\rfloor$ plus a Bernoulli variable of mean $\{s/m\}$ (fractional part). Independence gives

$$V_{m^2}(s)=m\{s/m\}(1-\{s/m\}).$$

At fixed $s$ this tends to $s$. Through $s=m$ the weighted integral is $\log m-1+1/m$; the rest is at most $1/4$ since $V\le m/4$. Thus the log mean tends to one half. Equivalently the profile tends to one below $u=1/2$ and zero above it. For $m=4$ the two integrals on $[1,4]$ and $[4,8]$ are $\log4-3/4$ and $3\log2-2$, so $R_{16}=3\log2-11/4$. The example distinguishes the two prescriptions for general scattering; it is disconnected.

## Comparison and applications

Bogomolny–Giraud, arXiv:1011.3686, *Phys. Rev. Lett.* **106**, 044101 (2011), propose the information-dimension relation in Eq. (4). Their Ruijsenaars–Schneider ensemble, Eq. (8), is an **exact special case**: removing the independent uniform row phases leaves

$$S_{mn}=\frac1N\sum_{k=0}^{N-1}e^{2\pi i k(m-n+a)/N}.$$

The geometric sum reproduces the quotient in that equation, including removable singularities by continuity. It is a Fourier conjugate of a diagonal matrix with entries $e^{2\pi i ka/N}$ for real $a$. Jiricek–Hopjan–Kravtsov–Altshuler–Vidmar, arXiv:2506.11675v1 Eq. (1), *PNAS* **123**, e2518027123 (2026), test the conjecture numerically with dimension normalized by log volume, our $D_1/d$. Chalker–Kravtsov–Lerner, arXiv:cond-mat/9609039 Eq. (2), instead relate compressibility to $(d-D_2)/(2d)$ using the correlation dimension.

On the balanced two-dimensional class-A Chalker–Coddington torus of even side $L\ge4$, each vertex sends two directed links horizontally on even parity and vertically on odd parity, with periodic boundaries. Incoming ports mix by a normalized Hadamard matrix up to signs. The link permutation and local splitters give a fixed unitary with $N=2L^2$ independent outgoing phases, hence the dimension term is $D_1/2$. At side four a four-step return must cancel both horizontal and both vertical steps. Each of 16 plaquettes yields four cyclic starts with the same product of modulus $1/4$. Distinct phase monomials are orthogonal, so $K_4=16/32=1/2$. Continuum criticality, the localization exponent $\nu$, and convergence in the ordinary fixed-window prescription for connected critical networks remain open here.

## Exact coupled examples

For $N=h+1=2,3$ use first and last rows $(c,a,0,\ldots)$ and $(a,-c,0,\ldots)$, with $c=3/5,a=4/5$, and intermediate rows shifting from the next column. Diagonal conjugation successively removes phases on the shifts, leaving first phase $z$ and last phase $w$ equal to the product of the delay phases. At eigenvalue $x$ put

$$z=x\frac{x^h+cw}{cx^h+w},\quad u=-w/x^h,\quad P=\frac{a^2}{|1-cu|^2},\quad D=1+hP.$$

Indeed $Q=x(x^h+cw)-z(cx^h+w)$. Logarithmic differentiation of the branch gives angular speed $D>0$; differentiating $Q$ at fixed $z$ gives $|Q'|=D|1-cu|$. The shift rows enforce equal delay intensities and the first row gives their ratio to the first intensity as $|(x-cz)/(az)|^2=P$. Thus the weights are $(1,P,\ldots,P)/D$. Changing variables over all preimages of $z$ weights the uniform $x$ integral by $D$; $u$ is uniform under unweighted $x$. Accordingly

$$NH_N=\int(D\log D-hP\log P)\,dm(u),\qquad NE_N=\int D(\log D+\log|1-cu|)\,dm(u).$$

Set $b=1+c^2+ha^2$, $C=(b+\sqrt{b^2-4c^2})/2$. Then $D=C|1-(c/C)u|^2/|1-cu|^2$. Applying the Poisson integral from Proof A at poles zero and $c$ gives both numerators as

$$N\log C+2h\log(1-c^2/C)-h\log(1-c^2).$$

After division by $N$ the values are $\log(9/5)\approx0.5877866649021191$ and $1.0044212952912204$, respectively.
