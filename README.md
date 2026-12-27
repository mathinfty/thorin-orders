# Sharp stochastic orders for beta-prime Thorin laws and powers of Tricomi functions

**Anonymous research draft · 27 December 2026 · Awaiting peer review**

AI tools assisted with mathematical development, exposition, literature searches and computational checks. The arguments have not been formally verified. The literature search cannot establish priority. In particular, it could miss equivalent results under different terminology or in unpublished manuscripts.

## Reading the paper

[The paper](thorin.pdf) contains all proofs. [The LaTeX source](thorin.tex) includes the bibliography and uses no external figures or data. [The checks](checks.py) run separately.

- **Theorem 1, page 2.** Fix $A>a>0$. The normalized beta-prime Thorin laws are ordered by likelihood ratio exactly for $0<b\le 1/2$ and by usual stochastic order exactly for $0<b\le 1$. The theorem also specifies how often the densities and distribution functions cross.
- **Corollary 6, page 6.** The likelihood-ratio comparison for absolute Askey–Wimp–Kerov variables holds over the full parameter range $p>-1$.
- **Theorem 7 and Corollary 8, pages 7–8.** The quotient $Q(x)=U(a,c,x)^{A/a}/U(A,c,x)$ is logarithmically completely monotone for $0\le c\le 1+\min(A,a+2)$. The paper gives additional sufficient ranges for complete monotonicity and an additive factorization for independent beta-prime variables. The optimal upper endpoint in $c$ for fixed $a,A$ remains undetermined here.
- **Theorem 11, page 10.** For $c<0$ and $\alpha>0$, complete monotonicity of $Q(x^\alpha)$ is equivalent to $\alpha\le 1/\min(1-c,2)$.

## Relation to earlier work

[Remark 5(b) of Ferreira and Simon](https://arxiv.org/pdf/2108.09244v2#page=14) asks for the stochastic comparison at $b=1/2$. Their paper already treats a doubling case, several ranges of complete monotonicity and a special compound Poisson formula. The same normalized densities occur as [Model II associated Laguerre spectral measures](https://arxiv.org/pdf/1907.12267#page=6). [Chen’s comparison](https://doi.org/10.5281/zenodo.25437828) retains the two Thorin masses. Its fixed-$b$ inequality compares $A f_{A,b}$ with $a f_{a,b}$.

The manuscript proves the sufficient direction of [Conjecture 2](https://arxiv.org/pdf/2108.09244v2#page=26). Earlier results include [Mao and Tian’s Corollary 3.3](https://arxiv.org/pdf/2611.24348#page=14) and the [proof of the distinct self-convolution identity in Conjecture 1](https://itsdavis.com/solved-conjectures/results/ferreira-simon-beta-prime/). The unrestricted necessity of $c\le1$ already fails, as shown by Salazar and Pudim AI and by [Kao](https://doi.org/10.5281/zenodo.24686469). The bibliography identifies the classical integral, Bessel and transform inequalities used in the proofs.

## Reproduction

Use a standard TeX installation with AMS classes. Run the following command twice to resolve the cross-references.

~~~sh
pdflatex -halt-on-error -interaction=nonstopmode thorin.tex
~~~

The checks require Python 3.10 or newer and [mpmath](https://mpmath.org/). They were tested with mpmath 1.2.1 and 1.4.1. Once installed, they run offline.

~~~sh
python3 checks.py
~~~

Two checks use rational arithmetic. One checks coefficients of the transformed Gauss equation at selected points. The other bounds a fourteenth forward difference from above by $-6\cdot10^{-10}$ when $c=6$, $a=10^{-70}/24$ and $A=2a$. This contradicts the nonnegative even differences required for complete monotonicity. The script includes the analytic bounds on the gamma moments used in that certificate.

The remaining checks use 50 decimal digits. They compare boundary products and continued cylinder integrals, recover distribution functions from complex phases, test the Poisson exponent and estimate derivatives by contour sampling. These finite tests cannot establish the general theorems. A successful run ends with __All finite checks passed.__
