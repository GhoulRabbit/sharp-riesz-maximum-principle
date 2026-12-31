# Sharp growth in the maximum principle for Riesz transforms

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/sharp-riesz-maximum-principle/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/sharp-riesz-maximum-principle/) · [Version 1.0](https://github.com/GhoulRabbit/sharp-riesz-maximum-principle/tree/v1.0)

[VERIFICATION.md](VERIFICATION.md) · [checks.txt](checks.txt) · [verify.py](verify.py)

In dimension three the optimal constant in the [Eiderman–Nazarov maximum principle](https://arxiv.org/abs/1701.04500) satisfies

$$
\lim_{s\uparrow2}(2-s) C_*(3,s)=1.
$$

This answers [Question 4 in Section 8.3 of the paper curated by Ivanisvili](https://github.com/paatai/nazarov-problems/blob/600269d1df9f0367ff5b98432a597469b489391f/paper/riesz-max-principle/main.tex#L673-L679), which asks whether the product stays bounded. Here $C_*(d,s)$ compares the supremum of the field $R_s\mu(x)=\int (x-y)|x-y|^{-s-1}\,d\mu(y)$ in the whole space with its supremum on the support of a nonnegative continuous density of compact support.

## Codimension one

In each fixed dimension $d\ge2$, Theorem 1.1 gives

$$
\lim_{s\uparrow d-1}(d-1-s)C_*(d,s)
  =\frac{2\Gamma(d/2)}{\sqrt{\pi}\,\Gamma((d-1)/2)}.
$$

Theorem 1.2 gives the singular value factor uniformly over all injective linear observations. Theorems 1.3 and 2.3 determine the exact constant on $m$-planes for $m-1\le s<m$, $s>0$, including signed densities. The plane formula works in any norm. A positive Riesz potential of the Laplacian of a support function realizes the required field on the plane.

The ambient upper bound retains the field on the support in a first variation of the stress tensor. Tangential flux through large spheres determines the coefficient. The [earlier result near codimension one](https://github.com/paatai/nazarov-problems/blob/600269d1df9f0367ff5b98432a597469b489391f/paper/reflectionless-below-codimension-one/main.tex#L71-L92) established finiteness for each order sufficiently close to the endpoint from below.

## Order one

For a norm $N$, let $\kappa_\perp(N)$ be the largest ratio $N(n)/N(v)$ over orthogonal Euclidean unit vectors. Theorem 1.4 gives

$$
\lim_{s\uparrow1}(1-s)\frac{C_N(d,s)}{\kappa_\perp(N)}=\frac2\pi
$$

uniformly in all $d\ge2$ and all norms. The coefficient for ball growth in terms of the support bound is $4/\pi^2$. Theorem 6.1 gives this same coefficient for geometric oscillation of weak fields on measures of possibly unbounded support.

For truncation at radius $r$, the leading vector profile is the exterior field multiplied by

$$
\frac2\pi\arcsin\!\left(\min\!\left(1,\frac{\operatorname{dist}(x,\operatorname{supp}\mu)}{r}\right)\right).
$$

Theorem 6.2 describes the error uniformly. For an annulus of inner-to-outer radius ratio $q$, the normalized leading coefficient is $4\arccos(q)/\pi^2$. The final section also treats signed mixtures of truncations.

The argument uses a positive matrix associated with triples of points. Its rank constrains where mass can accumulate even when dimension tends to infinity. A logarithmic shell calculation then accounts for a moving local constant chosen by interpolating geometric medians. Its contribution cancels a quadratic boundary term. The [previous dimension-free bounds](https://github.com/GhoulRabbit/riesz-transform-maximum-principle/blob/6ff3af9f067e380f965f34ee3d57a52573063a20/paper.pdf) gave the order of growth.

## Files

Compile `paper.tex` with XeLaTeX, Times New Roman and TeX Gyre Termes Math installed. Repeat until the cross-references stabilize. Run `python verify.py` for independent checks of selected identities using the Python standard library. The analytic proofs are in the paper.

## 里斯变换最大值原理中的锐增长率

三维的答案是 1，即 (2−s)C*(3,s) 在 s 从下方趋近 2 时收敛到 1。任意固定维数也有显式首项。当 s 从下方趋近 1，欧氏范数下的系数为 2/π，对所有维数一致。一般范数只需乘上垂直单位向量的最大范数比。截断半径与观测点到支撑的距离还决定一个统一的反正弦公式。

## Citation

Zirun Nie. Sharp growth in the maximum principle for Riesz transforms. Preprint, version 1.0, 31 December 2026. https://github.com/GhoulRabbit/sharp-riesz-maximum-principle/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@unpublished{Nie2026SharpRiesz,
  author = {Nie, Zirun},
  title = {Sharp growth in the maximum principle for {Riesz} transforms},
  year = {2026},
  note = {Preprint, version 1.0, 31 December 2026},
  url = {https://github.com/GhoulRabbit/sharp-riesz-maximum-principle/tree/v1.0}
}
```
