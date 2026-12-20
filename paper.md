---
title: "Affine length bounds the conformal excursion on a null cone: a sharp focusing inequality"
description: "A bundle of light rays that keeps expanding can twist the shape of its cross-sections only a bounded amount for a given affine length. We give the exact bound, prove that it is sharp, and describe the extremal profile, which no admissible generator attains."
author: "Michaël Perreault"
date: "2026-12-20"
format: "article"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Affine length bounds the conformal excursion"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** On a vacuum null cone, let a generator stay expanding from $\varepsilon\rho_S$ to $\rho_S$ (area density $\rho^2$) within normalised affine length $\tau\rho_S$ (we call $\tau$ the clock). We prove that its conformal 2-metric, a curve in the hyperbolic plane $\mathbb H^2$, moves a hyperbolic distance less than an explicit sharp constant $D_{\max}(\tau,\varepsilon)$, which is a supremum not attained by any admissible generator and grows without bound as $\varepsilon\to 0$ at fixed $\tau>1$. Geometric input enters through the Raychaudhuri clock identity $\tau=\int_\varepsilon^1 e^{\Xi}dv$ inherited from the preprint of Chandrasekaran ([arXiv:2611.34924](https://arxiv.org/abs/2611.34924)), whose Appendix D states a non-sharp bound; once reduced, the core proof is a one-dimensional convex variational problem in the variable $G(\lambda)=e^{-t-X}$. We prove the closed form of $D_{\max}$ and its unique extremal profile (speed inversely proportional to remaining affine length, with $\Xi(1)=\infty$), the small-excess law, a sharp whole-cut Jensen inequality, the large-clock law $D_{\max}^2=4\Lambda(\ln\tau+\ln\ln\tau+1-\ln\Lambda)+O(\ln\ln\tau/\ln\tau)$ with explicit two-sided bounds valid from $\tau=e^3/\varepsilon$ ($\Lambda=\ln(1/\varepsilon)$), its inverse needle limit $F_\varepsilon(d)=\frac{4\Lambda^2}{e\,d^2}e^{d^2/(4\Lambda)}(1+O(d^{-2}))$, and a sharp patch bound against which the ratio of (D.52b) tends to $e(1-\varepsilon)/(\varepsilon\Lambda)$ as $A^*/A_P\to\infty$ (computed finite-range values about 9, 54 and 370 at $\varepsilon=0.1, 0.01, 0.001$ against limits 10.6, 58.4, 393; at $\varepsilon=10^{-3}$, $D_{\max}$ improves the elementary Raychaudhuri bound by 27 percent at $\tau=2$ and by a factor 4 at $\tau=100$). We also note a rescaling to dimension $n+2$ (factor $(n/2)^{1/2}$), a non-jointly-sharp extension to matter satisfying the null energy condition, and an explicit family showing that the clock alone does not control the shear term in a side remark of Appendix D.3 of [Cha26] not used in its finiteness argument. A Lean 4 development in `lean/` certifies the core pointwise and integrated inequality, while existence of $(\alpha,\beta)$, sharpness, and the geometric reduction rest on the written proof.

**Keywords.** null cone; Raychaudhuri equation; focusing; hyperbolic plane; affine parameter; characteristic initial data.

**MSC 2020.** 83C05, 83C30, 53C22, 49K15.

*Version 1.2, 2026-12-20. DOI: https://doi.org/10.5281/zenodo.24572220. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

Free data for vacuum general relativity on a null cone consist of a conformal 2-metric $\bar q_{AB}$ (unimodular, positive) on each generator, as a function of an area parameter, together with an area density on one cut [Sachs62, Rei12, Rei07]. At each generator the matrix $\bar q$ lies in $SL(2,\mathbb R)/SO(2)$, the hyperbolic plane $\mathbb H^2$ of curvature $-1$. So the conformal metric along a generator is a curve $\gamma$ in $\mathbb H^2$, and its net change between two cuts is a hyperbolic distance $d$, which we call the *conformal excursion*. Its linearisation at null infinity is the linear shear memory [BT87]; we do not call $d$ memory, since the nonlinear memory of [Chr91] is a different effect.

By Theorem 1, a generator that expands from $\varepsilon\rho_S$ to $\rho_S$ while its conformal metric moves a hyperbolic distance $d>0$ needs normalised affine length more than $F_\varepsilon(d)\rho_S$ ($F_\varepsilon$ is defined in Section 3): shear costs affine length, the mechanism behind trapped-surface formation in [Chr08, KR09, AL14]. The bound holds for a fixed cap, at area ratio $1/\varepsilon^2$, so by itself it does not say that a generator focuses.

**Prior art and what is new.** The setting and the identity $u_*=\rho_S\int_\varepsilon^1e^{\Xi}dv$ are in Chandrasekaran [Cha26, (3.26) to (3.27)], with $\Xi$ as in (3.26c) and the metric in (4.21b to c). Its Appendix D already bounds a total variation of the conformal metric by the clock: it defines $D(y)=\int_\varepsilon^1[(\partial_v\bar q)_{AB}\partial_v\bar q^{AB}]^{1/2}dv$ in (D.51), equal to $\sqrt2$ times our hyperbolic length $\ell$, and proves by Cauchy-Schwarz and Hölder $D(y)^2\le 8[1-e^{-t\Xi_y(1)}](\varepsilon t)^{-1}\int_\varepsilon^1e^{t\Xi_y}dv$ in (D.52a) for $t\in(0,1]$, with an averaged form (D.52b); (D.53) to (D.54) use convexity of the clock along geodesic interpolation, which overlaps our Lemma 2. They serve another purpose there (small symplectic area of local deformations) and are not sharp.

*New here:* (i) the exact best constant $D_{\max}(\tau,\varepsilon)$ in closed form, with its unique extremal and a proof that it is a supremum not attained (Theorem 1); (ii) the small-excess law (Proposition 2); (iii) the sharp whole-cut inequality with convex $F_\varepsilon$ (Theorem 3), which contains the classical area bound as its case $d=0$ and improves it whenever the excursion is nonzero; (iv) the large-clock law with explicit two-sided bounds from $\tau=e^3/\varepsilon$ and its second term (Proposition 5), and its inverse, the needle limit of $F_\varepsilon$ (Corollary 6); new relative to [Cha26], and Section 6.2 records what was searched for prior work. *Consequences (Section 6):* a sharp patch bound, for which the logarithmic growth of (D.52b) is proved necessary and the large-clock law $\Phi(\tau)\sim4\ln(1/\varepsilon)\ln\tau$, with $\Phi=D_{\max}^2$, is proved with its second term; the ratio of (D.52b) to the sharp patch bound tends to $e(1-\varepsilon)/(\varepsilon\ln(1/\varepsilon))$ as $A^*/A_P\to\infty$ (proved; $A^*/A_P$ is the clock budget per unit patch area, up to the factor $1-\varepsilon$, Section 6.1), and its finite-range values are computed; the needle limit, the clock needed for a given excursion as the shape becomes a needle, is proved; the observation that the clock alone cannot bound the shear energy used in D.3, a gap in a one-loop consistency check and not in the finiteness argument of Section 5.2 of [Cha26]; the extension to every dimension (factor $(n/2)^{1/2}$) and to matter satisfying the null energy condition. *Not new:* the clock identity, the use of convexity along geodesics, and the existence of some length-clock bound.

# Setup and the clock identity {#sec.setup}

*Hypotheses, used throughout.* Vacuum; smooth characteristic data on a cone; every generator expanding from cap to cut, $\theta>0$ (the expansion, defined below; so the area can serve as parameter); the cap is defined generator by generator by $\rho=\varepsilon\rho_S(y)$ ($y$ labels the generator) as in [Cha26, (3.18)]; the affine parameter $u$ is normalised by $p_\varepsilon:=\partial_u\rho|_{\rm cap}=1$ (the clock of [Cha26, (3.27)] is $p_\varepsilon\Delta u$, which is invariant under rescaling of $u$ and equals $\Delta u$ in this normalisation); the reference area form $\epsilon_0$ has total $\int\epsilon_0=4\pi$. The cap is a regulator inherited from [Cha26]. 

Fix a generator and an affine parameter $u$. Write $q_{AB}$ for the transverse metric and $\rho=(\det q)^{1/4}$ (relative to $\epsilon_0$), so that the area element is $\rho^2\epsilon_0$ and the area density is $\rho^2$; put $\bar q=q/\rho^2$, which has unit determinant, as in [Cha26, (3.17c)]. Since $q^{-1}q'=2(\rho'/\rho)\mathbb 1+\bar q^{-1}\bar q'$ with trace-free second term (prime is $d/du$), the expansion is $\theta=\tfrac12\mathrm{tr}(q^{-1}q')=2\rho'/\rho$, the shear is $\tfrac12\bar q^{-1}\bar q'$ (as a mixed tensor), $\sigma_{AB}\sigma^{AB}=\tfrac14\mathrm{tr}((\bar q^{-1}\bar q')^2)$, and the Raychaudhuri equation $\theta'=-\tfrac12\theta^2-\sigma_{AB}\sigma^{AB}$ reads $2\rho''/\rho-2\rho'^2/\rho^2=-2\rho'^2/\rho^2-\sigma_{AB}\sigma^{AB}$, that is
$$
\rho''=-\tfrac12\,\sigma_{AB}\sigma^{AB}\,\rho .
\tag{2.1}
$$

**The metric.** On unimodular positive symmetric matrices the form $g=\tfrac12\mathrm{tr}(\bar q^{-1}d\bar q\,\bar q^{-1}d\bar q)$ is the hyperbolic metric of curvature $-1$: for $\bar q=\mathrm{diag}(e^{z_1},e^{-z_1})$ it is $dz_1^2$, and on $ac-b^2=1$ it is $-dx_0^2+dx_1^2+dx_2^2$ with $x_0=(a+c)/2$, $x_1=(a-c)/2$, $x_2=b$ (compare [Cha26, (4.21b to c)]). The distance satisfies
$$
\cosh d(\bar q_0,\bar q_1)=\tfrac12\mathrm{tr}(\bar q_0^{-1}\bar q_1).
\tag{2.2}
$$
With $|\gamma_u|_g$ the speed, $\sigma_{AB}\sigma^{AB}=\tfrac12|\gamma_u|_g^2$ and (2.1) reads $\rho''=-\tfrac14|\gamma_u|_g^2\rho$.

**The clock.** Take $v=\rho/\rho_S$ as parameter: the cut is $v=1$, the cap $v=\varepsilon$. With $p=d\rho/du$, $|\gamma_u|^2=p^2|\gamma_\rho|^2$ and (2.1) gives $dp/d\rho=-\tfrac14p\rho|\gamma_\rho|^2$, so $p(v)=p_\varepsilon e^{-\Xi(v)}$ with
$$
\Xi(v)=\tfrac14\int_\varepsilon^v s\,|\partial_s\gamma|_g^2\,ds
\tag{2.3}
$$
([Cha26, (3.26a to c), (4.21b to c)]; at the cut $\Xi(1)=\log(p_\varepsilon/\partial_u\rho|_S)$, [Cha26, (C.16b)]). Since $du=\rho_S\,dv/p$,
$$
u_*(y)=\rho_S(y)\int_\varepsilon^1 e^{\Xi(v)}\,dv .
\tag{2.4}
$$
With $w=\ln s$ one has $s|\gamma_s|^2ds=|\gamma_w|^2dw$, so $\Xi(v)=\tfrac14\int_{\ln\varepsilon}^{\ln v}|\gamma_w|_g^2dw=\tfrac14E[\gamma]$, a quarter of the energy of $\gamma$ in $\mathbb H^2$ (this follows from (2.3) and the substitution, not from (2.2)). Put $t=\ln(v/\varepsilon)\in[0,\Lambda]$, $\Lambda=\ln(1/\varepsilon)$, $a(t)=|\gamma_t|_g\ge0$ and $X(t)=\Xi$. Then $X'=a^2/4$, $X(0)=0$ and
$$
\tau:=\frac{u_*}{\rho_S}=\varepsilon\int_0^\Lambda e^{t+X(t)}\,dt .
\tag{2.5}
$$
The clock depends on the curve only through its speed $a(t)$; the hyperbolic length $\ell=\int_0^\Lambda a\,dt$ bounds the excursion, $d=d(\gamma(0),\gamma(\Lambda))\le\ell$. Always $\tau\ge1-\varepsilon$, with equality iff $a\equiv0$.

# The per-generator theorem {#sec.gen}

For $\ell\ge0$ let $F_\varepsilon(\ell)=\inf\{\tau(a):\ a\ge0,\ a\in L^2,\ \int_0^\Lambda a\,dt=\ell\}$ ($F_\varepsilon(0)=1-\varepsilon$; the infimum is not attained among smooth profiles) and $D_{\max}(\tau,\varepsilon)=\sup\{\int a\,dt:\ \tau(a)=\tau\}$, the inverse of $F_\varepsilon$ (Lemma 2).

**Theorem 1.** Under the hypotheses of Section 2, let $\tau>1-\varepsilon$. There are unique $\alpha\in(0,1)$, $\beta>0$ with
$$
\frac\tau\varepsilon=\frac{\alpha\beta}{(1-\alpha)(1+\beta)},\qquad
\ln\frac1\varepsilon=\frac{\beta\ln\frac1{1-\alpha}-\alpha\ln(1+\beta)}{\alpha+\beta},
$$
and with them
$$
D_{\max}(\tau,\varepsilon)=\frac{2\sqrt{\alpha\beta}}{\alpha+\beta}\,\ln\frac{1+\beta}{1-\alpha}.
$$
Every smooth generator with clock $\tau$ has hyperbolic length $\ell<D_{\max}(\tau,\varepsilon)$, hence excursion $d<D_{\max}$. The constant is a supremum over smooth data, not attained, approached only along sequences converging to the profile $a=c/\lambda$, where $\lambda(t)=\int_t^\Lambda e^{s+X(s)}ds$ is the remaining clock and $c$ a constant (speed inversely proportional to the remaining clock). In parametric form it is $t(\lambda)=\Lambda-\frac1{r_++r_-}\bigl[r_+\ln\frac{r_+}{r_+-\lambda}-r_-\ln\frac{r_-+\lambda}{r_-}\bigr]$ ($r_\pm$ below); it has $\Xi(1)=\infty$ and is not admissible.

*Proof.* The remaining clock decreases strictly from $\lambda_0=\tau/\varepsilon$ to $0$. Use $\lambda$ as variable and $G(\lambda)=e^{-t-X}$, smooth on $[0,\lambda_0]$ because $d\lambda/dt=-e^{t+X}\ne0$. The chain rule gives $G'=(1+X')G^2$, and
$$
\int_0^{\lambda_0}G\,d\lambda=\Lambda,\qquad G(\lambda_0)=1,\qquad G'\ge G^2,\qquad
\ell=2\int_0^{\lambda_0}\sqrt{G'-G^2}\,d\lambda ,
$$
since $a=2\sqrt{X'}$, $X'=G'/G^2-1$, $dt=-G\,d\lambda$. Smooth data have $G(0)=\varepsilon e^{-\Xi(1)}>0$. Let $\mathcal K$ be the set of $G\in C^1[0,\lambda_0]$ satisfying these constraints with $G(0)\ge0$. It is convex, since $G\mapsto G^2$ is convex. The function $h(g,q)=\sqrt{q-g^2}$ is strictly concave on $\{q\ge g^2\}$ ($\sqrt\cdot$ is concave increasing, $q-g^2$ concave, and a segment on which $h$ is affine forces $dg=dq=0$), so $\ell$ has at most one maximiser on $\mathcal K$.

*Candidate.* Let $Q(\lambda)=(r_+-\lambda)(r_-+\lambda)=\tfrac{c^2}4+(r_+-r_-)\lambda-\lambda^2$, $c^2=4r_+r_-$, and $G^*=\lambda/Q$. Then $G^{*\prime}-G^{*2}=c^2/(4Q^2)$, so $a=c/\lambda$ (as $X'=c^2/4\lambda^2$). Put $\alpha=\lambda_0/r_+$, $\beta=\lambda_0/r_-$. Then $G^*(\lambda_0)=1$ is the first equation of the theorem; partial fractions $\lambda/Q=\frac1{r_++r_-}[\frac{r_+}{r_+-\lambda}-\frac{r_-}{r_-+\lambda}]$ turn $\int G^*=\Lambda$ into the second; and $\ell(G^*)=c\int_0^{\lambda_0}d\lambda/Q=\frac c{r_++r_-}\ln\frac{1+\beta}{1-\alpha}$ is the stated $D_{\max}$ (indeed $c/(r_++r_-)=2\sqrt{\alpha\beta}/(\alpha+\beta)$).

*Existence of $(\alpha,\beta)$.* The first equation gives $\beta=r/(1-r)$, $r=\lambda_0(1-\alpha)/\alpha$, for $\alpha\in(\lambda_0/(1+\lambda_0),1)$. Along this curve the right side $\Lambda(\alpha)$ of the second equation is continuous, tends to $\ln(1+\lambda_0)$ as $\alpha\downarrow\lambda_0/(1+\lambda_0)$ ($\beta\to\infty$) and to $0$ as $\alpha\to1$ ($\beta\to0$). Since $\tau>1-\varepsilon$ means $1+\lambda_0>1/\varepsilon$, i.e. $\ln(1+\lambda_0)>\ln(1/\varepsilon)$, the intermediate value theorem gives a solution. For it $r_+>\lambda_0$, so $Q>0$ on $[0,\lambda_0]$ and $G^*\in\mathcal K$, with $G^*(0)=0$.

*Optimality and strictness.* On $[0,\lambda_0]$, $G^{*\prime}-G^{*2}\ge c^2/(4\max Q^2)>0$, so $h$ is smooth near $(G^*,G^{*\prime})$. For $G\in\mathcal K$ put $\eta=G-G^*$; $G_s=G^*+s\eta\in\mathcal K$ and $s\mapsto\ell(G_s)$ is concave, so $\ell(G)\le\ell(G^*)+\frac d{ds}\ell(G_s)|_{0^+}$. Using $h_g=-2\lambda/c$ and $h_q=Q/c$ at $G^*$ and integrating by parts with $\eta(\lambda_0)=0$, $\int\eta=0$,
$$
\frac{d}{ds}\ell(G_s)\Big|_{0^+}=\frac2c\Bigl[Q\eta\Bigr]_0^{\lambda_0}-\frac2c\int_0^{\lambda_0}\bigl(Q'+2\lambda\bigr)\eta\,d\lambda=-\frac c2\,G(0)\le0,
$$
because $Q'+2\lambda=r_+-r_-$ is constant. Hence $\ell(G)\le\ell(G^*)-\frac c2G(0)$, with strict inequality for smooth data ($G(0)>0$). So $G^*$ is the unique maximiser on $\mathcal K$. This also gives uniqueness of $(\alpha,\beta)$: two solutions give two maximisers, and $G^*=\lambda/Q$ determines $Q$, hence $(r_+,r_-)$.

*Sharpness.* Take a smooth feasible $G_0$ with the same $(\tau,\varepsilon)$ and $G_s=(1-s)G^*+sG_0$: feasible, smooth, $G_s(0)>0$, $G_s'-G_s^2\ge(1-s)c^2/(4Q^2)>0$, and $\ell(G_s)\ge(1-s)\ell(G^*)+s\ell(G_0)\to\ell(G^*)$ as $s\to0$. $\square$

Near its end $e^\Xi\sim c^2/(4\lambda)$ and $\lambda\sim(\Lambda-t)^{1/2}$, so $\Xi\to\infty$ logarithmically while the clock converges; the expansion $\theta$ vanishes at the cut, so a bounded clock does not bound $\Xi(1)$.

**Lemma 2.** $F_\varepsilon$ is convex, continuous at $0$ and strictly increasing on $[0,\infty)$; hence $D_{\max}=F_\varepsilon^{-1}$ is well defined on $(1-\varepsilon,\infty)$.

*Proof.* The length is affine in $a$, $X_a=\tfrac14\int a^2$ is convex in $a$ and $e^{t+X}$ is convex increasing in $X$, so $\tau(a)$ is convex and its infimum under an affine constraint is convex in $\ell$. With $F_\varepsilon(0)=1-\varepsilon<F_\varepsilon(\ell)$ for $\ell>0$ (Theorem 1) it is strictly increasing; continuity at $0$ is Proposition 2. $\square$

**Proposition 2 (small excess).** Let $\delta=F_\varepsilon(\ell)-(1-\varepsilon)$. As $\ell\to0$ at fixed $\varepsilon$, $\beta\to\infty$ and, with $B=\ln(1/\varepsilon)+\ln\beta$,
$$
\ell^2=\frac{4(1-\varepsilon)B^2}{\beta}(1+o(1)),\qquad \delta=\frac{(1-\varepsilon)(B-1)}{\beta}(1+o(1)),\qquad\text{so}\qquad \delta=\frac{\ell^2(B-1)}{4B^2}(1+o(1)),
$$
and $B=\ln\frac1{\varepsilon \ell^2}+2\ln B+\ln(4(1-\varepsilon))+o(1)$. In particular $\delta\sim \ell^2/(4\ln(1/(\varepsilon \ell^2)))$ (the relative error is $O(\ln\ln(1/\ell)/\ln(1/\ell))$), and $\ell^2\approx4\delta\bigl(\ln\frac1\varepsilon+\ln\frac1\delta\bigr)$ to leading order, with relative error of order $1/\ln(1/\delta)$ (computed ratio $1.1$ to $1.3$ for $\delta$ from $10^{-4}$ to $10^{-14}$).

*Proof.* A finite limit point of $\beta$ along $\ell\to0$ would give, at $\tau=1-\varepsilon$, a solution of the two equations with $D_{\max}>0$, whereas clock $1-\varepsilon$ forces $a\equiv0$; and $\beta\to0$ is excluded because $\Lambda(\alpha)\to0\ne\ln(1/\varepsilon)$. So $\beta\to\infty$. The first equation gives $1-\alpha=\beta/((1+\beta)\lambda_0+\beta)$, so with $1+\lambda_0=(1+\delta)/\varepsilon$ and $\kappa=\lambda_0/(1+\lambda_0)\to1-\varepsilon$, $\ln\frac1{1-\alpha}=\Lambda+\ln(1+\delta)+\kappa/\beta+O(\beta^{-2})$. The second equation, multiplied by $\alpha+\beta$, becomes $\beta\ln(1+\delta)=\alpha(\Lambda+\ln(1+\beta))-\kappa+o(1)$, and $\alpha\to\kappa$, giving $\beta\delta=\kappa(B-1)+o(1)$. In $\ell$, $\ln\frac{1+\beta}{1-\alpha}=B+o(1)$ and $2\sqrt{\alpha\beta}/(\alpha+\beta)=2\sqrt{\kappa/\beta}(1+o(1))$, so $\ell^2=4\kappa B^2/\beta\,(1+o(1))$. Dividing gives $\delta/\ell^2=(B-1)/(4B^2)(1+o(1))$; solving $\beta=4\kappa B^2/\ell^2$ for $\ln\beta$ gives the implicit equation for $B$. $\square$

Numerically $\delta$ matches the parametric form to $1.0000$ ($\varepsilon=10^{-1}$ to $10^{-12}$, $\beta$ up to $10^{10}$); the leading form $\ell^2/(4\ln(1/(\varepsilon \ell^2)))$ is approached only logarithmically (ratio $0.42$ to $0.80$ in that range), so the implicit form is the useful statement.

# The whole-cut theorem {#sec.cut}

On a cut $S$ with area density $\rho_S$ and area $A=\int_S\rho_S^2\epsilon_0$ let $d(y)=d(\bar q(\varepsilon,y),\bar q(1,y))$, by (2.2). Let $\langle d\rangle_A=\int\rho_S^2d\,\epsilon_0/A$ and $\bar u_*=\int u_*\rho_S\epsilon_0/\int\rho_S\epsilon_0$.

**Theorem 3.** Under the hypotheses of Section 2, with a smooth cut,
$$
\bar u_*\ \ge\ \Bigl(\frac A{4\pi}\Bigr)^{1/2}F_\varepsilon\bigl(\langle d\rangle_A\bigr),
$$
and the same with $d(y)$ replaced by the hyperbolic length of $\gamma$. The inequality is sharp: equality holds in the supremum sense when $\rho_S$ is constant and every generator approaches the extremal of Theorem 1 of the same length.

*Proof.* By Theorem 1, $u_*(y)\ge\rho_S(y)F_\varepsilon(d(y))$ (as $F_\varepsilon$ is increasing and $d\le\ell$). Integrating against $\rho_S\epsilon_0$ and using Jensen and Lemma 2, $\bar u_*\int\rho_S\epsilon_0\ge A\langle F_\varepsilon(d)\rangle_A\ge A\,F_\varepsilon(\langle d\rangle_A)$; and $\int\rho_S\epsilon_0\le(4\pi A)^{1/2}$ by Cauchy-Schwarz. $\square$

The per-generator problems decouple (no angular derivatives in the clock; free conformal data).

**Classical corollary.** Since $F_\varepsilon(0)=1-\varepsilon$ and $F_\varepsilon$ is increasing, $\bar u_*\ge(1-\varepsilon)(A/4\pi)^{1/2}$ for all data: the classical statement behind footnote 8 and (5.21c) of [Cha26] (an operator inequality there, which we do not recover). Every classical solution with $\bar u_*\le L$ satisfies $A\,F_\varepsilon(\langle d\rangle_A)^2\le4\pi L^2$; at $\langle d\rangle_A=0$ this is the classical content of (5.21d).

# Comparison with other bounds {#sec.comp}

*Elementary bound.* Integrating (2.1) from cap to cut, $p_S-p_\varepsilon=-\tfrac14\int|\gamma_u|^2\rho\,du$, so $\int|\gamma_u|^2\rho\,du\le4p_\varepsilon=4$. By Cauchy-Schwarz, $\ell^2\le4\int du/\rho$. Since $\rho$ is concave in $u$ it lies above its chord from $\varepsilon\rho_S$ to $\rho_S$ over $\Delta u=\tau\rho_S$, so $\int du/\rho\le\tau\ln(1/\varepsilon)/(1-\varepsilon)$, and
$$
\ell\le L_{\rm el}(\tau,\varepsilon)=2\Bigl(\frac{\tau\ln(1/\varepsilon)}{1-\varepsilon}\Bigr)^{1/2}.
$$
It grows like $\tau^{1/2}$ and does not vanish as $\tau\to1-\varepsilon$.

*Appendix D of [Cha26].* With $\int_\varepsilon^1e^{t\Xi}dv\le\tau^t(1-\varepsilon)^{1-t}$ (Hölder), $D=\sqrt2\ell$, and the factor $1-e^{-t\Xi_y(1)}$ bounded by $1$ (the only bound the clock gives, since it does not bound $\Xi(1)$), (D.52a) gives $\ell^2\le(4/\varepsilon)\min_{t\in(0,1]}\tau^t(1-\varepsilon)^{1-t}/t$. The factor $1/\varepsilon$ makes it weak here; it is designed for small patches.

At $\varepsilon=10^{-3}$ (exact closed form evaluated to 30 digits), the table below compares the largest hyperbolic length compatible with clock $\tau$ across the three bounds.

: Comparison of the sharp bound $D_{\max}$, the elementary Raychaudhuri bound $L_{\mathrm{el}}$, their ratio $L_{\mathrm{el}}/D_{\max}$, and the Appendix D bound (D.52a) at $\varepsilon=10^{-3}$.

| $\tau$ | $D_{\max}$ (sharp) | $L_{\rm el}$ | $L_{\rm el}/D_{\max}$  | (D.52a), bound on $\ell$, not $D$ |
|---|---|---|---|---|
| 1.01 | 0.812 | 5.29 | 6.5 | 63.6 |
| 2 | 5.414 | 7.44 | 1.37 | 89.4 |
| 10 | 9.269 | 16.6 | 1.79 | 158 |
| 100 | 12.65 | 52.6 | 4.16 | 224 |

Figure 1 shows the three bounds over $\tau$. The sharp bound is below the elementary one for every $\tau$ (as it must be) and the gain is smallest near $\tau=2$ (the elementary bound is $37$ percent above $D_{\max}$ there, $D_{\max}$ is $27$ percent below it); the sharp bound vanishes as $\tau\to1-\varepsilon$ and for large $\tau$ it replaces growth $\tau^{1/2}$ by growth like $\sqrt{4\ln(1/\varepsilon)\ln\tau}$ (lower bound proved in Section 6.1, the matching upper bound, with its second term, proved in Section 6.2, Proposition 5). At fixed $\tau>1$, $D_{\max}\to\infty$ as $\varepsilon\to0$, since $D_{\max}^2\ge4\ln(1/\varepsilon)\ln\tau$ (Section 6.1); numerically $3.75$, $4.71$, $6.17$, $8.30$ at $\tau=1.5$, $\varepsilon=10^{-2},10^{-4},10^{-8},10^{-16}$. So no bound in terms of $\tau$ alone holds uniformly in $\varepsilon$, and at fixed $\tau$ the cap cannot be removed. Whether vertex regularity (bounded $|\partial_s\gamma|$ as $s\to0$) gives an $\varepsilon$-uniform bound is open.

![The sharp bound $D_{\max}$, the elementary bound $L_{\rm el}$ and the Appendix D bound (D.52a) over the clock excess $\tau-(1-\varepsilon)$, $\varepsilon=10^{-3}$ (computed from the closed form).](figures/fig1_dmax.pdf){width=75%}

<!-- audio-description
Figure 1 is a graph with both axes on a logarithmic scale. The horizontal axis is the clock excess, from 0.001 up to 1000. The vertical axis is the largest hyperbolic length. Three curves rise from left to right: a solid black curve for the sharp bound, a dashed blue curve for the elementary bound above it, and a dotted red curve for the Appendix D bound, higher still. On the left the black curve starts well below 1 and rises steeply, while the blue curve stays nearly flat at about 5, so the two come closest near a clock excess of 1, that is a clock value of 2. To the right the blue curve grows like the square root of the clock and the black curve flattens, so the gap widens for large values.
-->

At fixed endpoints the clock minimiser lies on the geodesic: rescaling the speed of a given curve by $d/\ell$ (so that it runs along the geodesic with the same parametrisation) lowers $\Xi$ and keeps the endpoint.

# Consequences and extensions {#sec.ext}

This section collects five consequences of Theorem 1. Each is labelled *proved* or *computed*, and where a step rests on a numerical check this is said at the step.

## A sharp patch bound {#sec.patch}

In the one-loop analysis of [Cha26, Appendix D.3] a clock budget on a patch $P$ of area $A_P$ is combined with the total-variation bound (D.52a) to bound $\int_PD^2\,dA$, where $D=\sqrt2\,\ell$ (D.51). Write the budget as in (D.50): $\int_P\tau_y\,dA\le(1-\varepsilon)A^*$. Let $\Phi(\tau)=D_{\max}(\tau,\varepsilon)^2$ for $\tau>1-\varepsilon$ and $\Phi(1-\varepsilon)=0$. It is increasing and $\Phi\le L_{\rm el}^2$, which is linear in $\tau$. Let $\hat\Phi$ be its least concave majorant on $[1-\varepsilon,\infty)$; it is finite, increasing and concave.

**Proposition 4 (proved).** Under the budget (D.50),
$$
\int_PD(y)^2\,dA\ \le\ 2A_P\,\hat\Phi\!\Bigl(\frac{(1-\varepsilon)A^*}{A_P}\Bigr).
$$
It is sharp at every clock value $x$ with $\hat\Phi(x)=\Phi(x)$: take every generator in $P$ with clock $x=(1-\varepsilon)A^*/A_P$ and close to the extremal of Theorem 1.

*Proof.* By Theorem 1, $D(y)^2=2\ell_y^2\le2\Phi(\tau_y)\le2\hat\Phi(\tau_y)$. Jensen's inequality for the concave function $\hat\Phi$ and the probability measure $dA/A_P$ gives $\int_P\hat\Phi(\tau_y)dA\le A_P\hat\Phi(\langle\tau\rangle_P)$, and $\hat\Phi$ is increasing with $\langle\tau\rangle_P\le(1-\varepsilon)A^*/A_P$. For sharpness, a constant clock $x$ with extremal-like generators gives $2A_P\Phi(x)$ in the supremum sense. $\square$

The proof does not use concavity of $\Phi$ itself. Numerically $\Phi$ is concave: all second divided differences are negative on a grid of 49 points in $\ln\tau$, for $\varepsilon=10^{-1},10^{-3},10^{-6}$ (computed), so numerically $\hat\Phi=\Phi$ there and the bound reads $2A_P\,D_{\max}((1-\varepsilon)A^*/A_P,\varepsilon)^2$. An analytic proof of concavity is not given here.

*Comparison with (D.52b).* The bound (D.52b) of [Cha26] reads $\int_PD^2dA\le8e(1-\varepsilon)(A_P/\varepsilon)[1+\ln(A^*/A_P)]$. Two statements about large clock, both proved: the lower half here and the upper half, with the second term, in the next subsection.

*Proved (lower half).* For every $\tau>1$, $\Phi(\tau)\ge4\ln(1/\varepsilon)\ln\tau$. Indeed the constant-speed curve $a\equiv2\sqrt{k-1}$, $k>1$, is admissible, has $X=(k-1)t$, clock $\varepsilon(e^{k\Lambda}-1)/k$ and length $2\Lambda\sqrt{k-1}$. Choose $k$ so that the clock equals $\tau$ (possible: the clock increases continuously in $k$, from $1-\varepsilon$ as $k\to1$ to infinity). Then $\tau=\varepsilon(e^{k\Lambda}-1)/k$. From $e^{k\Lambda}>\tau k/\varepsilon$ one gets $k-1>(\ln\tau+\ln k)/\Lambda>\ln\tau/\Lambda$, so the length squared exceeds $4\Lambda\ln\tau$, and $\Phi\ge$ that by Theorem 1. Hence no bound on $\int_PD^2dA$ can grow more slowly than $A_P\ln(A^*/A_P)$ with this coefficient: the logarithm of (D.52b) is necessary, not an artefact.

*Proved (upper half), Section 6.2.* For $\tau\ge e^3/\varepsilon$, $\Phi(\tau)>4\ln(1/\varepsilon)(\ln\tau+\ln\ln\tau+1-\ln\ln(1/\varepsilon))$ and $\Phi(\tau)\le$ the same plus an explicit $\psi_+(\ln\tau)$ (Proposition 5), so $\Phi(\tau)/(4\ln(1/\varepsilon)\ln\tau)\to1$, with relative error of order $\ln\ln\tau/\ln\tau$. The ratio of $\Phi$ to $4\ln(1/\varepsilon)\ln\tau$ is $1.26$, $1.18$, $1.12$, $1.08$ at $\tau=10^2,10^4,10^8,10^{16}$ ($\varepsilon=10^{-3}$ only, computed), decreasing slowly toward $1$, while the difference $\Phi-4\ln(1/\varepsilon)\ln\tau$ still grows (from $46$ to $77$ over that range) as the $\ln\ln\tau$ term of Proposition 5 takes over (the first two values lie below $\tau_0=e^3/\varepsilon$, where Proposition 5 does not apply). Under that law (Proposition 5), the prefactor of (D.52b) is the loose part: it comes from bounding the weight $1/v$ on $[\varepsilon,1]$ by $1/\varepsilon$, whereas the coefficient of the proved law is $\ln(1/\varepsilon)$. The ratio of the bound (D.52b) to the sharp bound tends to $e(1-\varepsilon)/(\varepsilon\ln(1/\varepsilon))$ as $A^*/A_P\to\infty$ (proved, Section 6.2, Lemma 7: the least concave majorant $\hat\Phi$ lies between $\Psi(\ln\tau)$ and $\Psi(\ln\tau)+C$; the limits are $10.6$, $58.4$ and $393$ at $\varepsilon=0.1$, $0.01$ and $0.001$). For $A^*/A_P$ between $10^3$ and $10^{12}$ the ratio is about $9$, $54$ and $370$ at those $\varepsilon$ (computed: ranges $9.1$ to $9.8$, $53$ to $55$, $369$ to $373$; outside that range it differs, for example $417$ at $A^*/A_P=10$, $\varepsilon=10^{-3}$), and it grows without bound as $\varepsilon\to0$. This is not a criticism of (D.52b), which was written for another purpose.

## The large-clock law and the needle limit {#sec.needle}

Section 6.1 states the large-clock law $\Phi(\tau)\sim4\ln(1/\varepsilon)\ln\tau$ with its lower half proved. This subsection proves the upper half with explicit constants, gives the second term, and inverts the law into a statement about $F_\varepsilon$. Each statement is labelled *proved* or *computed*. The script `code/needle_limit.py` carries the numerical checks quoted below (parts F to J of its output).

**Notation.** Fix $\varepsilon\in(0,1)$ and write $\Lambda=\ln(1/\varepsilon)$, $T=\ln\tau$, $\lambda_0=\tau/\varepsilon$. For the solution $(\alpha,\beta)$ of Theorem 1 put
$$
\mu=\ln\frac1{1-\alpha},\qquad \ell_\beta=\ln(1+\beta),\qquad x=\mu-\Lambda,\qquad m=\Lambda+\ell_\beta ,
$$
and
$$
\Psi(T)=4\Lambda\bigl(T+\ln T+1-\ln\Lambda\bigr),\qquad R(\tau)=D_{\max}(\tau,\varepsilon)^2-\Psi(\ln\tau).
$$
Let $T_0=3+\Lambda$, that is $\tau_0=e^3/\varepsilon$. For $T\ge T_0$ define
$$
\bar s=\frac{(\Lambda+T)\bigl(\ln(1+T/\Lambda)+2\varepsilon/\tau\bigr)}{\Lambda+T-1},
$$
$$
\psi_-(T)=4\Lambda\ln\!\Bigl(1+\frac{\ln\bigl(1+(T-1)/\Lambda\bigr)}{T}\Bigr)+\max\Bigl(0,\ \frac{2\Lambda^2}{(1+\varepsilon/\tau)(T+\bar s)}-\frac{(4+2\Lambda)\Lambda^2}{(T-1)^2}\Bigr),
$$
$$
\psi_+(T)=\frac{4\Lambda\bar s}{T}+\frac{2\Lambda^2}{T-1}+\frac{\tfrac43\Lambda^3+2\Lambda}{(T-1)^2}+\frac{8\Lambda\varepsilon}{\tau}.
$$
Here $\tau=e^T$, so $\varepsilon/\tau=\varepsilon e^{-T}$. Note $\psi_-(T)>0$.

**Proposition 5 (large clock, proved).** For every $\tau\ge\tau_0=e^3/\varepsilon$,
$$
\Psi(\ln\tau)+\psi_-(\ln\tau)\ <\ D_{\max}(\tau,\varepsilon)^2\ <\ \Psi(\ln\tau)+\psi_+(\ln\tau).
$$
In particular $D_{\max}(\tau,\varepsilon)^2>4\Lambda(\ln\tau+\ln\ln\tau+1-\ln\Lambda)$ for all $\tau\ge e^3/\varepsilon$, a strict lower bound, and, at fixed $\varepsilon$ as $\tau\to\infty$,
$$
D_{\max}(\tau,\varepsilon)^2=4\Lambda\bigl(\ln\tau+\ln\ln\tau+1-\ln\Lambda\bigr)+\frac{4\Lambda\ln(T/\Lambda)+2\Lambda^2}{T}+O\!\Bigl(\frac{\ln^2T}{T^2}\Bigr),\qquad T=\ln\tau .
$$
So $\Phi(\tau)/(4\Lambda\ln\tau)\to1$, with relative error of order $\ln\ln\tau/\ln\tau$. For $1<\tau<\tau_0$ (the function $R$ is defined only for $\tau>1$, that is $T=\ln\tau>0$, because $\Psi$ contains $\ln T$) we have no proof that $R>0$; it holds on a grid in $T$ (computed, below). The statement is trivial wherever $\Psi(T)\le0$, since $D_{\max}^2>0$.

*Proof.* Throughout $T\ge T_0$, so $\tau\ge e^3/\varepsilon$.

*Step 1: two exact identities.* The first equation of Theorem 1 is $\lambda_0=\alpha\beta/((1-\alpha)(1+\beta))$, that is $1/(1-\alpha)=\lambda_0(1+\beta)/(\alpha\beta)$. Taking logarithms with $\ln\lambda_0=T+\Lambda$,
$$
x=T+\ln\frac{1+\beta}{\alpha\beta}.\tag{6.1}
$$
Solving the same equation for $\alpha$ gives $\alpha=\lambda_0(1+\beta)/(\lambda_0(1+\beta)+\beta)$, hence $1-\alpha=\beta/(\lambda_0(1+\beta)+\beta)\le\beta/\lambda_0$ and $0<-\ln\alpha=\ln\bigl(1+\beta/(\lambda_0(1+\beta))\bigr)\le\ln(1+1/\lambda_0)<1/\lambda_0=\varepsilon/\tau$.

The second equation of Theorem 1, multiplied by $\alpha+\beta$, reads $\beta \mu-\alpha\ell_\beta=(\alpha+\beta)\Lambda$, that is
$$
\beta x=\alpha m.\tag{6.2}
$$
Hence $\mu+\ell_\beta=x+m=(\alpha/\beta+1)m=(\alpha+\beta)m/\beta$, and since $\ln\frac{1+\beta}{1-\alpha}=\mu+\ell_\beta$, Theorem 1 gives
$$
D_{\max}=\frac{2\sqrt{\alpha\beta}}{\alpha+\beta}\cdot\frac{(\alpha+\beta)m}{\beta}=2\sqrt{\frac\alpha\beta}\,\bigl(\Lambda+\ln(1+\beta)\bigr),\qquad D_{\max}^2=4\,m\cdot\frac{\alpha m}\beta=4mx=4(\mu-\Lambda)\bigl(\Lambda+\ln(1+\beta)\bigr).\tag{6.3}
$$
These two identities hold for every $\tau>1-\varepsilon$. (Computed: both hold to $10^{-40}$ at 50 digits for $\varepsilon\in\{0.99,0.9,0.5,0.1,10^{-3},10^{-6},10^{-12},10^{-30}\}$ and $T$ from $T_0$ to $10^6$, residuals at most $2\cdot10^{-43}$.)

*Step 2: coarse bounds.* Since $\alpha<1$ we have $\alpha\beta<\beta<1+\beta$, so by (6.1) $x>T$. Since $\ell_\beta\le\beta$, (6.2) gives $\beta=\alpha m/x<(\Lambda+\beta)/T$, so
$$
\beta<\frac{\Lambda}{T-1}\le\frac\Lambda{2+\Lambda}<1\qquad(T\ge3+\Lambda).\tag{6.4}
$$
In particular $\beta<\min(1,\Lambda)$.

*Step 3: the four-term split.* Eliminating $\ln\beta$ from (6.1) with (6.2), $-\ln\beta=\ln x-\ln m-\ln\alpha$, gives $x=T+\ln x+\ell_\beta-2\ln\alpha-\ln m$. Insert it in $D_{\max}^2=4mx=4\Lambda x+4\ell_\beta x$, with $\ln m=\ln\Lambda+\ln(1+\ell_\beta/\Lambda)$ in the first part and $\ell_\beta x=\alpha m\ell_\beta/\beta=m\ell_\beta/\beta-(1-\alpha)m\ell_\beta/\beta$ in the second. Subtracting $\Psi(T)$,
$$
R=4\Lambda\ln\frac xT+4g(\beta)-8\Lambda\ln\alpha-\frac{4(1-\alpha)(\Lambda+\ell_\beta)\ell_\beta}\beta,\tag{6.5}
$$
$$
g(\beta)=\frac{(\Lambda+\ell_\beta)\ell_\beta}\beta-\Lambda+\Lambda\ell_\beta-\Lambda\ln\Bigl(1+\frac{\ell_\beta}\Lambda\Bigr).
$$
This is exact. (Computed: (6.5) holds to $10^{-40}$ on the grid below.) We bound the four terms in turn; write $\varsigma=\varepsilon/\tau$.

*Term 1.* Put $s=x-T=\ln(1+1/\beta)-\ln\alpha$, so $\ln(x/T)=\ln(1+s/T)$. Lower bound: by (6.4), $1/\beta>(T-1)/\Lambda$, and $-\ln\alpha>0$, so
$$
s>\ln\Bigl(1+\frac{T-1}\Lambda\Bigr),\qquad \ln\frac xT>\ln\Bigl(1+\frac{\ln(1+(T-1)/\Lambda)}T\Bigr).
$$
Upper bound: by (6.2) and $m\ge\Lambda$, $1/\beta=x/(\alpha m)\le(T+s)/(\alpha\Lambda)$, and $1/\alpha\le1+\varsigma$ (Step 1). Since $1+c(1+\varsigma)\le(1+c)(1+\varsigma)$, $\ln(1+1/\beta)\le\ln(1+(T+s)/\Lambda)+\varsigma$. By concavity of the logarithm, $\ln(1+(T+s)/\Lambda)\le\ln(1+T/\Lambda)+s/(\Lambda+T)$. With $-\ln\alpha<\varsigma$ this gives $s\le\ln(1+T/\Lambda)+2\varsigma+s/(\Lambda+T)$, and since $\Lambda+T>1$,
$$
s\le\bar s,\qquad \ln\frac xT\le\frac sT\le\frac{\bar s}T .
$$
Also $\beta=\alpha m/x\ge\alpha\Lambda/(T+\bar s)$.

*Term 2.* We show, for $0<\beta<1$ (recall $\ell_\beta=\ln(1+\beta)$),
$$
\frac{\Lambda\beta}2-\beta^2\Bigl(1+\frac\Lambda2\Bigr)\ \le\ g(\beta)\ \le\ \frac{\Lambda\beta}2+\beta^2\Bigl(\frac\Lambda3+\frac1{2\Lambda}\Bigr).\tag{6.6}
$$
Write $g=\ell_\beta^2/\beta+\Lambda(\ell_\beta-\beta)/\beta+\Lambda\ell_\beta-\Lambda\ln(1+\ell_\beta/\Lambda)$. For the lower bound use $\ell_\beta\ge\beta-\beta^2/2$, which gives $(\ell_\beta-\beta)/\beta\ge-\beta/2$, $\ell_\beta\ge\beta-\beta^2/2$ and $\ell_\beta^2/\beta\ge\beta(1-\beta)$ (because $(1-\beta/2)^2\ge1-\beta$), and $\Lambda\ln(1+\ell_\beta/\Lambda)\le\ell_\beta\le\beta$. Summing, $g\ge-\Lambda\beta/2+\Lambda\beta-\Lambda\beta^2/2-\beta+\beta-\beta^2$, which is the left side. For the upper bound use $\ell_\beta\le\beta-\beta^2/2+\beta^3/3$ and $\ln(1+y)\ge y-y^2/2$ with $y=\ell_\beta/\Lambda$, so $\Lambda\ln(1+\ell_\beta/\Lambda)\ge\ell_\beta-\ell_\beta^2/(2\Lambda)$. Then
$$
g\le\Bigl(\frac{\ell_\beta^2}\beta-\ell_\beta\Bigr)+\Lambda\Bigl(\ell_\beta\Bigl(1+\frac1\beta\Bigr)-1\Bigr)+\frac{\ell_\beta^2}{2\Lambda}.
$$
The first bracket is $-\ell_\beta(\beta-\ell_\beta)/\beta\le0$. In the second, $\ell_\beta(1+1/\beta)-1\le\beta/2-\beta^2/6+\beta^3/3\le\beta/2+\beta^2/3$ for $\beta<1$. The last term is at most $\beta^2/(2\Lambda)$. This is the right side.

By (6.4), $\beta<\Lambda/(2+\Lambda)$, so the lower bound in (6.6) is positive: $g>0$. With $\beta<\Lambda/(T-1)$,
$$
4g\le\frac{2\Lambda^2}{T-1}+\frac{\bigl(\tfrac43\Lambda^3+2\Lambda\bigr)}{(T-1)^2},
$$
and, using $\beta\ge\alpha\Lambda/(T+\bar s)$ and $\alpha\ge1/(1+\varsigma)$,
$$
4g\ge2\Lambda\beta-(4+2\Lambda)\beta^2\ge\frac{2\Lambda^2}{(1+\varsigma)(T+\bar s)}-\frac{(4+2\Lambda)\Lambda^2}{(T-1)^2}.
$$
Since $g>0$ we may also replace the lower bound by its maximum with $0$.

*Terms 3 and 4.* Together, $-8\Lambda\ln\alpha-4(1-\alpha)(\Lambda+\ell_\beta)\ell_\beta/\beta$. Since $-\ln\alpha\ge1-\alpha$ and $\ell_\beta\le\beta$, this is at least $8\Lambda(1-\alpha)-4(1-\alpha)(\Lambda+\beta)=4(1-\alpha)(\Lambda-\beta)\ge0$, because $\beta<\Lambda$. It is at most $-8\Lambda\ln\alpha<8\Lambda\varsigma$.

*Step 4: assembly.* Adding the bounds on the four terms in (6.5), $\psi_-<R<\psi_+$: the left inequality is strict by the strict lower bound on $\ln(x/T)$, and the right one is strict because $\ln(x/T)<s/T\le\bar s/T$ and the upper bound of Terms 3 and 4 is strict (Terms 2 to 4 otherwise as above). This proves the two-sided bound. For the expansion, as $T\to\infty$ at fixed $\varepsilon$: $\bar s=\ln(T/\Lambda)+O(\ln T/T)$, so $4\Lambda\bar s/T=4\Lambda\ln(T/\Lambda)/T+O(\ln T/T^2)$; $2\Lambda^2/(T-1)=2\Lambda^2/T+O(T^{-2})$; the remaining terms of $\psi_+$ are $O(T^{-2})$. In $\psi_-$, $4\Lambda\ln(1+\ln(1+(T-1)/\Lambda)/T)=4\Lambda\ln(T/\Lambda)/T+O(\ln^2T/T^2)$ and the second part is $2\Lambda^2/T+O(\ln T/T^2)$. Both bounds agree to $O(\ln^2T/T^2)$. $\square$

*Computed checks of Proposition 5* (`code/needle_limit.py`, parts G and H). On a grid of 64 points, $\varepsilon\in\{0.99,0.9,0.5,0.1,10^{-3},10^{-6},10^{-12},10^{-30}\}$ and eight values of $T$ from $T_0$ to $10^6$ (geometric spacing), $\psi_-<R<\psi_+$ holds at every point, as do all the intermediate claims above (the bounds on $x$, $\beta$, $g$, $\alpha$ and the two terms). The ratio $R/\psi_+$ is between $0.38$ and $0.58$ at $T=T_0$ and above $0.9999$ at $T=10^6$ for these $\varepsilon$. For example, at $\varepsilon=10^{-3}$: at $T_0=9.91$, $R=9.83$, $\psi_-=2.22$, $\psi_+=19.06$; at $T=10^4$, $R=0.029640$, $\psi_-=0.029631$, $\psi_+=0.029662$. Below $\tau_0$ (part H), $R>0$ at every point of the grid $T_k=kT_0/400$, $k=1,\dots,400$ (so $T\in(0,T_0]$, that is $\tau\in(1,\tau_0]$; the grid is in $T=\ln\tau$, not in $\tau$) for $\varepsilon\in\{0.9,0.1,10^{-3},10^{-6},10^{-12},10^{-30}\}$; the smallest value on each grid sits at $T_0$. This is computed, not proved.

**Corollary 6 (needle limit, proved).** Let $d\ge d_0:=D_{\max}(e^3/\varepsilon,\varepsilon)$, $T_F=\ln F_\varepsilon(d)$ and $Y=d^2/(4\Lambda)$. Put $\varpi=R(F_\varepsilon(d))/(4\Lambda)$ and $b=\ln T_F+1-\ln\Lambda$. Then, exactly,
$$
F_\varepsilon(d)=\frac{4\Lambda^2}{e\,d^2}\,e^{\,d^2/(4\Lambda)}\,\Omega,\qquad \Omega=e^{-\varpi}\Bigl(1+\frac{b+\varpi}{T_F}\Bigr),
$$
and, with $\varpi_\pm=\psi_\pm(T_F)/(4\Lambda)$ and $q(r)=e^{-r}(1+(b+r)/T_F)$,
$$
q(\varpi_+)\le \Omega\le q(\varpi_-),\qquad \Omega=1+\frac{1-\Lambda/2}{T_F}+O\!\Bigl(\frac{\ln^2T_F}{T_F^2}\Bigr).
$$
Consequently, as $d\to\infty$ at fixed $\varepsilon$,
$$
F_\varepsilon(d)=\frac{4\Lambda^2}{e\,d^2}\,e^{\,d^2/(4\Lambda)}\Bigl(1+\frac{4\Lambda(1-\Lambda/2)}{d^2}+O\!\Bigl(\frac{\ln^2d}{d^4}\Bigr)\Bigr).
$$

*Proof.* By Lemma 2, $F_\varepsilon$ is increasing and $D_{\max}(F_\varepsilon(d),\varepsilon)=d$, so $d\ge d_0$ gives $F_\varepsilon(d)\ge e^3/\varepsilon$, that is $T_F\ge T_0$, and the proposition applies at $T_F$. By definition of $R$, $d^2=\Psi(T_F)+4\Lambda\varpi$, so $Y=T_F+b+\varpi$. Then $e^{-b}=\Lambda/(eT_F)$ and
$$
F_\varepsilon(d)=e^{T_F}=e^{\,Y-b-\varpi}=\frac{\Lambda}{eT_F}e^{Y}e^{-\varpi}=\frac{\Lambda}{eY}e^{Y}\cdot e^{-\varpi}\frac Y{T_F},
$$
with $\Lambda/Y=4\Lambda^2/d^2$ and $Y/T_F=1+(b+\varpi)/T_F$. This is the exact form. For fixed $T_F$ and $b$, $\partial_rq(r)=-e^{-r}\bigl(T_F+\ln T_F-\ln\Lambda+r\bigr)/T_F<0$ for $r\ge0$, because $T_F>\Lambda$ gives $\ln T_F>\ln\Lambda$ (and $T_F\ge3$ makes the other terms positive); so $q$ is decreasing, and $\psi_-<4\Lambda\varpi<\psi_+$ gives $q(\varpi_+)\le \Omega\le q(\varpi_-)$. For the expansion, Proposition 5 gives $\varpi=(\ln(T_F/\Lambda)+\Lambda/2)/T_F+O(\ln^2T_F/T_F^2)$, so $\Omega=1-\varpi+b/T_F+O(\ln^2T_F/T_F^2)=1+(1-\Lambda/2)/T_F+O(\ln^2T_F/T_F^2)$. Finally $Y/T_F=1+O(\ln Y/Y)$ gives $1/T_F=(1/Y)(1+O(\ln Y/Y))$ and $Y=d^2/(4\Lambda)$ gives the last display. $\square$

*Computed check* (`code/needle_limit.py`, part I). The exact form holds to $10^{-40}$ at 50 digits at nine pairs $(\varepsilon,d)$ with $d\ge d_0$ ($\varepsilon=0.1,10^{-3},10^{-12}$), and $q(\varpi_+)\le \Omega\le q(\varpi_-)$ at each. At $\varepsilon=0.1$, $d=295$: $\Omega=0.999984$, and $1+(1-\Lambda/2)/T_F=0.999984$ with $T_F=9439.3$. At $\varepsilon=10^{-3}$, $d=884$: $\Omega=0.99991$.

**Remark (the factor $e$; proved, with one computed part).** The constant-speed curve $a\equiv2\sqrt{k-1}$ has length $2\Lambda\sqrt{k-1}$ and clock $\varepsilon(e^{k\Lambda}-1)/k$ (Section 6.1). At length $d$, $k=1+d^2/(4\Lambda^2)$, and since $\varepsilon e^{\Lambda}=1$ its clock is
$$
\tau_c(d)=\frac{4\Lambda^2}{4\Lambda^2+d^2}\bigl(e^{\,d^2/(4\Lambda)}-\varepsilon\bigr).
$$
It is admissible, so $\tau_c\ge F_\varepsilon(d)$. By Corollary 6 (the exact form holds for $d\ge d_0$; the identity in fact holds whenever $T_F>0$) the ratio is exactly
$$
\frac{\tau_c(d)}{F_\varepsilon(d)}=\frac{e\,\bigl(1-\varepsilon e^{-d^2/(4\Lambda)}\bigr)}{(1+4\Lambda^2/d^2)\,\Omega}\ \longrightarrow\ e\qquad(d\to\infty),
$$
so at the same excursion the constant-speed curve needs asymptotically $e$ times more clock than the sharp extremal. The extremal's initial speed is nearly the constant speed: from $a=c/\lambda$, $c=2\sqrt{r_+r_-}$, $r_+=\lambda_0/\alpha$, $r_-=\lambda_0/\beta$, and (6.3), exactly
$$
\frac{a(0)\Lambda}{D_{\max}}=\frac{\Lambda}{\alpha(\Lambda+\ln(1+\beta))}\in\Bigl[\frac\Lambda{\Lambda+\beta},\frac1\alpha\Bigr],
$$
which tends to $1$ because $\beta\to0$ and $\alpha\to1$. That $a\Lambda/D_{\max}\to1$ uniformly on $[0,\Lambda-\delta]$ for every $\delta>0$, so that the whole saving sits in a layer of width of order $\beta$ at the cut, is computed only (`code/needle_limit.py`, part E, at $\varepsilon=10^{-3}$), not proved. The exact identity of the ratio above (to $10^{-40}$) is checked in part I.

**Remark (physical reading; follows from Proposition 5).** The conformal 2-metric is unimodular, so moving a hyperbolic distance $d$ from the cap's cross-section changes its shape, relative to the cap's shape, by an ellipse of axis ratio $e^{-d}$ (when the cap cross-section is round, the new cross-section is itself an ellipse of axis ratio $e^{-d}$; for $\bar q=\mathrm{diag}(e^{z},e^{-z})$ the hyperbolic metric is $dz^2$). Proposition 5 gives $D_{\max}(\tau,\varepsilon)=2\sqrt{\Lambda\ln\tau}\,(1+o(1))$, so, relative to the cap's shape, a cross-section reachable within normalised affine length $\tau\rho_S$ is at most as thin as $\exp\bigl(-2\sqrt{\Lambda\ln\tau}\bigr)$ to leading order in the exponent (the excursion is below $D_{\max}$, so this bounds the thinning from one side only). By Corollary 6 each further factor of thinning costs a clock that grows like the exponential of a square, $\exp(d^2/(4\ln(1/\varepsilon)))$. The asymptotic regime begins when $\ln\tau$ is large against $\Lambda$ (in Corollary 6, $d\ge d_0$, and $d_0^2>\Psi(T_0)>4\Lambda(3+\Lambda)$).

**Lemma 7 (the ratio limit; proved, with one computed check).** Let $\hat\Phi$ be the least concave majorant of $\Phi=D_{\max}(\cdot,\varepsilon)^2$ on $[1-\varepsilon,\infty)$ (Section 6.1). Then $\Psi(\ln\tau)<\hat\Phi(\tau)\le\Psi(\ln\tau)+C$ for $\tau\ge\tau_0$, with a constant $C=C(\varepsilon)$. Hence $\hat\Phi(\tau)/(4\Lambda\ln\tau)\to1$ as $\tau\to\infty$, and the ratio of the bound (D.52b) to the sharp patch bound of Proposition 4 (sharp where $\hat\Phi=\Phi$, and asymptotically sharp in ratio) satisfies
$$
\frac{8e(1-\varepsilon)(A_P/\varepsilon)\bigl[1+\ln(A^*/A_P)\bigr]}{2A_P\,\hat\Phi\bigl((1-\varepsilon)A^*/A_P\bigr)}\ \longrightarrow\ \frac{e\,(1-\varepsilon)}{\varepsilon\ln(1/\varepsilon)}\qquad(A^*/A_P\to\infty).
$$

*Proof.* As a function of $\tau>1$, $\Psi(\ln\tau)$ is increasing and concave: with $T=\ln\tau$, $\frac{d}{d\tau}\Psi=4\Lambda(1+1/T)/\tau>0$, and $\frac{d}{d\tau}\bigl[(1+1/T)/\tau\bigr]=-\bigl(1/T^2+1+1/T\bigr)/\tau^2<0$. Let $\tilde\Psi(\tau)=\Psi(\ln\tau)$ for $\tau\ge\tau_0$ and, for $\tau<\tau_0$, the tangent line $L$ of $\Psi(\ln\tau)$ at $\tau_0$. Then $\tilde\Psi$ is concave on $[1-\varepsilon,\infty)$ (a concave function continued by its tangent line, with equal slopes at the joint) and increasing. By Proposition 5, $\Phi\le\Psi(\ln\tau)+\psi_+(\ln\tau)$ for $\tau\ge\tau_0$, and $\psi_+$ is continuous on $[T_0,\infty)$ with $\psi_+\to0$, so $C_1=\sup_{T\ge T_0}\psi_+(T)<\infty$. For $\tau<\tau_0$, $\Phi(\tau)\le\Phi(\tau_0)$ since $\Phi$ is increasing, and $L(\tau)\ge L(1-\varepsilon)$ since $L$ is increasing, so with $C=\max\bigl(C_1,\ \Phi(\tau_0)-L(1-\varepsilon)\bigr)$ we get $\Phi\le\tilde\Psi+C$ on $[1-\varepsilon,\infty)$. The function $\tilde\Psi+C$ is concave, hence $\Phi\le\hat\Phi\le\tilde\Psi+C$ by minimality of $\hat\Phi$. Also $\hat\Phi\ge\Phi>\Psi(\ln\tau)$ for $\tau\ge\tau_0$ by Proposition 5. So $\Psi(\ln\tau)<\hat\Phi(\tau)\le\Psi(\ln\tau)+C$ for $\tau\ge\tau_0$, and $\Psi(\ln\tau)=4\Lambda\ln\tau\,(1+O(\ln\ln\tau/\ln\tau))$ gives $\hat\Phi\sim4\Lambda\ln\tau$.

For the limit put $\zeta=(1-\varepsilon)A^*/A_P\to\infty$, so $1+\ln(A^*/A_P)=\ln \zeta+1-\ln(1-\varepsilon)\sim\ln \zeta$. The displayed ratio equals $4e(1-\varepsilon)\bigl(1+\ln(A^*/A_P)\bigr)/(\varepsilon\,\hat\Phi(\zeta))\sim4e(1-\varepsilon)\ln \zeta/(\varepsilon\cdot4\Lambda\ln \zeta)=e(1-\varepsilon)/(\varepsilon\Lambda)$. $\square$

*Computed check* (`code/needle_limit.py`, part J). With $\Phi$ in place of $\hat\Phi$ (asymptotically equal by the lemma: $\hat\Phi/\Phi$ tends to $1$), the ratio at $\ln \zeta=10^2,10^4,10^6,10^9$ is $382.77,392.83,393.113,393.118$ at $\varepsilon=10^{-3}$, against the limit $393.118$ (relative error $2\cdot10^{-8}$ at $10^9$); for $\varepsilon=0.1$ and $0.01$ the limits are $10.625$ and $58.436$ (finite-range values $9$ and $54$ in Section 6.1). The script also checks the majorant $\tilde\Psi+C$ of $\Phi$ on a grid at $\varepsilon=10^{-3}$ ($C=40.25$).

**Remark (not claimed: $R>0$ for all $\tau\ge e^2$).** The proof of Proposition 5 uses $\tau\ge\tau_0$ for two things only: $g>0$ (through (6.6)) and $\beta<\Lambda$ (Terms 3 and 4, which need only $\ell_\beta\le\Lambda$). If $g(\beta)>0$ were proved for every $\beta>0$, then by (6.4) (valid for $T>1$, and $\beta<\Lambda/(T-1)\le\Lambda$ for $T\ge2$) all four terms of (6.5) would be nonnegative with a positive first term, so $R>0$ would follow for every $\tau\ge e^2$, independently of $\varepsilon$. We do not prove that $g>0$. A numerical scan (over $\Lambda\in[10^{-3},70]$, $\beta\in[10^{-4},10^4]$; not part of the archived scripts) finds $g>0$ over the ranges tried, but until $g>0$ is proved, the statement $R>0$ for $\tau<\tau_0$ stays computed, as labelled above.

**Prior work.** Searched for an asymptotic of the maximal conformal (shear) excursion along an expanding null generator, and for sharp large-affine-length bounds on the shear integral or the hyperbolic-plane excursion of null congruences. We searched arXiv and Crossref on 26 November 2026 for these terms. Result: none of the returned works states a sharp inequality between affine length and hyperbolic excursion, or a large-clock asymptotic of it. The nearest hits (read status given for each): [Wie25] (quantum geometry of the light cone, $SU(1,1)$ current algebra of the shear; Sections 2.2 and 4 read, the remainder unread; a different quantity); [Aga23] (kinematics of congruences in metric-affine geometry, generalised Raychaudhuri and Sachs equations; abstract read, full text not consulted; no bounds of this kind); [Pes18] (effective null Raychaudhuri equation with discreteness; abstract read, full text not consulted); [Her20] (asymptotic shear and conformal geometry of null infinity; title only, abstract not read). Chandrasekaran, arXiv:2611.34924, Appendix D, is the only antecedent these searches and the reading for Section 7 found, with a bound that is not sharp. Read status: [Wie25] Sections 2.2 and 4; every other source abstract only or title only; none in full. In the affine parameter, (2.1) is the equation $y''+qy=0$ with $q=\tfrac14|\gamma_u|_g^2\ge0$, and $\ell=2\int\sqrt q\,du$. Integrals of $\sqrt q$ are classical in the comparison and oscillation theory of this equation [Har64] (full text not consulted).

## The clock does not bound the shear energy of Appendix D.3 {#sec.gap}

In [Cha26, D.3] the one-loop argument bounds $\log d(s)$ after (D.46c) by a quantity $Q^*$, and the sentence following (D.46c) states $Q^*\lesssim_\varepsilon1+[\ell(D)/\rho_S-(1-\varepsilon)]^{1/3}$ for the expanding cone in flat spacetime. Here $\ell(D)$ is the clock cap of [Cha26], not the hyperbolic length $\ell$ of this paper. As we read it, $Q[h]$ of (D.40) contains the term $\tfrac18\int v^2|\partial_vh|^2dv$. The normalisation of $h$ in (D.40) against $\gamma$ is not fixed by the source and only changes constants. We observe that the clock alone does not control this term.

*What the clock controls.* Since $e^{\Xi}-1\ge\Xi$ and $\int_\varepsilon^1\Xi\,dv=\tfrac14\int_\varepsilon^1s(1-s)|\gamma_s|^2ds$ (swap the order of integration), the clock excess satisfies
$$
\tau-(1-\varepsilon)\ \ge\ \tfrac14\int_\varepsilon^1s(1-s)\,|\partial_s\gamma|_g^2\,ds ,
$$
a shear energy with weight $s(1-s)$, which degenerates at the cut $s=1$ (proved). With Theorem 1 these are the two controls of the shear by the clock that we use: the hyperbolic length and the $(1-s)$-weighted energy.

*The family.* Fix $K>0$ and put $\eta=e^{-K/4}/K$. Let $|\gamma_v|_g^2=K/\eta$ on $[1-\eta,1]$ and $0$ elsewhere (take $\rho_S=1$). Then $\Xi\le K/4+o(1)$, $\int(e^\Xi-1)dv\approx(4\eta/K)e^{K/4}=4/K^2$, so the clock excess is $4/K^2\,(1+o(1))$, while $\tfrac18\int v^2|\gamma_v|^2dv\approx K/8$ and the hyperbolic length is $\sqrt{K\eta}=e^{-K/8}$. Exact quadrature (computed) gives clock excess $0.049,\,0.028,\,0.0025,\,4\times10^{-4},\,10^{-4}$ at $K=1,10,40,100,200$, with $\tfrac18\int v^2|\gamma_v|^2=0.053,\,1.24,\,5.0,\,12.5,\,25.0$. So the clock excess tends to zero while the shear term grows without bound. This is the phenomenon of Section 3: a bounded clock does not bound $\Xi(1)$.

*What this does and does not say.* This is a gap in a sentence of a one-loop consistency check. It is not a counterexample to the finiteness argument of [Cha26, Section 5.2] (disputed in [Mog26]), which, as we read it, uses only the zero-shear area bound (5.21d) and not (D.51) to (D.54). A comment on [Cha26] by Mogni [Mog26, Sections 5 and 6, Appendix C] uses the same degeneration of the quadratic clock weight $v(1-v)$ at the cut against the weight $v^2$, for a different purpose (the rank of a vacuum-subtracted quadratic clock), and argues on separate grounds that Section 5.2 of [Cha26] does not establish finite dimensionality; we take no position on that, and the observation here does not depend on it. Nor do we claim that the sentence fails: the bound on $\log d(s)$ can still hold through the separately fixed incoming-expansion datum at the cap, which (D.38) names, and not through $\ell(D)$. At fixed radial resolution the family is excluded (the ratio of the shear term to the clock excess stays bounded by a constant times the number of radial modes), which matches the regulator of [Cha26]. We have not checked how the incoming-expansion datum enters the whole argument, and we may have misread the role of (D.46c). One more caveat: (D.40) is a second-order expression in a small perturbation. The family has small amplitude $e^{-K/8}$ (the hyperbolic length above), but its shear term $K/8$ and its clock exponent $\Xi\approx K/4$ are large, so we do not show that it lies inside the regime where (D.40) applies.

## Higher dimensions {#sec.dim}

In spacetime dimension $n+2$ let $r=(\det q)^{1/(2n)}$ (for $n=2$ this is $\rho$). With $\theta=n\,r'/r$ the Raychaudhuri equation $\theta'=-\theta^2/n-\sigma_{AB}\sigma^{AB}$ becomes $r''=-(\sigma_{AB}\sigma^{AB}/n)\,r$. On $SL(n,\mathbb R)/SO(n)$ with the metric $g=\tfrac12\mathrm{tr}(\bar q^{-1}d\bar q)^2$ one has $\sigma_{AB}\sigma^{AB}=\tfrac12|\gamma_u|_g^2$ exactly as for $n=2$, so $r''=-(|\gamma_u|_g^2/2n)\,r$ and the clock identity holds with $X'=a^2/(2n)$. The clock depends on the curve only through its speed $a$. With $a=(n/2)^{1/2}\tilde a$ the problem is the case $n=2$ in the variable $\tilde a$, so (proved)
$$
\ell\ \le\ (n/2)^{1/2}\,D_{\max}(\tau,\varepsilon),\qquad \varepsilon=\text{ratio of }r\text{ at the cap and cut}.
$$
The excursion is bounded by $\ell$ because $SL(n,\mathbb R)/SO(n)$ is a complete simply connected manifold of nonpositive curvature. The bound is sharp: run the extremal speed of Theorem 1, rescaled, along a unit-speed geodesic, which minimises distance in nonpositive curvature. Higher rank is invisible because only arc length enters. The whole-cut inequality and the patch bound follow the same lines with the factor $n/2$ and with the exponents of the area changed; we do not write them out.

## Matter {#sec.matter}

With a stress tensor, $r''=-\tfrac1n(\sigma_{AB}\sigma^{AB}+8\pi G\,T_{uu})\,r$. In the area parameter $v$ the clock exponent splits as $\Xi=\Xi_\gamma+\Xi_m$, with $\Xi_m(v)=\tfrac{8\pi G}{n}\int_\varepsilon^v sT_{ss}\,ds$ (units of $r_S$, $T_{ss}=T(\partial_s,\partial_s)$). Under the null energy condition $\Xi_m\ge0$ and is nondecreasing. Then $e^{\Xi_\gamma+\Xi_m}\ge e^{\Xi_\gamma}(1+\Xi_m)\ge e^{\Xi_\gamma}+\Xi_m$, and integrating (proved)
$$
\tau\ \ge\ F_\varepsilon(\ell)+W,\qquad W=\int_\varepsilon^1\Xi_m\,dv=\int_\varepsilon^1(1-v)\,d\Xi_m(v),
$$
so $\ell\le D_{\max}(\tau-W,\varepsilon)$: the conformal excursion and the $(1-v)$-weighted null energy share one clock budget. The bound is sharp in each variable separately: $W=0$ is Theorem 1, and for $\ell=0$ it is exact to first order in the matter. It is not jointly sharp, since the step $e^{\Xi_\gamma}\ge1$ is loose at large $\ell$; the joint optimum is not solved here. Matter near the cut costs no clock, by the weight $1-v$, the same degeneracy as for $\Xi(1)$.

We do not treat the full quantum problem. A bound of the form $\hat\tau-F_\varepsilon(\hat\ell)\ge-C\hbar$ for all states would need control of the ordering of $e^{\hat\Xi}$ against $\hat\rho_S$, and the extremal has $\Xi(1)=\infty$. In a one-mode quantization of a single generator [Per26b], the expectation-value form of the bound holds in the Weyl ordering, while the full operator inequality fails for one canonical pair: the vacuum is a counterexample, and the Fock-truncated inequality holds at small cutoff but fails at large cutoff. For two or more pairs it is not decided there.

# Checks and related work {#sec.checks}

Seven scripts in `code/` reproduce Section 2, Theorem 1 (quadratures to $10^{-15}$), convexity of $F_\varepsilon$, Table 1, Proposition 2, the computed statements of Section 6 (including the checks of Proposition 5 and Corollary 6 in `needle_limit.py`) and Figure 1 (`code/REPRODUCE.md`). The sharpness statements (Theorems 1 and 3, Proposition 4) are over characteristic data with a free conformal curve per generator, smooth at the cone; we do not address existence of the vacuum development up to the cut, and the extremal has $\Xi(1)=\infty$ (stated above). An operator analogue of Theorem 3 is open; [Per26b] decides the per-generator operator inequality only for one canonical pair, where it fails.

Christodoulou [Chr08], Klainerman and Rodnianski [KR09] and An and Luk [AL14] use $\int|\hat\chi|^2$ against the expansion to prove trapped-surface formation from small conformal data; they state no inequality between affine length and hyperbolic excursion (our extremal with zero expansion at the cut is the threshold case). Wieland [Wie24, Wie25] bounds shear through the $SU(1,1)$ structure, a different quantity; [CFL23] uses the Beltrami parametrisation. Characteristic initial value problems for the Einstein equations are treated in [Rend90, Luk12, CCM11]. The trapped-surface results of [KLR14] extend [Chr08]. The nonlinear memory effect is that of [Chr91]. We found no statement of Theorems 1 or 3 beyond [Cha26, Appendix D].

**Formal verification.** The core inequality of Theorem 1 (the pointwise bound, its integrated form $\ell(G)\le D_{\max}$ and its strict form for $G(0)>0$; in the Lean files `core_lemma`, `core_strong` and `core_strict`) is formally verified in Lean 4 with Mathlib, using only the standard axioms (`propext`, `Classical.choice`, `Quot.sound`). The files are in the directory `lean/` of the paper's code and data archive. The existence of $(\alpha,\beta)$ and the sharpness rest on the written proof; the reduction from the null cone to the one-dimensional problem and the numerics are not formalised. Files in `lean/wip/` are drafts, not built, and not part of the verified claim.

# Concluding remarks {#sec.concluding}

Geometric input enters this work through the Raychaudhuri reduction inherited from the preprint [Cha26]; once reduced, the core result is a one-dimensional optimal-control problem solved by the convex reparameterization $G(\lambda)=e^{-t-X}$ and explicit asymptotic analysis with two-sided remainders. The Appendix D.3 observation addresses a remark in [Cha26] that does not enter its finiteness argument, the extension to dimension $n+2$ is a rescaling of the two-dimensional speed, and the extension to matter under the null energy condition is not jointly sharp. Within `lean/`, Lean 4 and Mathlib certify the core pointwise and integrated inequality (`core_lemma`, `core_strong`, `core_strict`), while existence of the extremal parameters $(\alpha,\beta)$, sharpness, the null-cone reduction, and the large-clock asymptotics rest on the written proof.

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/null-cone-affine-length (DOI: 10.5281/zenodo.24572220). `code/REPRODUCE.md` explains how to reproduce each result.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Jason Glowney, whose geometric treatment of light, the light cone and hyperbolic curvature in *Arithmoí*, Book 1 [Glo23], led us to the hyperbolic-plane view of null data on which this paper is built.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic; models Claude Opus 5.5, Claude Sonnet 5.5 and Claude Fable 5.2) was used in November and December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

An asterisk marks a source not read in full; statements about it rest on abstracts or the passages named (CFL23 Section 4.2 and Wie25 Sections 2.2 and 4 were read). Records were checked on the arXiv abstract page or the DOI page; "full text not consulted" marks a source whose text we did not read.

[Aga23] A. Agashe, *Kinematics in Metric-Affine Geometry*, [arXiv:2303.08960](https://arxiv.org/abs/2303.08960).*

[AL14] X. An and J. Luk, *Trapped surfaces in vacuum arising dynamically from mild incoming radiation*, [arXiv:1409.6270](https://arxiv.org/abs/1409.6270).*

[BT87] V. B. Braginsky and K. S. Thorne, *Gravitational-wave bursts with memory and experimental prospects*, Nature 327 (1987) 123-125.*

[CCM11] Y. Choquet-Bruhat, P. T. Chruściel and J. M. Martín-García, *The Cauchy problem on a characteristic cone for the Einstein equations in arbitrary dimensions*, Ann. Henri Poincaré 12 (2011) 419-482, [arXiv:1006.4467](https://arxiv.org/abs/1006.4467), https://doi.org/10.1007/s00023-011-0076-5 (full text not consulted).*

[CFL23] L. Ciambelli, L. Freidel and R. G. Leigh, *Null Raychaudhuri: canonical structure and the dressing time*, [arXiv:2309.03932](https://arxiv.org/abs/2309.03932).*

[Cha26] V. Chandrasekaran, *An algebraic quantization of gravity from the null cone*, [arXiv:2611.34924v1](https://arxiv.org/abs/2611.34924v1) (preprint v1; Sections 3 to 5 and Appendices C and D read; equation numbers are those of v1).

[Chr08] D. Christodoulou, *The formation of black holes in general relativity*, [arXiv:0805.3880](https://arxiv.org/abs/0805.3880).*

[Chr91] D. Christodoulou, *Nonlinear nature of gravitation and gravitational-wave experiments*, Phys. Rev. Lett. 67 (1991) 1486-1489.*



[Glo23] J. Glowney, *Arithmoí: A Study of Mathematical Cohesiveness in Physics and Metaphysics*, Book 1 (Volume I, Part 1), First Edition, Athene Noctua, 2023; Sections 1.3.1 (Curvature and Light), 1.3.6 (Hyperbolic Curvature), 1.4.2 and 1.4.4.

[Har64] P. Hartman, *Ordinary Differential Equations*, Wiley, 1964; 2nd ed., Birkhäuser, 1982 (SIAM Classics reprint, 2002) (full text not consulted).*

[Her20] Y. Herfray, *Asymptotic shear and the intrinsic conformal geometry of null-infinity*, J. Math. Phys. 61 (2020) 072502, https://doi.org/10.1063/5.0003616 (title only; abstract not read).*

[KLR14] S. Klainerman, J. Luk and I. Rodnianski, *A fully anisotropic mechanism for formation of trapped surfaces in vacuum*, Invent. Math. 198 (2014) 1-26, [arXiv:1302.5951](https://arxiv.org/abs/1302.5951), https://doi.org/10.1007/s00222-013-0496-6 (full text not consulted).*

[KR09] S. Klainerman and I. Rodnianski, *On the formation of trapped surfaces*, [arXiv:0912.5097](https://arxiv.org/abs/0912.5097).*

[Luk12] J. Luk, *On the local existence for the characteristic initial value problem in general relativity*, Int. Math. Res. Not. IMRN 2012, 4625-4678, [arXiv:1107.0898](https://arxiv.org/abs/1107.0898), https://doi.org/10.1093/imrn/rnr201 (full text not consulted).*

[Mog26] C. J. Mogni, *Comment on "An algebraic quantization of gravity from the null cone"*, [arXiv:2611.40520](https://arxiv.org/abs/2611.40520) (v1, 30 Nov 2026; read in full text).

[Per26b] M. Perreault, *A one-mode quantization of the clock bound on a null cone, and its sensitivity to operator ordering*, 2026 (preprint), https://doi.org/10.5281/zenodo.24575468.

[Pes18] A. Pesci, *Effective Null Raychaudhuri Equation*, Particles 1 (2018) 230-237, https://doi.org/10.3390/particles1010017.*

[Rei07, Rei12] M. P. Reisenberger, *The Poisson bracket on free null initial data for gravity*, [arXiv:0712.2541](https://arxiv.org/abs/0712.2541); *The symplectic 2-form for gravity in terms of free null initial data*, [arXiv:1211.3880](https://arxiv.org/abs/1211.3880).*

[Rend90] A. D. Rendall, *Reduction of the characteristic initial value problem to the Cauchy problem and its applications to the Einstein equations*, Proc. R. Soc. Lond. A 427 (1990) 221-239, https://doi.org/10.1098/rspa.1990.0009 (full text not consulted).*

[Sachs62] R. K. Sachs, *On the characteristic initial value problem in gravitational theory*, J. Math. Phys. 3 (1962) 908-914.*

[Wie24, Wie25] W. Wieland, *Quantum geometry of the null cone*, [arXiv:2401.17491](https://arxiv.org/abs/2401.17491); *Quantum geometry of the light cone: Fock representation and spectrum of radiated power*, [arXiv:2504.10802](https://arxiv.org/abs/2504.10802).*


# Version history {#sec.history .unnumbered}

**Version 1.2 (20 December 2026).** Adds a Concluding remarks section and tightens the abstract to clarify the one-dimensional convex variational reduction, the ancillary status of the Appendix D.3 remark in [Cha26], the rescaling and non-jointly-sharp scope of the higher-dimensional and matter extensions, and the Lean 4 trust boundary. Adds the canonical Page-1 author ORCID line and italicized Version 1.2 / DOI and license line, removes introductory roadmap telegraphing, replaces `\operatorname` with `\mathrm` for MathJax compatibility, adds a Pandoc caption for Table 1, standardizes the Use of AI line, normalizes DOI links in References, and rebuilds the PDF. No theorem, constant or bound changes.

**Version 1.1.4 (5 December 2026).** One statement of version 1.1.3 is corrected: the abstract called the normalised affine length $\tau\rho_S$ the clock; in this paper the clock is $\tau$, as defined in Section 2, and the abstract now says so. No result or number changes. Also: internal labels in the source files were replaced by neutral ones, and the Use of AI statement now names both months and all tools.

**Version 1.1.3 (2 December 2026).** Five statements of version 1.1.2 are corrected. (1) The introduction said that a generator whose conformal metric moves farther than $D_{\max}$ focuses before affine length $\tau\rho_S$; this does not follow, since Theorem 1 fixes the area ratio, and the sentence now states what Theorem 1 gives. (2) Section 6.3 said that the clock controls nothing beyond two quantities; this was not proved, and the sentence is narrowed. (3) Section 6.3 said that its family lies inside the second-order regime of the source; this was not shown, and the sentence is narrowed. (4) The introduction said that the ratio of (D.52b) to the sharp patch bound reaches its limit as the cap is removed; the limit, as Section 6.2 proves it, is as $A^*/A_P\to\infty$ at fixed $\varepsilon$. (5) The prior-work note called the large-clock law and the needle limit new; it now states what was searched and when, and the introduction says they are new relative to [Cha26]. No result changes. Also: the abstract now says that the constant is not attained, that its extremal is not admissible, and that the constant depends on the cap, and Section 5 proves the last point from Section 6.1. The remark that no operator analogue is known is updated to the one-mode result. The source's equation numbers are tied to its version 1. Section 5.2 of the source, called a finiteness proof in version 1.1.2, is now called a finiteness argument, since a later comment [Mog26] disputes it. A referee round on Section 6.2 and these changes led to wording fixes (notation, a consistent term for the relative error, the read status of the prior-work sources).

**Version 1.1.2 (27 November 2026).** The author's affiliation is added to the citation metadata, next to the ORCID. No other change.

**Version 1.1.1 (27 November 2026).** The version DOI of version 1.1.0 is added to the README, the citation file and the paper. No change to the results.

**Version 1.1.0 (27 November 2026).** New Section 6.2 (Proposition 5, Corollary 6, Lemma 7): the large-clock law with explicit two-sided bounds, and the needle limit. No other change to the results.

**Version 1.0.1 (26 November 2026).** The concept DOI is added. No other change.

**Version 1.0 (26 November 2026).** First release: the sharp closed-form bound of the conformal excursion by affine length, and its whole-cut form.
