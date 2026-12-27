# Zero dipole in the PFSS shell for every radius

**Claim for PC-090985.** For every \(R>1\) we have \(M_R=W_R\). The maximizing real signed finite Borel measures are precisely the alternating squares, up to rotation and polarity. All integrals use probability area on \(S^2\).

More generally the conclusion holds for every smooth function \(K\) on \([-1,1]\) whose derivatives of all orders are nonnegative, with \(K''(0)>0\).

This proof uses the heat representation in Zhang and Cui's proposal #8851 §§4–5 and Soga's corrected chord estimate method from #9614 §§1–3. The latter gives the result for \(R\ge2\). Here we use a different decomposition into a convex remainder and positive-part powers. [HIGH.md](HIGH.md) treats the powers directly for any two laws. [LOW.md](LOW.md) and [scripts/low.py](scripts/low.py) verify the four finite chord estimates needed for the remainder. These are the only three accompanying files required.

## 1. Derivative signs

Let \(h=\log R\) and write
\[
 D(\lambda)=\cosh(h\nu)+\frac{\sinh(h\nu)}{2\nu},
 \qquad \nu^2=\lambda+\tfrac14 .
\]
Then \(D(0)=e^{h/2}\) and the kernel in the question is
\[
 K(t)=\sum_{j\ge0}(2j+1)\frac{D(0)}{D(j(j+1))}P_j(t).
\]
We recall why all derivatives are positive. The entire function \(D\) has order at most \(1/2\). It is the endpoint value of \(v''=\nu^2v\), \(v(0)=1\), \(v'(0)=1/2\). At any zero,
\[
 -\nu^2\int_0^h |v|^2=\int_0^h |v'|^2+\tfrac12.
\]
Hence the zeros are \(-(a_k^2+1/4)\), where \(\tan(ha_k)=-2a_k\) has one simple root in each interval \((k+1/2)\pi<ha_k<(k+1)\pi\), \(k\ge0\). Hadamard factorization gives
\[
 \frac{D(0)}{D(\lambda)}
 =\prod_{k\ge0}\frac{a_k^2+1/4}{a_k^2+1/4+\lambda}
 = E e^{-\lambda T}\qquad(\lambda\ge0)
\]
for the sum \(T\) of independent exponential variables of rates \(a_k^2+1/4\). It is almost surely positive and finite.

Thus \(K(t)=E H_2(T,t)\) for the zonal heat kernel with probability area. For the \(d\)-sphere and \(\alpha=(d-1)/2\), its degree-\(j\) terms are
\[
 e^{-j(j+d-1)s}\frac{j+\alpha}{\alpha}C_j^\alpha(t).
\]
The Gegenbauer derivative formula gives \(\partial_t H_d(s,t)=(d+1)e^{-ds}H_{d+2}(s,t)\). Iterate at positive times and use positivity of the heat kernel on every connected sphere. All fixed derivative orders pass through the expectation, because the averaged multipliers decay exponentially in \(j\) and the Legendre derivative suprema grow at most polynomially by Markov's inequality.

## 2. The convex remainder

Write \(a_n=K^{(n)}(0)/n!\). We have \(a_n\ge0\) and
\(K(t)=\sum_{n\ge0}a_n t^n\), uniformly with two derivatives on \([-1,1]\).
For completeness, for \(0<t<1\) the Taylor remainder after degree \(N-1\) is bounded by \(t^{N-1}K(1)\). Compare its integral formula with that at 1 using \(t-s\le t(1-s)\) for \(0\le s\le t\). At \(-t\) its magnitude can only decrease, since \(K^{(N)}(-s)\le K^{(N)}(s)\). The coefficients sum to \(K(1)\) by monotone convergence. Apply the same argument to \(K'\) and \(K''\).

Define
\[
 L(t)=K(t)-2\sum_{\substack{n\ge10\\n\ {\rm even}}}a_n t_+^n .
 \tag{1}
\]
The factor two removes the high even part exactly. Thus
\[
 L_e(t)=\frac{L(t)+L(-t)}2=a_0+a_2 t^2+a_4 t^4+a_6 t^6+a_8t^8.
\]
The point of taking positive-part powers is that \(L\) is still convex. For \(t\le0\), \(L''(t)=K''(t)\ge0\). For \(t\ge0\),
\[
 L''(t)=2L_e''(t)-K''(-t)\ge 2K''(0)-K''(-t)\ge K''(0)>0.
\]
In fact \(L\) is strictly convex. The analytic function \(K''\) cannot vanish on any open subinterval of \((-1,0)\), since \(K''(0)>0\).

## 3. Apply the four chord bounds

Write \(\mu=(P-N)/2\) with probability laws \(P,N\) of the same mean. The positive and negative parts of the measure in the question provide such laws. Denote the flux with kernel \(H\) by \(F_H(P,N)\) and the square value by \(W_H\).

It suffices for the \(L\) comparison to treat laws with a total of at most five atoms. Here is the reduction from #8851 §3. For any laws, fix the sign \(\psi\) of the output for \(L\), choosing zero at zero. Take a probability measure on two labeled spheres with weights \(P/2,N/2\). Match the means of \(\epsilon,\epsilon x\) and
\[
 \epsilon\int \psi(y)L(x\cdot y)\,d\omega(y)
\]
by a finite probability using Carathéodory's theorem. Here \(\epsilon=\pm1\) is the label. The last function is continuous. We may also match any one extra continuous test function. On this finite support, if the columns \((1,\epsilon,\epsilon x)\) are dependent, decompose the weight vector along a null direction into a convex combination of its two feasible endpoints. Each endpoint has smaller support. Repeat until each resulting pair has at most five atoms. The original signed test average is the average of theirs, each bounded by its flux.

In a finite pair, shared atoms can be canceled and the surviving masses renormalized, which only increases positive flux. A zero output is strictly suboptimal since \(W_L>0\). For disjoint supports neither law can be a single atom, by strict convexity of the unit ball. One law thus has two atoms \(p,q\), and we may take it to be \(P\). Set \(c=(p+q)/2\). For \(N\)-atoms \(n\), use the notation of [LOW.md](LOW.md) §1. The affine interpolant averages to the same value under both laws. Consequently
\[
 F_L(P,N)\le \pi^{-1}E_{n\sim N}J_L(p,q,n).
\]
Convexity fixes the sign of each residual and inversion removes the odd part, so \(J_L=\sum_{j=1}^4 a_{2j}J_{H_j}/(2j+1)\), where \(H_j(t)=(2j+1)t^{2j}\). By (L1) in [LOW.md](LOW.md), the average is at most \(J_{L,*}\). Indeed the coefficient of the correction depends only on \(|c|^2\) and \(E_N c\cdot(n-c)=0\).
For the square the residuals of the two third points agree in sign, so \(J_{L,*}/\pi=W_L\).

Since \(a_2>0\), the strict gap in (L1) forces \(q=-p\) and \(n\perp p\) at equality. The residual signs must also agree almost everywhere for all atoms. By strict convexity they are the signs of \((n\cdot y)^2-(p\cdot y)^2\). For nonparallel \(n,n'\), take \(y\) proportional to \(n+\lambda p\) with \(|n\cdot n'|<\lambda<1\) to see disagreement on an open set. Therefore the other law is also antipodal. The two means agree only for uniform weights.

For arbitrary equality laws every finite component in the reduction must maximize the same signed test. Hence it is a square of output sign \(\psi\) almost everywhere. This determines the signed square uniquely. The two separating great circles are detected as the points whose every neighborhood has both signs on sets of positive area. Their two normals recover the bisecting axes, and the sign fixes the polarity. Since the additional continuous test function in the reduction is arbitrary, the original laws equal this square.

## 4. Reassemble the complete kernel

For every convex summand \(H\) in (1) the square output is
\[
 \frac12\big(H_e(e_1\cdot y)-H_e(e_2\cdot y)\big).
\]
Since the even part is nondecreasing in the absolute argument, all summands have the same weak sign at every \(y\). By the triangle inequality, §3, and [HIGH.md](HIGH.md),
\[
 \begin{aligned}
 F_K(P,N)&\le F_L(P,N)+2\sum_{\substack{n\ge10\\n\ {\rm even}}}a_n F_{t_+^n}(P,N)\\
 &\le W_L+2\sum_{\substack{n\ge10\\n\ {\rm even}}}a_n W_{t_+^n}=W_K .
 \end{aligned}
\]
Uniform convergence justifies passage to the full kernel. Equality forces equality in §3. This proves the claim.
