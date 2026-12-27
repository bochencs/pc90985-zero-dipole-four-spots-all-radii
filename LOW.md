# A strict secant inequality for the four low powers of PC-090985

The secant, angular formulas and rational envelope for square roots come from Yohtaro Soga's solution #9614, §§1–3. The four individual monomials, corrections and certificate here replace the Legendre prefixes of that work. We give the interface with the high powers in §4.

## 1. Statement

Use probability area \(d\omega\). For distinct \(p,q,n\) on the unit sphere, let \(c=(p+q)/2\). For a real \(C^1\) kernel \(H\), let \(L_y^H\) interpolate \(H\) at \(p\cdot y,q\cdot y\), using the tangent line if the arguments agree. Set
\[
 J_H(p,q,n)=\frac\pi2\int |H(n\cdot y)-L_y^H(n\cdot y)|\,d\omega(y).
\]
A star subscript denotes the value for \(q=-p,\ n\perp p\). On the plane of the three points take coordinates
\[
 p=(\sqrt w\,s,\sqrt w\,b,d),\quad q=(-\sqrt w\,s,\sqrt w\,b,d),
 \quad n=(\sqrt w\cos\beta,\sqrt w\,v,d)
\]
with \(w=1-d^2,\ s=\sqrt{1-b^2},\ v=\sin\beta>b\). Put
\[
 z=|c|^2=1-w(1-b^2),\quad c\cdot(n-c)=wb(v-b),\quad
 E=(1-w)+(1-v)+b^2.
\]
For \(H_j(t)=(2j+1)t^{2j}\) and \(1\le j\le4\),
\[
 J_{H_j,*}-J_{H_j}-C_j(z)wb(v-b)\ \ge\ E/1000.                 \tag{L1}
\]

| \(j\) | \(J_{H_j,*}\) | \(C_j(z)\) |
|---|---|---|
| 1 | \(2\) | \(2+z/2\) |
| 2 | \(8/3\) | \(6z\) |
| 3 | \(44/15\) | \(-4/5+9z/2+5z^2\) |
| 4 | \(64/21\) | \(-128/105+3z+11z^2\) |

Only \(z\) has to be common to all the third points. Their circle planes can differ.

## 2. Polynomial form

For any convex \(H\) the signed secant residual has sign \(S=\operatorname{sgn}(((n-p)\cdot y)((n-q)\cdot y))\) wherever the residual is nonzero. Affine interpolation or tangency is linear in \(H\). Thus \(J_H\) is linear on this cone and equals \(J_{H_{\rm even}}\) by inversion of \(y\).

Write \(y=(\sqrt{1-u^2}\cos\theta,\sqrt{1-u^2}\sin\theta,u)\) for uniform \(u\in[-1,1]\) and uniform independent angle. The coefficient of \(\cos(2\ell\theta)\) in the \(u\)-average of \(H_j(d u+\sqrt{w(1-u^2)}\cos\theta)\), for \(1\le\ell\le j\), is
\[
 A_{j\ell}(w)=\sum_{i=\ell}^j {j\choose i}w^i(1-w)^{j-i}
                  \frac{2{2i\choose i-\ell}}{{2i\choose i}}.          \tag{L2}
\]
Indeed the factor multiplying \(w^i(1-w)^{j-i}\cos^{2i}\theta\) before taking the Fourier coefficient is
\[
 (2j+1){2j\choose 2i}\int_0^1 u^{2j-2i}(1-u^2)^i\,du
 = {j\choose i}4^i/{2i\choose i},
\]
by integration by parts. The angle-independent term cancels in interpolation.

For the Chebyshev polynomials \(T_k,U_k\) of the first and second kinds, set
\[
\begin{split}
 H_\ell^{\rm aux}&=(v-b) U_{2\ell-1}(b)/b,\\
 B_\ell&=\frac{U_{\ell-1}(b)}{\ell}
 [(1+U_{2\ell-2}(b))T_\ell(v)-U_{2\ell-1}(b)T_{\ell-1}(v)]\\
 &\quad-2bH_\ell^{\rm aux}\sum_{k=1}^{\ell-1}U_{k-1}(b)T_k(v)/k .
\end{split}
\]
The first quotient is polynomial after cancellation. Write \(G=s+b\arcsin b\). Then
\[
 J_{H_j}=s\sum_\ell A_{j\ell}(B_\ell-H_\ell^{\rm aux})
             +G\sum_\ell A_{j\ell}H_\ell^{\rm aux}.                   \tag{L3}
\]
For clarity, \(S=\operatorname{sgn}(\sin(2\theta-\beta)-b)\) off a null set. With \(\alpha=\arcsin b\), a single frequency contributes the \((\pi/2)S\)-weighted average of
\[
 \cos(2\ell(\theta-\beta))-\cos(2\ell\alpha)\cos(2\ell\theta)
 -\frac{\sin(2\ell\alpha)}{s}\big(\cos\beta+(v-b)\tan\theta\big)\sin(2\ell\theta).
\]
The weighted averages of \(1,e^{2ik\theta}\) for \(k>0\) are respectively \(-\alpha,sU_{k-1}(b)e^{ik(\beta+\pi/2)}/k\), by integrating on the positive interval from \((\beta+\alpha)/2\) to \((\beta+\pi-\alpha)/2\) modulo \(\pi\). Expanding
\(\tan\theta\sin(2\ell\theta)=(-1)^{\ell-1}+2\sum_{k=1}^{\ell-1}(-1)^{\ell-k-1}\cos(2k\theta)-\cos(2\ell\theta)\)
and substituting gives (L3).

## 3. Exact certificate

For \(d_k={2k\choose k}/[4^k(2k-1)]\), put
\[
 s_8=1-\sum_{k=1}^8 d_k b^{2k},\qquad
 G_8=1+\sum_{k=1}^8 d_k b^{2k}/(2k-1).
\]
The binomial series and \(G'=\arcsin b\) give
\[
 s=s_8-\xi s_8(1)b^{18},\qquad
 G=G_8+\eta(11/7-G_8(1))b^{18},\qquad 0\le \xi,\eta\le1.
\]
This follows by bounding each same-sign tail by its value at 1 times \(b^{18}\), with \(\pi/2<11/7\).

Subtract the right side of (L1) from the left. The result is \(P_0+\xi P_1+\eta P_2\) with rational polynomial coefficients in \(w,b,v\). Convert these three polynomials to tensor Bernstein degrees \((12,64,12)\) on the two boxes with oriented coordinate intervals \([0,1],[0,\pm1],[-1,1]\). The index-\(i\) coefficient of \(r^k\) in degree \(m\) on the oriented interval from \(a\) to \(c\) is
\[
 \sum_{h=0}^{\min(i,k)}{k\choose h}a^{k-h}(c-a)^h {i\choose h}/{m\choose h}.
\]
The supplied file [scripts/low.py](scripts/low.py) uses this matrix multiplied by a common positive denominator, acting on exact integer arrays. At each tensor index it checks \(p_0+\min(0,p_1)+\min(0,p_2)\ge0\) for the three scaled coefficients. The Bernstein basis is nonnegative on the parameter cube, proving (L1). Run with Python 3, NumPy and SymPy using the command below.

~~~sh
python3 -B low.py
~~~

| \(j\) | maximum actual degrees | tests on each box | negative | zero |
|---|---|---:|---:|---:|
| 1 | 2, 19, 1 | 10985 | 0 | 2 |
| 2 | 2, 22, 2 | 10985 | 0 | 2 |
| 3 | 3, 25, 3 | 10985 | 0 | 2 |
| 4 | 4, 28, 4 | 10985 | 0 | 2 |

## 4. Application to the residual kernel

Use the positive heat representation of Zhang and Cui in the proposal #8851, also given in #9614. The Legendre series is analytic in a neighborhood of \([-1,1]\) for fixed \(R>1\). Repeated differentiation of the heat kernel raises the dimension by two and multiplies by a positive factor. Each interchange with the mixture is valid by the full multiplier series times a polynomial bound on the differentiated Legendre polynomials at each fixed order. In particular \(K^{(m)}(t)>0\) for every \(m\ge0\) on \([-1,1]\). For \(a_n=K^{(n)}(0)/n!\), Taylor's inequality gives \(\sum_{n=0}^N a_n\le K(1)\), so the power series is analytic on the unit disk. It agrees with \(K\) on the real open interval by analytic continuation. Taking increasing positive \(t\) to 1 in the differentiated series gives \(\sum n(n-1)a_n=K''(1)\). Hence convergence on \([-1,1]\) holds through two derivatives uniformly and absolutely.

As proposed by the high-power argument, remove the one-sided even powers
\[
 H(t)=K(t)-2\sum_{j\ge5} a_{2j}(t_+)^{2j}.
\]
For \(t\le0\) we have \(H''=K''>0\). For \(t\ge0\),
\[
 H''(t)=2\sum_{j=1}^4 (2j)(2j-1)a_{2j}t^{2j-2}-K''(-t)
      \ \ge\ 2K''(0)-K''(-t)\ \ge\ K''(0)>0.
\]
Thus (L3) applies via the even part \(H_{\rm even}=a_0+\sum_{j=1}^4 a_{2j}t^{2j}\), while the signed source itself need not be even. Summing (L1) with weights \(a_{2j}/(2j+1)\) proves the strict corrected secant inequality for \(H\).

For a chord-supported positive probability law and an opposite probability law with the same vector mean, interpolation cancels exactly after averaging. The weighted correction also cancels since the mean is on the chord and \(c\) is perpendicular to it. The resulting bound is the square value, with strictness unless each third point has \(E=0\). In the latter case \(q=-p\) and each third point is perpendicular to \(p\). Equality in the integrated triangle inequality for the strictly convex residual requires these points to lie on one diameter. Indeed two nonparallel such points have residual signs \(\operatorname{sgn}((n\cdot y)^2-(p\cdot y)^2)\) that differ on an open set, as seen using \(y\) proportional to \(n+\lambda p\) with \(|n\cdot n'|<\lambda<1\). Equal means then give the alternating square.

For every convex summand, at the alternating square the two third points have the same residual sign, independent of the kernel. Thus the square flux of the full sum is exactly the sum of the square fluxes. The triangle inequality and the high-power bounds for the removed terms complete the comparison on chord-supported competitors whenever those high-power bounds hold. The finite-support reduction and the common-sign uniqueness argument in #9614 §§1 and 5 then apply unchanged.
