# Independent check of the four low powers

I reviewed [LOW.md](../LOW.md) and [low.py](../scripts/low.py). The four corrections and the strict margin in (L1) passed an independent calculation. The test [low_projection.py](../scripts/low_projection.py) uses Python integers and SymPy. It has no source dependency on low.py.

## 1. Compute directly from the secant

Take the coordinates of LOW §1 and let \(a=\cos\beta\). Write \(C=\cos\theta\), \(S=\sin\theta\), \(H=bS\), \(T=aC+vS\), \(D=s C\). The three in-plane projections are \(H\pm D,T\). Their signed residual for the power \(2r\) is
\[
 R_r=T^{2r}-\sum_{k=0}^{2r}{2r\choose k}H^{2r-k}(D^2)^{\lfloor k/2\rfloor}(T-H)^{k\bmod 2}.
\]
This follows by averaging the two endpoint values and adding the slope times \(T-H\). It also gives the tangent convention at \(D=0\). In the original three-dimensional arguments the common shift is \(du\), the common scale \(\sqrt{w(1-u^2)}\). The secant commutes with this change of arguments. Averaging the signed residual over \(u\) eliminates the odd powers. The \(2r\)-term for \(H_j\) acquires the coefficient
\[
 (2j+1){2j\choose 2r}w^r(1-w)^{j-r}
       \sum_{k=0}^r\frac{(-1)^k{r\choose k}}{2(j-r+k)+1}.
\]
The residual sign is common to every term by convexity, since
\[
 (T-H)^2-D^2=(v-b)\big(\sin(2\theta-\beta)-b\big).
\]
Each of the three unit points is distinct, so \(w>0\) and the in-plane sign may always be chosen with \(v>b\). The polynomial checks below can use both signs of \(a\) because only \(a^2\) survives.

Put \(z=e^{2i\theta}\). Replacing \(C,S\) by \((z+1)/2,(z-1)/(2i)\) gives the polynomial \(z^r R_r\). Writing \(c_\ell\) for its degree-\((r+\ell)\) coefficient, the angular integral with weight \((\pi/2)\operatorname{sgn}(\sin(2\theta-\beta)-b)\) equals
\[
 -c_0\arcsin b+
 2\operatorname{Re}\sum_{\ell=1}^r
 c_\ell(-v+ia)^\ell\frac{\operatorname{Im}(b+is)^\ell}{\ell}.
\]
Here the imaginary part is taken after exponentiation. This is the direct integral over the arc of half-width \(\arccos b\), centered at \(\beta+\pi/2\) in \(2\theta\). The nonconstant contribution carries a factor \(s\). After removing it, the script checks that the only powers of \(s,a\) are even, then substitutes \(s^2=1-b^2,\ a^2=1-v^2\).

After the \(r\)-sum write the result as \(sP-C_0\arcsin b\). The script checks that \(C_0/b\) is polynomial. Thus the result is \(s(P+C_0/b)-G C_0/b\), with \(G=s+b\arcsin b\). In a separate symbolic comparison the nonconstant and constant factors agreed exactly with the Chebyshev expressions from LOW §2 for \(r=1,\ldots,4\), giving eight zero polynomial differences. At the square the direct values were \(2,8/3,44/15,64/21\).

## 2. A second exact calculation

The Taylor expansion of \(s\) from degree two has strictly negative coefficients on the even powers. Since \(G'=\arcsin b\), those of \(G\) are positive. The two independent remainders bounded at \(b=1\) in LOW §3 are valid on both oriented intervals, including the endpoints by continuity. The script computes the two degree-16 Taylor polynomials directly by expansion at the origin.

To check the four slopes and the deduction of \(E/1000\), I used positive homogeneous coordinates
\[
 w=\frac{W}{1+W},\qquad b=\pm\frac{B}{1+B},\qquad v=\frac{V-1}{V+1}.
\]
For each of the three coefficient polynomials in the two remainder variables, multiply by the same positive factor \((1+W)^{12}(1+B)^{64}(1+V)^{12}\) and a common integer denominator. Expand by integer convolutions. At each monomial I checked the minimum over the four corners of the remainder square. This proves nonnegativity on \(W,B,V\ge0\), including the missing edges of the original boxes by continuity.

Running the following command completed all eight checks.

~~~sh
uv run --with sympy python3 scripts/low_projection.py
~~~

Each check had 10,985 nonnegative coefficients. Its only two zero indices were \((12,0,12)\) and \((12,1,12)\). In total the independent calculation gives 87,880 checks and no negative entries. I also reran the supplied low.py with the same counts, and verified that its tensor contraction cycles the axes in order \(w,b,v\).

## 3. Interface

For any convex residual \(L\), inversion of the output point preserves the interpolation weights and the sign of the signed residual. The secant integral therefore depends only on \(L_e\). For the remainder in PROOF §2, convexity on the positive half follows from \(2L_e''(t)-K''(-t)\ge K''(0)\), and the negative half is unchanged. Thus the four nonnegative weights \(a_{2j}/(2j+1)\) are correct. The \(z\) used in every correction is the fixed squared length of the chord center, so each correction averages to zero under the opposite law. The sole zero geometry in (L1) is a diameter with the third point perpendicular. No conceptual or arithmetic gap was found in these low-power estimates.
