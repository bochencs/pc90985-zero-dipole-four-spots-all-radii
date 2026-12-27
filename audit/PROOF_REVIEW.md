# PC-90985 independent verification

I read the statement in #8851 and Yohtaro Soga's Issue #9614, in particular §§1 and 5. I verified [HIGH](../HIGH.md) and [PROOF](../PROOF.md) against those inputs. I used [LOW](../LOW.md) (L1) as a lemma. Another reviewer handles the low-degree certificate. The previous result in #9614 covers \(R\ge2\). The new argument includes \(1<R<2\) without any lower cutoff on \(R-1\).

## Reweighting

Under fixed \(p\), the expectation of \(s+D\) is \(1-\alpha+M+\alpha-M=1\). The expectation of \(v-\mu\) is zero. The analogous \(B\) identity holds by symmetry. The concavity argument applies to arbitrary real \(A,B\), including negative values. The square loses nothing at this step because the sign is determined by the unsigned two axes, including the case of two negative projections where the difference is zero.

The transverse projection estimate has slack
\[
 (1+M-\beta)^2-(1+M-2\beta)=M+(M-\beta)^2.
\]
The prefactor \(1+M-\beta\) is positive with expectation one. This proves the two negative-part inequalities, with equality at the square. At the square the nonnegative overlap is \(Q_0\), and the negative pieces have disjoint supports. Its net overlap is thus \(Q_0-2Z=2I_0\). Directly, the square minimum equals half the minimum of the two unsigned powers, with four equal sign sectors. The large-mean estimate uses \(I''/I'=[n/2+(1-n/2)c]/(1-c^2)>0\) and \(I_0\le a/n\).

## Wedge estimates

The projection of \(m\) onto the pair plane in the orthogonal basis \(p+q,p-q\) gives the conditional mean in §3. In the integrated candidate the \(D\) terms cancel but the \(\mu\) term retains
\[
  \frac{H}{2(1+c)}((1+c)I+S).
\]
The cross projection integral is \(cI+S\). This proves (3), with the angular normalization supplying a factor \(1/2\) on each half.

On \(0<u\le v\) and \(\mu\le\lambda u\), the extra term after extracting the \(s-D\) and \(2D\) terms is at least
\((k^{n-1}-1)/(n-1)-(k-1)\ge0\).
For either half the loss from replacing the trial expression by the minimum of positive parts is bounded by the positive part of the signed difference. Thus only one half contributes to this error for any nonzero \(D\). Integrating its triangular majorant with the angular Jacobian gives exactly
\[
  \frac{|D|^2\ell^{n+2}}{n(s-|D|)\sin\theta}
   =\frac{D^2 S}{2(1-c)(s-|D|)} .
\]
The crude constant-height majorant gives \(|D|I\). For the omitted event one uses both halves, each with projection density \(1/2\), without any independence assumption on \(\mu\). At \(n=10\), the prefactor after division by \(aM\) is at most \(0.094692\), with ratio strictly below one every two steps. The estimate also holds at \(M=0\) by direct evaluation. It suffices to pass to the endpoints \(c=\pm1\) in (2), whose two sides are continuous.

## Tangent bound

I obtained (5) directly and checked the intervals separately. On the negative interval
\((1+c)(1-.6c)\le 1-c^2\le\sqrt{1-c^2}\).
Also \(2+6c+4c^2+c^3>0\) for \(-.3\le c\le0\). These prove the derivative upper bound there. On the first positive interval the coefficient of \(d\) exceeds \(1/2\) even at \(z=.388\). Keeping \(1-1.3z\) on its linear part gives the stated positive quadratic form. On the other two intervals (1) controls the two losses simultaneously. The squared constants are bounded by \(.75+1.5(.96)^2<1.47^2\) and \(1.25^2+1.15^2<1.70^2\). I ran [scripts/constants.py](../scripts/constants.py) with exact rational arithmetic. The endpoint lower bounds in the last line of §4 are \(4503631/120000000\) and \(465631/7500000\). Both exceed \(0.03\). Averaging (2) uses exactly \(E c=M\) and \(E H=2M\).

## Full kernel and equality

The multiplier identity follows by inserting \(\nu=j+1/2\). The positive roots in the spectral product have quadratic rates and finite reciprocal sum. At each fixed derivative order, polynomial growth of the differentiated Legendre polynomial and exponential decay of its averaged multiplier give absolute summability. For the general smooth class, the integral Taylor remainders for \(K,K',K''\) give convergence at every interior argument. At the two endpoints the sums are absolutely convergent by monotone limits from the positive side.

Retaining the quadratic term in \(L\) ensures strict convexity on the full interval \([-1,1]\). Analyticity on \((-1,1)\) excludes any negative-side interval on which \(K''\) vanishes. Formula (L1) cancels after integration of its correction with fixed \(c\), and the nonzero quadratic weight forces its strictness when the geometric defect is nonzero. At square equality each output has a common sign across all summands. Uniform absolute convergence justifies the infinite addition.

The linear-objective reduction preserves an arbitrary additional continuous test when discretizing. The subsequent decompositions need only preserve its average. At equality all finite endpoints maximize the same sign objective. Opposite points on distinct perpendicular diameters give incompatible residual signs on an open set. Thus each endpoint is a single square. Its two nodal great circles are recovered from the sign almost everywhere and determine its axes and polarity. This proves equality for arbitrary signed measures without a discreteness assumption.
