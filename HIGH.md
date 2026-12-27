# A sharp two-law inequality for positive-part powers

Let \(P,N\) be probability measures on the real unit sphere in three dimensions with the same vector mean \(m\). For \(n=10,12,\ldots\) put \(K(t)=t_+^n\). Write \(d\omega\) for probability area.

**Claim.** The quantity
\[
 \frac12\int |E_P K(p\cdot y)-E_N K(q\cdot y)|\,d\omega(y)
\]
is at most its value on the uniform antipodal pairs of two perpendicular axes. No restriction on the supports is needed.

We give an elementary proof. Throughout, independent \(p,q\) have laws \(P,N\). Use the notation
\[
 u=p\cdot y,\quad v=q\cdot y,\quad \mu=m\cdot y,\quad
 c=p\cdot q,\quad M=|m|^2,\quad
 \alpha=m\cdot p,\quad\beta=m\cdot q,\quad H=\alpha+\beta,\quad D=\alpha-\beta.
\]
Then \(E c=M\), \(E H=2M\), and
\[
 \frac{H^2}{2(1+c)}+\frac{D^2}{2(1-c)}\le M. \tag{1}
\]
We work first with \(-1<c<1\). Inequalities for a fixed pair extend to coincident and opposite directions by continuity.

## 1. Angular integrals and the range of the mean

Use the following common normalization for all integrals over \(y\),
\[
 [f]=\frac{\pi}{C_n}\int f\,d\omega,\qquad C_n=\int_0^1(1-z^2)^{n/2}\,dz .
\]
For functions homogeneous of degree \(n\) in the two projections onto the span of \(p,q\), this gives half the angular integral in that plane. Write
\[
 \theta=\arccos c,\quad \ell=\cos(\theta/2),\quad a=2^{-n/2},\quad
 S(c)=\frac{\sin\theta}{n}\ell^n,\quad Q=I+S ,
\]
\[
 I(c)=[\min(u_+^n,v_+^n)]=\int_{\theta/2}^{\pi/2}\cos^n x\,dx .
\]
Indeed one half of the positive wedge has unit-radius projections
\(u=\cos x\), \(v=\cos(x-\theta)\), \(x\in[\theta/2,\pi/2]\), with \(u\le v\).
The other half interchanges the projections. Subscripts zero on functions denote evaluation at \(c=0\).

The mass of either output is fixed. We may minimize their overlap, the integral of their pointwise minimum. Its normalized square value is \(2I_0\), by splitting according to the signs of the two orthogonal projections. For general laws the overlap is at least \(E I(c)\ge I(M)\) by concavity of the minimum and convexity of \(I\). Indeed
\[
 I'=\frac{a(1+c)^{n/2}}{2\sqrt{1-c^2}}
\]
is increasing on \((-1,1)\). Also \(I_0\le a/n\), by inserting \(\tan x\ge1\) in the defining integral. If \(M\ge 3/(2n)\), then
\[
 I(M)-I_0\ge \frac a2\int_0^{3/(2n)}(1+nc/2)\,dc
 =\frac{33a}{32n}>I_0 .
\]
Henceforth assume \(0\le M\le3/(2n)\le 3/20\).

## 2. Reweight the pair before taking the absolute value

Put \(s=1-c+M\) and define
\[
 A=u_+^{n-1}\big((s+D)u+v-\mu\big),\qquad
 B=v_+^{n-1}\big((s-D)v+u-\mu\big).
\]
For fixed \(p\) we have \(E_N A=u_+^n\). For fixed \(q\) we have \(E_P B=v_+^n\).
Thus the normalized overlap is at least \(E[\min(A,B)]\).
This is exact for the square. There \(c=M=0\), and
\[
 A-B=(u+v)(u_+^{n-1}-v_+^{n-1})
\]
has the weak sign of \(u^2-v^2\), which does not depend on either choice of antipode.

The negative part of \(A\) is easy to control. Its bracket is
\((1+M-\beta)u+(\Pi_{p^\perp}(q-m))\cdot y\).
The transverse vector has length at most \(\sqrt{1+M-2\beta}\le1+M-\beta\).
By rotation, \([A_-]\le (1+M-\beta)Z\), where \(Z=[(u_+^{n-1}(u+w))_-]\) for the projection \(w\) onto any unit vector orthogonal to \(p\).
This follows pointwise after rotation since \(u>0\) wherever a negative contribution occurs.
Consequently \(E([A_-]+[B_-])\le2Z\).

Write \(G=[\min(A_+,B_+)]\). At a square pair \(A,B\) cannot both be negative, and \(G=Q_0\), as also follows below. Since
\(\min(A,B)\ge\min(A_+,B_+)-A_--B_-\), it suffices to prove \(EG\ge Q_0\).
We shall show the pointwise bound
\[
 G\ \ge\ Q_0+a c-\frac{H Q_0}{2}-(a-Q_0)M . \tag{2}
\]
The last three terms average to zero.

## 3. Costs of replacing the minimum

On the two halves of the positive wedge, first take \(A\) when \(u\le v\), and \(B\) when \(v<u\). Put the integrand equal to zero elsewhere. Denote its normalized integral by \(G_b\). Conditional on \(u,v\), the mean of \(\mu\) under probability area is
\[
 \frac{H(u+v)}{2(1+c)}+\frac{D(u-v)}{2(1-c)}.
\]
Interchanging the projections in one half cancels the \(D\) terms. In the angular parametrization,
\(\int_{\theta/2}^{\pi/2}\cos^{n-1}x\,\cos(x-\theta)\,dx=cI+S\).
It follows that
\[
 G_b=Q+M I-\frac{H V}{2},\qquad V=I+\frac{S}{1+c}. \tag{3}
\]
In particular the choice on the wedge is exact when \(c=M=0\).

We claim
\[
 G\ge G_b-\frac{aM}{10}
 -\min\left\{\frac{M S}{s-|D|},\, |D| I\right\}. \tag{4}
\]
Here \(s-|D|\ge 1-c+M-\sqrt{2(1-c)M}\ge(1-c)/2\).
On the half \(0<u\le v\), put \(k=v/u\) and \(\lambda=(n-2)/(n-1)\).
For \(\mu\le\lambda u\),
\[
 \frac{B-A}{u^n}
 =(s-D)(k^n-1)-2D+k^{n-1}-k-\frac\mu u(k^{n-1}-1)
 \ \ge\ n(s-D)(k-1)-2D .
\]
The last step uses \(k^{n-1}-1\ge(n-1)(k-1)\).
The loss relative to \(A\) is therefore bounded by \(u^n[2D-n(s-D)(k-1)]_+\).
Only the half with positive signed \(D\) can contribute, as the other half has \(D\) replaced by \(-D\). Extending this nonnegative majorant over the entire half gives at most \(|D|I\).
Alternatively \(k=c+\sin\theta\tan x\), \(dx/dk=\cos^2 x/\sin\theta\), so its integral is at most
\[
 \frac{\ell^{n+2}}{2\sin\theta}\int_1^\infty [2|D|-n(s-|D|)(k-1)]_+\,dk
 =\frac{D^2 S}{2(1-c)(s-|D|)}
 \le\frac{M S}{s-|D|}.
\]

For the omitted region \(\mu>\lambda u\), necessarily \(0<u<z_*=\sqrt M/\lambda\le .44\).
Bounding the minimum by zero from below costs at most
\(u^{n-1}(1+(s+|D|-\lambda)u)\) there. Use the uniform projection density \(1/2\) separately for the two halves. Since \(s+|D|-\lambda\le2+3/20+2\sqrt{3/20}-8/9<11/5\), the cost is at most
\[
 \frac{\pi}{C_n}z_*^n\left(\frac1n+\frac{11z_*}{5(n+1)}\right)
 \le 1.8 z_*^n \le \frac{aM}{10}.
\]
Indeed \(\pi/C_n\le .9n\) from \(C_{10}=256/693\) and \(C_{n+2}/C_n=(n+2)/(n+3)\).
Also \(1.8(2(9/8)^2)^5(3/20)^4<.1\), and each increase of \(n\) by two introduces a factor at most \(2(9/8)^2(3/20)<1\) in this bound. This proves (4).

## 4. Prove the tangent bound

Write \(d=(Q-Q_0)/a\), \(z=\sqrt M\le\sqrt{.15}<.388\), \(h=1/2+1/n\le.6\). Direct differentiation gives
\[
 d'=\frac{(1+c)^{n/2}(1-hc)}{\sqrt{1-c^2}},\qquad
 \frac{V'}{Q'}=\frac{1-1/n}{(1+c)(1-hc)}.
 \tag{5}
\]
Because \(V_0=Q_0\le 2a/n\le .2a\), it suffices by (3)–(4) to check
\[
 d-c+.7 z^2
 \ \ge\ \frac{|H|}{2a}|V-V_0|+
 \frac1a\min\left\{\frac{M S}{s-|D|},\, |D| I\right\}. \tag{6}
\]
For \(c\le-.3\), use (2) directly. Its right side is negative since
\(Q_0/a\le.2\) and \(|H|\le\sqrt{2(1+c)M}<.5\).

For \(-.3\le c\le0\), (5) gives \(d'\le(1+c)^4\le1+2c\).
For the first inequality use \((1+c)(1-.6c)\le\sqrt{1-c^2}\), which follows by squaring on this interval. For the second expand the fourth power.
Thus \(d-c\ge c^2\) and \(|d|\le |c|\).
The first term on the right of (6) is at most
\(z|d|/\sqrt{2(1+c)}\le z|c|\) by (1) and (5).
The second is at most \(.2 z^2\), since \(S\le a/n\) and \(s-|D|\ge1/2\). This proves (6).

For \(0\le c\le1\), (5) gives
\[
 d'\ge(1+c)^5(1-.6c)\ge1+4.4c+7c^2,\qquad
 d\ge c+2.2c^2+(7/3)c^3 . \tag{7}
\]
The omitted terms in the product sum to \(c^3(4-c-2c^2-.6c^3)\ge0\).

If \(0\le c\le1/4\), then \(V'/Q'\le1\) on \([0,c]\). The first term in (6) is at most \(.8zd\). Also \(s-|D|\ge .75+.15-\sqrt{2(.75)(.15)}>.4\), by monotonicity in \(1-c\) and \(M\) on this range.
Since \(I'\ge Q'/2\), we have \(S/a\le .1+d/2\).
After subtracting the right side, the left side of (6) is at least
\[
 (1-.8z-1.25z^2)d-c+.45z^2\ge c^2-1.3zc+.45z^2\ge0 .
\]
Indeed the coefficient of \(d\) is at least \(1/2\) and at least \(1-1.3z\).

Finally take \(1/4\le c<1\). By (1) the right side of (6) is at most
\[
 z\sqrt{\frac{1+c}{2}\left(\frac{V-V_0}{a}\right)^2
                  +2(1-c)\left(\frac I a\right)^2}.
\]
On \(1/4\le c\le1/2\) we have \(V-V_0\le ad\) and
\(I/a\le .1+(5/7)d\le .96d\), by (5), (7) and \(I'/Q'=1/(2(1-hc))\).
The bound is therefore at most \(1.47zd\).
On \(1/2\le c<1\) we have \(V-V_0\le1.25ad\), since \((1+c)(1-hc)\ge.8\) on the whole positive interval. Also \(I/a\le .2+d\le1.15d\) by (7).
Hence the bound is at most \(1.70zd\).

For \(b=1.47\) and \(1.70\) on the respective intervals, check
\((1-bz)d-c+.7z^2\ge0\).
Its derivative in \(z\) is negative by the lower bound for \(d\) at the left endpoint. At \(z=.388\) its derivative in \(c\) is positive by (7). Substituting the left endpoint into (7) gives a lower bound exceeding \(.03\) in either case.
This proves (2) and the claim.
