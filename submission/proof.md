# A sharp three-orbit bound for long radial periods

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90350, December 2026.

## 1. Results

Use the potential and conventions of [#3252](https://github.com/OpenRSI-Foundation/physics-commons/issues/3252) [1]:
$$
 \Phi(r)=-\frac{1}{r+1}-\frac{\mu}{r+\beta},\qquad
             0<\beta<1,\quad\mu>0.
$$
Count ordered positive turning radii $a<b$ at a prescribed radial period divided by $2\pi$, denoted by $\tau$, and a prescribed unwrapped azimuthal advance divided by $2\pi$, denoted by $q$. The angular momentum is positive. These are equivalent to specifying both frequencies. The question asks for an upper bound of three, including at critical levels.

**Theorem 1.** For every $\epsilon>0$ there is a finite $C_\epsilon$ such that if
$$
          \beta\ge\epsilon,\qquad T:=\tau\sqrt{1+\mu}>C_\epsilon ,
$$
there are at most **three** solutions for every $q$. This holds uniformly over all mass ratios. More precisely, on the constant-period curve the advance has at most two stationary points **counted with multiplicity**. If in addition
$$
   \beta\ge\tfrac12
   \quad\text{or}\quad
   \left[\beta<\tfrac12,\qquad
          \mu\le\beta^2\left(\frac{2-\beta}{1-2\beta}\right)^3\right],          \tag{1}
$$
there is at most one solution. The same $C_\epsilon$ can be used after enlarging it.

**Theorem 2.** For *every* period there is at most one solution if
$$
  2\sqrt{\beta}\left[
     (\mu/\beta)^{1/4}+(\beta/\mu)^{1/4}\right]\ge 1+\beta .                   \tag{2}
$$
In particular this includes sufficiently light and sufficiently heavy inner components at each scale ratio. Minimizing the left side over the mass ratio recovers the previous scale-only threshold $1/\beta\le7+4\sqrt3$ of [1]. At $\beta=1/100$, for example, $\mu=100$ satisfies (2), though the scale-only test does not apply.

**Sharpness.** For every $q_*\in(1/2,1)$ there is a fixed model with exactly three solutions at $q_*$ for **all sufficiently long periods**. The three solutions are then regular. This follows by combining Theorem 1 with the alternating samples of [1]; the quantifiers are detailed in §7.

The long-period assertion is an existence theorem for the threshold, not an effective value of it. We do not prove the three-orbit bound for all intermediate periods and parameters outside (2). The main step is to represent the limiting advance by an integral of the boundary argument of the inverse of a rational function. We show that the signed measure in that integral changes sign at most twice. Both a multiplicity bound and control of the ends of the physical curve are needed to pass to finite periods.


## 2. A global parameter and the two ends

We collect and verify the reductions needed from [1, §§2–4]. Normalize the total mass to one by using masses
$$
       (m_1,m_2)=\frac{(1,\mu)}{1+\mu},\qquad(d_1,d_2)=(1,\beta).
$$
This divides velocities and angular momentum by $\sqrt{1+\mu}$; the new time observable is $T$ and $q$ does not change. For limits we also allow either mass to vanish, and allow $\beta=1$.

Use $R=(a+b)/2$, $e=(b-a)/(b+a)$, $z=1-e^2$, $y=Rz$. Brackets denote the uniform average in $\vartheta\in[0,\pi]$ with $x=1+e\cos\vartheta$. Write $\delta_i=d_i/R$. The two observables are
$$
 \begin{aligned}
 T&=R^{3/2}\langle x F^{-1/2}\rangle,\qquad
 F=\sum_i m_i \frac{z+2\delta_i x/(x+\delta_i)}{z+2\delta_i+\delta_i^2},\\
 q&=P(y,z)=\langle (1+2K)^{-1/2}\rangle,\qquad
 K=\sum_i\alpha_i\frac{d_i}{y+d_i x},\\
 D_i&=y^2+2d_i y+d_i^2 z,\qquad
 \alpha_i=\frac{m_i/D_i}{\sum_j m_j/D_j}.
 \end{aligned}                                                            \tag{3}
$$
Indeed the radial speed squared factors as $(b-r)(r-a)F(r/R)/(Rr^2)$ after eliminating energy and angular momentum at the endpoints. Use $r=Rx$ for time and $r=Rz/x$ for angle. In the latter substitution the arcsine measure of the old dimensionless radius gains the factor $\sqrt z/x$. Thus the anomalies in (3) are different. In particular the angle is not reduced modulo a turn.

At fixed $z\in(0,1)$, $\partial_{\log R}\log T\ge1/2$ since each summand of $F$ has logarithmic derivative at most two. There is a unique $R$ for each positive $T$, with analytic dependence in the interior. Also
$$
                R^{3/2}\le T\le 2R^{3/2}+\sqrt R.                          \tag{4}
$$
The first bound uses $F\le1$. For the other, the ratio in each summand of $F$ is at least $2x/[(x+\delta_i)(2+\delta_i)]$ by dropping the common $z$ (this smaller ratio is at most one). Thus $F\ge 2x/(2+1/R)^2$, and $\langle\sqrt{x/2}\rangle\le1$.

Along a fixed $T$, $y$ increases with strictly positive derivative in $z$. To see this, vary $z$ at fixed $y$, so $R=y/z$. In $f=x/\sqrt F$ the explicit logarithmic derivative in $z$ at fixed $x$ is at most one: the numerators in $F$ increase, and its denominators have logarithmic derivative at most two. The contribution from varying $x$ to $\partial_{\log z}\langle f\rangle$ is
$$
          -\frac z2\langle\sin^2\vartheta\, f_{xx}\rangle
$$
by integration by parts. Since $F_{xx}\le0$ and $v=xF_x/F$ gives
$-x^2 f_{xx}/f\le v-3v^2/4\le1/3$, this term is at most $\langle f\rangle/6$ by $x^2\ge z\sin^2\vartheta$. Including the prefactor shows
$\partial_{\log z}\log T|_y\le-1/3$. Together with the positive derivative in $R$ at fixed $z$ this proves the claim. The parameter $y$ ranges from zero to the circular limit, both endpoints excluded. Equivalently, at fixed $y>0$ the possible times range from the circular value to infinity by (4).

We also have $P_z>0$ at fixed $y$. At fixed $x$ the derivative of $K$ in $z$ is the weighted covariance of $u_i=d_i/(y+d_ix)$ and $-d_i^2/D_i$, nonpositive by opposite ordering. The anomaly term is strictly positive: for $g=(1+2K)^{-1/2}$,
$$
 (1+2K)^{5/2}g_{xx}
   =3\Big(\sum_i\alpha_i u_i^2\Big)^2
           -2(1+2K)\sum_i\alpha_i u_i^3<0
$$
by Cauchy–Schwarz, so the same integration by parts applies. Consequently, writing
$$
               Q_T(y)=P(y,z_T(y)),
$$
a nonpositive derivative requires $P_y<0$.


## 3. The all-period mass condition and localization

Set
$$
 G_i=\frac{\sqrt{yd_i}}{y+d_ix},\qquad
 H_i=-\frac{a}{a+d_i}-\frac{b}{b+d_i}.
$$
Since $H_i=\partial_{\log y}\log(m_i/D_i)$ at fixed $z$ for nonzero masses,
$$
  \partial_{\log y}K=-\sum_i\alpha_iG_i^2+
                 \alpha_1\alpha_2(u_1-u_2)(H_1-H_2).                         \tag{5}
$$
For a single component the second term is absent and $Q_T'>0$. Suppose now both masses are positive. Write
$$
 p(r)=\frac{r+1}{r+\beta},\qquad U=p(a),\quad V=p(b),\quad W=p(y/x),
 \qquad B(w)=\beta w+1/w .
$$
Then $\alpha_2/\alpha_1=\mu UV$, $G_2/G_1=\sqrt\beta W$ and $(u_1-u_2)/(G_1G_2)=(1-\beta)/\sqrt\beta$. Since
$$
       1+\beta-B(p(r))=\frac{(1-\beta)^2r}{(r+1)(r+\beta)},
$$
multiplication of (5) by $\sqrt\beta/(\alpha_1\alpha_2G_1G_2)$ gives exactly
$$
       2(1+\beta)-B(U)-B(V)-B(W)-B(\mu UVW).                                \tag{6}
$$
Put $X_i=\log(\sqrt\beta\,w_i)$ for $w_i=U,V,W$ and $A=\log(\mu/\beta)$. The last four terms subtracted in (6) total
$$
  2\sqrt\beta\left(\sum_{i=1}^3\cosh X_i+\cosh(A+X_1+X_2+X_3)\right)
           \ge 8\sqrt\beta\cosh(A/4).
$$
Apply Jensen to $-X_1,-X_2,-X_3,A+X_1+X_2+X_3$. Condition (2) makes (6) nonpositive, so $P_y\ge0$ and $Q_T'>0$. This proves Theorem 2, including equality in (2).


For Theorem 1 fix $0<\epsilon<1$, $\beta\ge\epsilon$. Regardless of the masses, a positive right side in (5) requires
$$
                (1-\beta)(H_1-H_2)/\sqrt\beta>2 ,
$$
by the arithmetic-geometric mean inequality on the two squares (even a factor four would work with $\alpha_1+\alpha_2=1$). At small $y$ we have $H_1-H_2\le y/\epsilon+1/R$, using $a\le y$ and $b\ge R$. At large $y$, $a\ge y/2$ gives $H_1-H_2\le4/y$. By (4), as $T$ grows, $R$ tends uniformly to infinity. Therefore for all sufficiently large $T$ every stationary point lies in the compact interval
$$
                I_\epsilon=[\epsilon^{3/2},\,3/\sqrt\epsilon].               \tag{7}
$$
In fact $Q_T'>0$ outside it. Every fixed compact interval in $0<y<\infty$ is eventually contained in the physical $y$-range uniformly, by (4) at the circular endpoint. This accounts for both tails, including orbits tending to circular ones.


## 4. Passing to the parabolic limit in three derivatives

On any compact $y$-interval $I\subset(0,\infty)$ we claim
$$
       Q_T(y)-P(y,0)\longrightarrow0\qquad\text{in }C^3(I)                 \tag{8}
$$
uniformly for $\beta\in[\epsilon,1]$ and both normalized masses in $[0,1]$. Formula (3) for $P$ is smooth up to $z=0$ there: $y$ stays positive so none of its denominators degenerates. The same holds for its dependence on the component parameters.

For the implicit equation in time put $\rho=1/R$, $z=\rho y$, $D=\rho\partial_\rho$, and write $T=\rho^{-3/2} A(y,\rho)$, where
$$
 A=\left\langle x F^{-1/2}\right\rangle,\quad
 x=1+\sqrt{1-\rho y}\cos\vartheta,\qquad
 F=\sum_i m_i\frac{y+2d_i x/(x+\rho d_i)}{y+2d_i+\rho d_i^2}.
$$
As $\rho\downarrow0$, $A\to1$ and all $\partial_y^j D^k A$ of positive total order at most three tend to zero uniformly. Indeed $F$ stays bounded below. All such derivatives of $x$ are $O(\rho)$, and $x+\rho d_i\ge\rho\epsilon$. Write $x/(x+\rho d_i)=1-\rho d_i/(x+\rho d_i)$: the derivatives are bounded, and tend to zero away from $\vartheta=\pi$. On each closed interval avoiding $\pi$ the limits are uniform, and the omitted interval has arbitrarily small measure. The zero-order integrand tends to $1+\cos\vartheta$ almost everywhere.

Now use $\lambda=\log\rho$, so $D=\partial_\lambda$. The implicit equation $\log T=-3\lambda/2+\log A$ has derivative in $\lambda$ tending uniformly to $-3/2$. At the solutions $\rho\to0$ uniformly by (4). Differentiation in $y$ once, twice and three times thus gives bounded derivatives of $\lambda_T(y)$ (in fact all three tend to zero): the highest derivative is multiplied by the same nonvanishing coefficient and every other derivative of the right side tends to zero. Hence $z_T=y\exp\lambda_T\to0$ in $C^3$. This proves (8). No Taylor series in the binding energy at the escape threshold has been assumed.

### A real integral for the limit

Define
$$
 J(r)=\sum_i \frac{m_i r^2}{r+d_i},\qquad s=J(y/2)>0,\qquad
                 l=\sqrt s .
$$
Here $l$ is the parabolic angular momentum in normalized units divided by $\sqrt2$. Both $s$ and $l$ have positive derivatives in $y$. Then
$$
        P(y,0)=\frac l\pi\int_{y/2}^\infty
                 \frac{dr}{r\sqrt{J(r)-s}}.                                \tag{9}
$$
For a direct check put $r=y/x$ with $x=1+\cos\vartheta$. Using weights proportional to $m_i/(y+2d_i)$ and
$$
      \frac{2(y+2d_i)}{x(y+d_ix)}-1
         =\frac{2-x}{x}\left(1+\frac{2d_i}{y+d_ix}\right)
$$
recovers (3). The limit in (9) is a tool for studying finite-period orbits, not an extra orbit to be counted.


## 5. The inverse branch and its boundary argument

We prove a representation for (9). Use only positive masses in the sums, merging equal scales. For complex $w$ write
$$
 J(w)=w-\sum_i m_i d_i+\sum_i\frac{m_i d_i^2}{w+d_i},\qquad
                B_0(w)=\sum_i\frac{m_i d_i^2}{|w+d_i|^2}.
$$
Thus $\operatorname{Im}J(w)=(1-B_0(w))\operatorname{Im}w$. In the upper half-plane let $\mathcal U$ be the region $B_0<1$. This is the region above a continuous graph $v=v(u)\ge0$ over the real line. If $B_0(u)>1$, including a pole, take the unique height with $B_0(u+iv)=1$ by strict decrease in $v>0$; elsewhere use zero. The height vanishes for $u\ge0$ and for sufficiently negative $u$. There are no poles on the closure.

**The inverse.** $J$ takes $\mathcal U$ conformally onto the upper half-plane. Indeed
$$
 J(w)-J(w')=(w-w')\left(1-\sum_i
             \frac{m_i d_i^2}{(w+d_i)(w'+d_i)}\right).
$$
By Cauchy–Schwarz the sum has modulus at most one on the closure and less than one in the interior. Equality to $+1$ requires the vectors $(\sqrt{m_i}d_i/(w+d_i))_i$ and $(\sqrt{m_i}d_i/(\overline{w'}+d_i))_i$ to be identical unit vectors, thus $w=\overline{w'}$. In the closed upper half-plane this entails $w=w'$ real. This also proves boundary injectivity. The interior image is nonempty and open; it is relatively closed in the upper half-plane since bounded outputs preclude escape to infinity and the graph maps to the real axis. The graph maps increasingly onto that axis by continuity, injectivity and the asymptotics at both ends. It passes through the origin.

Denote the inverse by $R_0$. It extends continuously to the finite real axis by the same boundedness and uniqueness argument, and agrees on the positive axis with the positive real inverse. Put
$$
            \theta(t)=\arg R_0(-t+i0),\qquad t>0
$$
using angles in $[0,\pi]$. Then $\theta(0+)=\pi/2$ by $J(w)\sim(\sum m_i/d_i)w^2$ at zero, and $\theta=\pi$ for large $t$. We next count its changes of monotonicity, taking particular care of the real portions of the graph.


### The two-scale calculation

Move left on the graph, writing $w=-a_0+iv(-a_0)$, $a_0>0$; $t=-J(w)$ increases strictly. With one scale $d$, the height squared is $(2a_0d-a_0^2)_+$, so $\theta$ increases to $\pi$ and stays there. With distinct scales and positive masses, use a parameter $h$:
$$
   a_0=A_0(h)=\frac1{2(1+\mu)}
        \left(\frac{\mu}{1-h}-\frac{\beta^2}{h-\beta}\right),
   \quad h_0=\frac{\mu\beta+\beta^2}{\mu+\beta^2}<h<1.                      \tag{10}
$$
This is strictly increasing from zero to infinity. We claim that
$$
 v(-a_0)^2=(2a_0h-a_0^2)_+,\qquad
 \theta(t)=\frac\pi2+\arcsin\sqrt{\min\{1,A_0(h)/(2h)\}}.                 \tag{11}
$$
In fact replace $v^2$ in $B_0$ by the trial value $2a_0 h-a_0^2$, giving denominators
$$
  D_1^*=1-2a_0(1-h),\qquad D_\beta^*=\beta^2+2a_0(h-\beta).
$$
Both are positive by (10); in particular $2a_0(1-h)<\mu/(1+\mu)$. Equation (10) gives
$(1-h)D_\beta^*=\mu(h-\beta)D_1^*$, which implies
$1/D_1^*+\mu\beta^2/D_\beta^*=1+\mu$. If the trial height squared is negative, evaluation with the actual height zero only increases both denominators, so the graph is real there. This proves (11) even if it has several real segments.


For $Z=A_0(h)/(2h)$,
$$
 4(1+\mu)h^2 Z'
     =\frac{\mu(2h-1)}{(1-h)^2}+\frac{\beta^2(2h-\beta)}{(h-\beta)^2}.
$$
So $Z'>0$ for $h\ge1/2$. On $\beta<h<1/2$ its sign is that of
$$
            B_1(h)-\mu,\qquad
      B_1(h)=\frac{\beta^2(2h-\beta)(1-h)^2}{(1-2h)(h-\beta)^2}.
$$
Here
$$
 B_1'(h)=\frac{2\beta^2 h(1-\beta)(1-h)(3h-1-\beta)}
                    {(h-\beta)^3(1-2h)^2}.
$$
Thus the only possible negative interval is between two positive regions; at $h_0$ the derivative of $Z$ is positive. Clipping at one and taking the increasing function in (11) cannot add sign changes. This also proves monotonicity under (1), by evaluating the minimum at $h=(1+\beta)/3$ when $\beta<1/2$.

In particular $\theta$ is continuous and of bounded variation. Its signed measure $d\theta$ on $(0,\infty)$ is compactly supported up to zero, has no atoms, and is either nonnegative or has at most the pattern $+,-,+$, allowing gaps of zero mass. It is positive on an initial interval. Single-scale limiting models have the same properties.

### A transform with no spurious endpoint terms

For $s>0$,
$$
    \frac{d}{ds}\log R_0(s)
       =\frac1{2s}+\frac1\pi\int_{(0,\infty)}\frac{d\theta(t)}{s+t}.        \tag{12}
$$
To verify this without differentiating a possibly singular boundary value, compare the analytic logarithm of $R_0(\zeta)$ in the upper half-plane with
$$
       \tfrac12\log\zeta+\frac1\pi
                      \int_{(0,\infty)}\log(\zeta+t)\,d\theta(t).
$$
All logarithms have arguments in $(0,\pi)$. Their two imaginary parts are bounded and have identical boundary values: zero on the positive axis, and at $-x<0$ the latter gives $\pi/2+\int_{(0,x)}d\theta=\theta(x)$ by dominated convergence and lack of atoms. A bounded harmonic difference with these zero limits away from zero and infinity vanishes. For instance map the half-plane to the disk and apply the Poisson formula on increasing concentric disks, using dominated convergence at each fixed interior point. Thus the analytic difference is a real constant. Both functions continue across the positive axis locally ($J'>0$ at positive arguments), giving (12).

Changing variable to $J(r)$ in (9) and using (12) gives
$$
   P(y,0)=\mathcal A(l)
         =\frac12+\frac1\pi\int_{(0,\infty)}
                               \frac l{\sqrt{l^2+t}}\,d\theta(t).            \tag{13}
$$
Indeed $\int_s^\infty (w+t)^{-1}(w-s)^{-1/2}dw=\pi/\sqrt{s+t}$; the same bound against total variation justifies interchange. The endpoint checks are $\mathcal A(0+)=1/2$ and $\mathcal A(\infty)=1$, using the total phase increase $\pi/2$.


## 6. Counting zeros with multiplicity

By (13),
$$
          \pi\mathcal A'(l)=\int_{(0,\infty)}
                      (l^2+t)^{-3/2}\,t\,d\theta(t).                         \tag{14}
$$
Differentiation is local at $l>0$ and the measure is finite with bounded support. We give the variation argument explicitly because a bound on sign changes of the answer alone would not give stability at a multiple stationary point.

**Lemma.** Suppose a nonzero finite signed measure $\nu$ of bounded support on $(0,\infty)$ has no atoms and at most two changes of sign: there are $m\le2$ ordered cuts with alternate weak signs on the resulting intervals. Then
$$
                   f(s)=\int (s+t)^{-3/2}\,d\nu(t)
$$
has at most $m$ zeros with multiplicity on $s>0$.

**Proof.** If not, choose $m+1$ zeros with repetition according to multiplicity, in nondecreasing order. At each distinct location $s_i$ of multiplicity chosen $b_i$, take the $b_i$ functions of $t$ given by
$$
         \partial_{s_i}^j(s_i+t)^{-3/2},\qquad 0\le j<b_i.
$$
Their integrals all vanish. Any nonzero combination of the $m+1$ functions has at most $m$ zeros with multiplicity in $t>0$. Here are details. For distinct nodes the determinant of the first $k$ columns and derivative rows of orders $0,\ldots,k-1$ is a nonzero constant times
$$
        \prod_{i=1}^k (s_i+t)^{-3/2}
           \prod_{i<j}\big((s_j+t)^{-1}-(s_i+t)^{-1}\big).
$$
Divide by the ordinary Vandermonde products inside the groups to be merged, then take limits. Taylor expansion gives the desired derivative columns up to nonzero factorials, and the quotient has nonzero limit since each within-group difference quotient tends to $-(s_i+t)^{-2}$. This works for every initial set of columns.

For clarity, nonvanishing of these initial Wronskians implies the claimed zero bound by dividing by the nowhere-zero first function $u_1$ and differentiating. The new initial Wronskians of $(u_j/u_1)'$, $j\ge2$, are the old ones of one higher size divided by the corresponding power of $u_1$, by the product rule. Induct using Rolle's theorem with multiplicities, treating a constant quotient separately.

Choose a nontrivial combination vanishing at the $m$ cuts. It has exactly those zeros, all simple. Change its overall sign to agree with $\nu$. Its integral must be strictly positive, contradicting the zero integrals. This also handles $m=0$. $\square$

Apply the lemma to $t\,d\theta$. The changes $s=l^2$ and $l=\sqrt{J(y/2)}$ have strictly positive derivatives, so the $y$-derivative of $P(y,0)$ has at most two zeros counted with multiplicity. Under (1) it is strictly positive by (14).


## 7. Finite periods and sharpness

Suppose Theorem 1's stationary point bound fails for arbitrarily large $T$. Pass to a sequence $T\to\infty$ with parameters in the compact set $\epsilon\le\beta\le1$, $0\le m_2\le1$ converging to a limiting pair. By (8), $Q_T'$ tends in $C^2$ on a neighborhood of (7) to the corresponding limiting derivative. Choose three zeros with multiplicity; all are in (7). Pass to limits of their locations. At each limiting point a group of $k$ coalescing zeros forces a zero of order at least $k$ in the limit, by applying Rolle's theorem up to $k-1\le2$ times to the converging derivatives. This contradicts §6, which included the single-component limits. At most three intersections with any horizontal line now follow by Rolle's theorem, with no regular-value assumption.

For the uniqueness clause of Theorem 1, use the same subsequence argument starting with a nonpositive derivative in (7). The limiting derivative is strictly positive: at an interior parameter satisfying (1) this was proved above, and the boundary cases are covered by continuity of the condition away from $\beta=1/2$ or by the single-scale or $\beta\ge1/2$ results. Thus for sufficiently large $T$ the derivative is positive everywhere. These compactness arguments only require the stipulated lower bound on $\beta$.


**Attainment at every prescribed advance.** Following the alternating-scale example of [1, §5], take $\beta=\eta^2$, $\mu=\eta$ and sample $P(y,0)$ at
$$
                 \eta^{5/2},\quad\eta^{3/2},\quad\eta^{1/2},\quad\eta^{-1/2}
$$
for small positive $\eta$. In (3) the ratio of inner to outer weights is $\eta(y+2)/(y+2\eta^2)$, tending to infinity for the first two points and zero for the other two. At the two samples for each dominant scale $d_i$, $y/d_i$ tends respectively to zero and infinity. For every $x>0$ the individual fractions are bounded by $1/x$, so the integrands tend alternately to $\sqrt{x/(x+2)}$ and 1, with $x=1+\cos\vartheta$. The former has average $1/2$ (substitute $\sin(\vartheta/2)$); dominated convergence gives the limiting pattern $1/2,1,1/2,1$.

Given $1/2<q_*<1$, fix $\eta$ small enough for strict alternation about $q_*$. Now **hold the model fixed**. By (4) and (8), the four samples all occur on every sufficiently long constant-period curve and retain their strict signs. The three intervening intervals supply three different orbits. Theorem 1 with $\epsilon=\eta^2$ excludes any fourth. None of the three can be stationary, since Rolle already supplies two stationary points strictly between them. The positive period derivative at fixed $z$ and the strictly increasing parameter $y$ therefore give a nonsingular two-observable map at each solution.

## 8. Checks and limitations

The proofs do not depend on numerical quadrature. As a check on the inverse argument, at a nonreal point of the graph, (10) implies
$$
       t=\frac{4h^3 Z}{(1+\beta)h-\beta}.
$$
In fact the weights $m_i/D_i^*$ have mean scale $h$ after normalization. Their weighted sum of $d_i^2$ before normalization is one. Since $d_i^2=(1+\beta)d_i-\beta$, the sum of the weights is $1/((1+\beta)h-\beta)$. On writing $J(w)=w^2(\bar w+h)\sum m_i/D_i^*$ and using $|w|^2=2a_0h$, the formula follows. There is no phase mass on the remaining real portions. The accompanying calculations compare (13) with (9) and check finite-period orbits separately.

No threshold is asserted uniformly as $\beta\downarrow0$, and we have not proved that the advance on an arbitrary finite-period curve has just two or fewer stationary points. An upper bound in the weak-binding limit alone would not imply the finite-period conclusion without (7), (8) and the multiplicity control.

**References.**

1. X. Zhang and Z. Cui, [proposal #3252](https://github.com/OpenRSI-Foundation/physics-commons/issues/3252), [Three orbits with the same two frequencies](https://github.com/DelicateNorman/three-isofrequency-orbits/blob/a24fb30f34b37de672b6ab6288769ef9e5dd6fc3/proof.md), especially §§2–5. This is the source of the anomaly coordinates, preliminary inequalities and alternating samples.
2. L. Ciotti, [The Analytical Distribution Function of Anisotropic Hernquist+Hernquist Models](https://arxiv.org/pdf/astro-ph/9605084v1), for the two-component setting.
3. F. C. Adams and A. M. Bloch, [Orbits in Extended Mass Distributions: General Results and the Spirographic Approximation](https://arxiv.org/pdf/astro-ph/0504661v1), (7)–(8), for the half-orbit convention in a single component.
