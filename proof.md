# Which sections can turn the most fluid?

**Xinglang Zhang and Zhiqing Cui** \hfill Partial results for review

Let $K$ be a compact convex body with interior in the plane. Outside it is an unbounded, incompressible, inviscid fluid of unit density. Take potential flow at rest at infinity with no circulation. Write $x^\perp=(-x_2,x_1)$. Given a rigid boundary velocity $v$, let $\phi_v$ be the single-valued exterior harmonic potential, decaying at infinity, with normal derivative $v\cdot n$. Use weak flux conditions at corners.

The quadratic form
$$
         E(v)=\int_{\mathbb R^2\setminus K}|\nabla\phi_v|^2\,dx
$$
is twice the added kinetic energy. For translations write $E(U)=U^T M U$ and denote the two principal added masses by $m_+\ge m_->0$. For rotation put
$$
         I=\min_{p\in\mathbb R^2} E((x-p)^\perp).
$$
The axis is free; in particular the origin is not prescribed by a mass distribution inside the body.

**Question.** For every $K$, is there an isosceles triangle or a convex kite with the same two principal added masses and at least as large $I$?

A kite here is a quadrilateral symmetric about one of its diagonals, including a rhombus. The comparison is existential; it does not require all maximizers to have those symmetries. The two measurements are of the fluid alone.

\newpage

# Results and physical normalization

Set
$$
 m=(m_++m_-)/2,\qquad r=(m_+-m_-)/(2m),\qquad R=\pi I/m^2.
$$
Under dilation by $c$, the masses scale by $c^2$ and the inertia by $c^4$. Thus we can compare $R$ at fixed $r$. Conversely, a match in $r$ can be scaled to match both masses exactly. Rotation of the competitor can then align the principal axes.

**Theorem 1.** For $r=0$ the equilateral triangle uniquely maximizes $R$ up to similarity. Its value lies between $0.23508$ and $0.23509$. No geometric symmetry assumption is made on the competitors.

**Theorem 2.** For $r=5/8$ there is a kite with $R>0.3135$. Every isosceles triangle and every rhombus with that $r$ has $R<0.312$.

\begin{center}
\includegraphics[width=\linewidth]{shapes.png}
\end{center}

The drawings and displayed values are numerical examples. Theorem 2 compares whole families and does not identify the optimizer. In particular, the intermediate kite cannot be dropped on the basis of the examples at low and high anisotropy.

These results concern how much resistance to angular acceleration remains when translation can adjust. Completing the square in the fluid energy gives exactly this inertia at zero translational fluid impulse.

\newpage

# Exterior stream functions

Identify the plane with $\mathbb C$. Translate and rescale to write the normalized exterior map as
$$
  f(\zeta)=\zeta F(1/\zeta),\qquad
  F(z)=1+\sum_{n\ge2} b_n z^n,\qquad
  D(z)=f'(1/z)=1-\sum_{n\ge2}(n-1)b_n z^n .
$$
This sets logarithmic capacity to one and removes the constant term of the map. The body is on the inside of the curve $f(e^{i\theta})$. Its boundary is a Jordan curve and the map extends homeomorphically there.

Use a stream function with velocity given by its perpendicular gradient. The required normal trace means that the stream function on the boundary agrees up to a constant with that of the rigid motion. For rotation about $p$ this is $|x-p|^2/2$. For a translation of velocity $U$ it is $(-U^\perp)\cdot x$. The sign follows by taking the perpendicular gradient in each case.

Dirichlet energy is preserved by conformal change of variables. In circle coordinates the harmonic extension of mode $e^{ij\theta}$ has radial factor $\rho^{-|j|}$ for $\rho\ge1$. The constant mode contributes nothing. There is no logarithmic term; the harmonic conjugate is single-valued and its constant can be chosen to give the specified decay. Uniqueness follows by the energy identity for the homogeneous problem.

These constructions work on convex boundaries with corners. The finite trace energies follow from the coefficient estimates below. The stream function takes the continuous prescribed values, and tangential differentiation of the trace gives the Neumann condition distributionally. Equivalently one can integrate the perpendicular gradient against gradients of smooth test functions and use the boundary trace formula on a Lipschitz domain.

\newpage

# The three entries that matter

For a real boundary stream with coefficients $q_n$, integration gives energy $4\pi\sum_{n\ge1} n|q_n|^2$. With $z=e^{-i\theta}$, twice the rotational stream is $|F(z)-pz|^2$. Set $b_1=0$ and
$$
 \begin{aligned}
 d&=\sum_{n\ge2}(n-1)|b_n|^2,\quad H=1+d,\quad h=b_2,\\
 Y_n&=b_n+\sum_{j\ge2}\overline b_j b_{j+n}\quad(n\ge1),\\
 S&=\sum_{n\ge1}n|Y_n|^2,\qquad
 L=Y_1+\sum_{n\ge1}n\overline Y_n b_{n+1}.
 \end{aligned}
$$
The positive $z$ coefficients of the squared modulus are $Y_n-p\mathbf1_{n=1}-\bar p b_{n+1}$. Consequently the energy divided by $\pi$ is
$$
      S-2\operatorname{Re}(\bar p L)+H|p|^2
                         +2\operatorname{Re}(h\bar p^2).
$$
The quadratic part is the translational form in axes rotated by a right angle. Its eigenvalues are $H\pm2|h|$. They are positive since $d\ge |h|^2$ and the area theorem gives $d<1$ (area $\pi(1-d)$). Hence
$$
 \begin{aligned}
  m_\pm&=\pi(H\pm2|h|),\qquad r=2|h|/H,\\
  R&=\frac{1}{H^2}\left[S-
  \frac{H|L|^2-2\operatorname{Re}(\bar h L^2)}{H^2-4|h|^2}\right].
 \end{aligned}
$$
For real coefficients the subtracted quantity inside brackets is $L^2/(H+2h)$. Optimizing the pivot is essential even when one reflection symmetry is present.

\newpage

# Convexity and the coefficient budget

The exterior convexity criterion in disk coordinates is
$$
 P=1-zD'/D,\qquad \operatorname{Re}P>0,\qquad
 w=(P-1)/(P+1).
$$
Indeed for $g(z)=f(1/z)$ the expression $1+zg''/g'$ equals $-P$; see Chuaqui and Osgood, (1.4)–(1.5). Equivalently the argument of the tangent on the image of $|\zeta|=\rho>1$ increases at rate $\operatorname{Re}P(1/\zeta)$. In the converse direction these curves have total turn $2\pi$ and are convex simple curves, giving exterior univalence by the argument principle. The limiting omitted set is convex. In applications below we exclude line segments.

We have $|w(z)|<1$ in the disk, $w(z)=h z^2+O(z^3)$, and
$$
              -zD'=w(2D-zD').
$$
Suppose $w$ vanishes to order at least $s$, where $s=2$ generally and $s=3$ when $h=0$. Set
$$
    y_n=|b_n|,\quad W_n=(n-1)^3 y_n^2,\quad
    f_n=\frac{n^2}{4(n-1)} .
$$
Truncate $2D-zD'$ at degree $N-s$. Multiplication by $w$ contracts the circle $L^2$ norm and preserves all the required coefficients through $N$ in the displayed identity. Its input coefficients are 2 and $(n-2)(n-1)b_n$, its output through $N$ has $n(n-1)b_n$. Subtracting common terms yields
$$
 \sum_{s\le n\le N-s}W_n+
 \sum_{\substack{n\ge s\\N-s<n\le N}} f_n W_n\le1\qquad(N\ge s).
 \tag{1}
$$
Thus $\sum W_n\le1$, which also gives absolute summability of the $b_n$.

\newpage

# A rectangle for all the competitors

For real $-1<h<1$ and $0\le t\le1$, put $c=t(1+h)$ and set
$$
 w=z^2\,\frac{h+c z+z^2}{1+c z+h z^2}.
 \tag{2}
$$
Indeed $w/z^2=(h+zB)/(1+h zB)$ with $B=(t+z)/(1+t z)$, so these are disk maps. At $t=1$ take $B=1$. The prevertices on the circle satisfy $w=1$ after cancellation. Before cancellation the equation factors as
$$
             (1-z^2)(1+c z+z^2)=0 .
$$
With $\cos\theta=-c/2$ and $0<\theta<\pi$, the derivative is
$$
 \begin{aligned}
 D&=(1-z)^\alpha(1+z)^\beta
        (1-e^{i\theta}z)^\gamma(1-e^{-i\theta}z)^\gamma,\\
 \alpha&=\frac{1+h+c}{2+c},\qquad
 \beta=\frac{1+h-c}{2-c},\qquad
 \gamma=1-(\alpha+\beta)/2 .
 \end{aligned}
 \tag{3}
$$
All powers start at one. This follows by logarithmic differentiation and page 5. The exponents are in $(0,1)$ except that $\beta=0$ for $t=1$. They give the exterior turning angles divided by $\pi$; between the indicated points the tangent has constant direction since $|w|=1$ there.

Real coefficients give reflection in the real axis. For $t<1$ there are two vertices on this axis and one reflected pair, a kite; at $t=1$ one axial vertex disappears, giving an isosceles triangle. The case $t=0$ has central symmetry as well, giving a rhombus.

\newpage

# Why the rectangle is exhaustive

Orient a kite's diagonal along the real axis. Uniqueness of the normalized map gives real coefficients. For convex polygons with $k$ vertices, $w$ is a finite Blaschke product of degree $k$ with at least two zeros at zero, and $w=1$ at the prevertices (references at the end). Also $|h|<1$. Thus $w/z^2$ has degree two for a kite. Removing its value $h$ by a disk automorphism and dividing by $z$ gives a real degree-one Blaschke product $B$.

Both $1$ and $-1$ are prevertices, since the two fixed points of conjugation must correspond to the axial vertices. Hence $B(1)=1$, $B(-1)=-1$, giving $B=(t+z)/(1+t z)$, $-1<t<1$. A half-turn changes the sign of $t$. For a rhombus the normalized map is odd, forcing $t=0$. For an isosceles triangle the same reduction gives a real unimodular constant $B$, chosen to be one by a half-turn. This proves the claim.

For any fixed $r<1$, matching requires
$$
                 r/2\le |h|\le r
$$
since $1\le H<2$. The parameter set is then compact, including the two triangle edges. The quantities in page 4 are continuous there. For example (1) controls the tail of $d$ by $1/N^2$ and the tail of the coefficient $\ell^1$ norm by Cauchy–Schwarz. Weighted square summability for $Y$ follows by applying the triangle inequality to the shifts, which decrease the norm with weights $n$. Detailed uniform errors appear below.

There is always a match: along the positive $h$ triangle edge $r$ starts at zero and tends to one, by $|h|^2\le d<1$. Thus failure of the question requires a strict separation from a compact comparison family.

\newpage

# Setting up the isotropic theorem

Now $r=0$, so $b_2=0$. Rotate to make $b_3=x\ge0$; in the normalized map $b_n$ is multiplied by the $n$th power of the rotation. In particular $x\le1/3$ by (1) at $N=3$. Put
$$
                 e=1-9x^2 .
$$
If $e=0$, the Schwarz lemma gives $w=z^3$. This is the equilateral triangle since $D=(1-z^3)^{2/3}$ and the three turns are equal. Conversely that triangle realizes these coefficients up to rotation.

Extend $y$ by zero below index 3. For nonnegative sequences starting there use
$$
 \begin{aligned}
 C_n(y)&=\sum_{j\ge3} y_j y_{j+n},\\
 \mathcal S(y)&=\sum_{n\ge1} n(y_n+C_n(y))^2,\qquad
 d(y)=\sum_{n\ge3}(n-1)y_n^2,\\
 G_\lambda(y)&=\mathcal S(y)-\lambda d(y).
 \end{aligned}
$$
Absolute values and the pivot minimization give $R\le\mathcal S(y)/(1+d(y))^2$. For the triangle both steps are equalities: the coefficients can be chosen nonnegative and $L=0$ by threefold symmetry.

Denote the triangle's sequence by $u$ and its ratio by $R_T$. We will prove strict inequality below $R_T$ for $e>0$. For $e\ge0.02$ we bound the entire expression by a quadratic form majorizing the interaction terms. For $0<e\le0.02$ we use the triangle's exact tangent slope and control the coefficients which can increase. All finite inequalities use the rational program **isotropic.py**.

\newpage

# The equilateral reference value

Expand $1-(1-z)^{2/3}=\sum_{k\ge1} p_k z^k$. Then
$$
 p_1=2/3,\quad p_{k+1}=p_k\frac{3k-2}{3k+3},\qquad
 u_{3k}=\frac{p_k}{3k-1}
$$
and $u$ vanishes elsewhere. The $p_k$ are positive and sum to one. In particular $u_3=1/3$, $u_6=1/45$ and $\sum n u_n=1+T$ with $T=\sum u_n$.

Here are the bounds used by the proof:
$$
 \begin{aligned}
 T&<0.37,\quad 0.23508<R_T<0.23509,\\
 0.575&<\lambda_T=2R_T(1+d(u))<0.577 .
 \end{aligned}
$$
For reproducibility, take $N=375$, $b=u_{N+3}$ and $q=1-\sum_{3k\le N}p_k$. Truncating at $N$ costs at most $q/(N+2)$ in $T$ and $bq$ in $d$. For $1\le n\le N$ the error in $C_n$ is at most $Tb$ and zero off the multiples of three. For larger $n$ use $C_n\le T u_n$ on multiples of three and
$$
     \sum_{n>N} n u_n^2\le(3/2)bq.
$$
These positive sums give the bounds above directly, without an optimized pivot computation. The first routine also gives $0.22512352<d(u)<0.22512353$.

The tangent of $R_T(1+d)^2$ at $d(u)$ has slope $\lambda_T$. Thus proving $G_{\lambda_T}(y)<G_{\lambda_T}(u)$ suffices. Far from the triangle it will suffice to use the lower reference $0.23508$ and a rational slope.

\newpage

# Away from the triangle: interactions

Write $y=x\mathbf e_3+v$, so $v$ starts at 4. Put $Z=\sum v_i$. By (1),
$$
 Z^2\le (1-8x^2)\sum_{k\ge3}k^{-3}
           <0.078(1-8x^2).
$$
For the numerical constant one may sum through 30 and bound the rest by the integral from 30. Use $Z\le a$ with $a=0.28$ for $e\ge0.08$ and $a=0.12$ for $0.02\le e\le0.08$.

The cubic term in $\mathcal S$ equals
$$
 2\sum_{n\ge1}n y_n C_n(y)
    =\sum_{i,j\ge3}(i+j)y_i y_j y_{i+j}.
$$
Terms with both indices at least four contribute at most $2a\sum n v_n^2$, by symmetry and
$\sum_i i v_i v_{i+j}\le\sum i v_i^2$. The term with both indices three satisfies
$$
  6x^2 y_6\le3x^2/45+135x^2 y_6^2\le3x^2/45+15y_6^2 .
$$
For exactly one index three use, for $n\ge4$,
$$
  2x(n+3)v_n v_{n+3}
   \le\frac{n+3}{3}\left(\rho_n v_n^2+v_{n+3}^2/\rho_n\right),
$$
where $\rho_n=(n-2)(n-1)/[(n+3)(n+2)]$ on multiples of three and $3/4$ otherwise. The former choice is $u_{n+3}/u_n$.

Finally
$$
 \sum n C_n(y)^2\le(1/3+a)^2\sum_{n\ge4}(n-3)y_n^2
$$
by the triangle inequality in the weighted square norm applied to each shifted sequence.

\newpage

# A finite combination of convexity bounds

Use $\lambda=0.576$. The previous page gives $G_\lambda(y)\le\sum_{n\ge3} B_n W_n$ with
$$
 B_3=(3-2\lambda+3/45)/8
$$
and for $n\ge4$
$$
 \begin{aligned}
 (n-1)^3 B_n={}&n-\lambda(n-1)+2an+(1/3+a)^2(n-3)\\
 &+15\mathbf1_{n=6}
  +\big((n+3)\rho_n+\mathbf1_{n\ge7}n/\rho_{n-3}\big)/3 .
 \end{aligned}
$$
For $n>60$ this numerator is below $3n$ since the relevant ratios lie in $[3/4,1]$. Thus $B_n\le4/60^2$ there by $n/(n-1)^3\le 61/60^3$.

Start with $A=4/60^2$ multiplying $\sum W_n\le1$. For $n=60,\ldots,3$ in descending order take
$$
 z_n=\max\left(0,\frac{B_n-A-(f_n-1)(z_{n+1}+z_{n+2})}{f_n}\right),
 \qquad A\gets A+z_n
$$
with missing entries zero. This adds $z_n$ times (1) at $N=n$, $s=3$. The combined coefficients majorize $B_n$; the program also checks them in forward order. The $N=3$ constraint has slack $e$.

In both ranges, with $e_0$ the lower endpoint, the routine **far** verifies
$$
  G_\lambda(y)\le A-z_3 e_0
       <\lambda-\frac{\lambda^2}{4(0.23508)}-0.00005.
$$
The bound before the last subtraction is the minimum of $0.23508(1+d)^2-\lambda d$, proving the required strict comparison.

\newpage

# Close to the triangle: coefficient control

Assume $0<e\le0.02$ and set $c_0=3x=\sqrt{1-e}$. We need estimates
$$
   y_n-u_n\le e A_n,\qquad |b_n-u_n|\le e B_n .
 \tag{4}
$$
Here $B_n$ denotes a new bound, unrelated to the far case. Write $w=z^3\psi(z)$; then $|\psi|\le1$, $\psi(0)=c_0$. Every nonconstant coefficient of $\psi$ is bounded by $1-c_0^2=e$. Indeed for the coefficient of degree $j$ average over the $j$th roots of unity and regard the result as a disk map in $z^j$. Apply Schwarz–Pick at zero.

From page 5,
$$
 n(n-1)b_n=2w_n+
 \sum_{i=3}^{n-3}(i-1)(i-2)b_i w_{n-i},
 \qquad w_j=[z^j]w.
$$
At 3 take $A_3=0$, $B_3=1/5$, since $1-c_0\le0.51e$. At 6 the identity gives $b_6=(1-e)/45+w_6/15$, so take $A_6=2/45$, $B_6=4/45$.

At other $4\le n\le24$ take
$$
 \begin{aligned}
 U&=2+\sum_{i=3}^{n-3}(i-1)(i-2)(u_i+0.02 B_i),\\
 n(n-1)A_n&=U+(n-5)(n-4) A_{n-3},\\
 n(n-1)B_n&=U+(n-5)(n-4)(B_{n-3}+0.51u_{n-3}).
 \end{aligned}
$$
Use zeros below 3. This separates the $w_3$ term, overestimating the rest harmlessly by including its index in $U$.

\newpage

# A bound up to arbitrary degree

For multiples of three we can also take
$$
              A_{3k}=B_{3k}=
                 \frac{\sum_{j=1}^k j p_j}{3k-1}.
 \tag{5}
$$
Through degree 24 the routine uses the smaller available bounds at each step. Beyond 24 only indices divisible by three require individual estimates.

To prove (5), define $v=1-D^{3/2}$ by analytic continuation from zero. Then $v(z)=c_0 z^3+O(z^4)$ and $|v|<1$. In fact, at a first point $z_0$ on a circle of contact with the unit circle, $z_0v'(z_0)/v(z_0)=b$ is real by angular differentiation and $b\ge3$ by the maximum principle for $v(z)/z^3$ on that disk and radial differentiation. But $v(z_0)\ne1$ and
$$
 \operatorname{Re}P(z_0)=
 \operatorname{Re}\left(1+\tfrac23 b\,v(z_0)/(1-v(z_0))\right)
 =1-b/3\le0,
$$
a contradiction.

Thus $v=z^3\eta$, $|\eta|\le1$, $\eta(0)=c_0$. In $1-D=\sum p_j z^{3j}\eta^j$ the change in the constant coefficient of $\eta^j$ from one has magnitude at most $j e$. Each nonconstant coefficient is bounded by $1-c_0^{2j}\le j e$ by the averaging argument. Comparison with $\eta=1$ proves (5).

For subsequent tails,
$$
  p_k\le\tfrac13 k^{-5/3}\ (k\ge3),\qquad
  \sum_{j\le k} j p_j\le k^{1/3}.
$$
The first follows at 3 directly and then by the recurrence and Bernoulli's inequality. The second follows from the first by summing $j^{-2/3}/3$ from 3 using the integral from 2 and including $p_1+2p_2$.

\newpage

# Keeping the tail of the difference small

Group the weights $W_n$ in triples $3j,3j+1,3j+2$. Let $p'_j$ be the sum in each group, $q'_j$ its counterpart for the triangle. In (1) use $N=3j+2$. Since $f_n$ increases, we get
$$
        \sum_{l<j}p'_l+f_{3j}p'_j\le1 .
$$
The triangle gives equality. Indeed its only nonzero entries are at multiples of three, and multiplication of the truncated series by $w=z^3$ shifts it exactly, with no loss of norm.

Thus the partial sums $D_j=\sum_{l\le j}(q'_l-p'_l)$ satisfy
$$
              D_j\ge (1-1/f_{3j}) D_{j-1}\ge0
$$
starting at $D_0=0$. Set $K=18$. For $n\ge K$ the weight $n/(n-1)^3$ decreases, with its largest value in each group at the triangle index. By partial summation,
$$
   \sum_{n\ge K} n(y_n^2-u_n^2)
       \le \frac{K}{(K-1)^3} D_5.
$$
Indeed the partial sums from group six onward of $p'_j-q'_j$ never exceed $D_5$. Finally
$$
          D_5\le e\left(\tfrac89+
               2\sum_{4\le n<K}(n-1)^3 u_n B_n\right)=e\,\Delta .
$$
The $8/9$ is the exact loss of $W_3$ divided by $e$, and for the other terms $u_n^2-y_n^2\le 2u_n e B_n$. This uses individual estimates only on the support of the triangle. The relation between groups supplies a bound even for tails with no symmetry.

\newpage

# Positive increases and the pivot-free objective

Let $z_n=(y_n-u_n)_+$ for $n\ge4$ and zero for smaller indices, and put $V=\sum n z_n^2$. Since
$$
 (y_n-u_n)_+^2\le y_n^2-u_n^2+2u_n(u_n-y_n)_+ ,
$$
pages 12–14 yield
$$
 V/e\le
  0.02\sum_{4\le n<K}n A_n^2
  +\frac{K\Delta}{(K-1)^3}
  +2\sum_{n\ge K}n u_n B_n=:\mathcal V .
 \tag{6}
$$
Also $Z'=\sum z_n\le0.101$ by page 10 with $e\le0.02$. For the last sum in (6), beyond degree 375, (5) and page 13 give
$$
  (3k)u_{3k}B_{3k}\le\tfrac12 k^{-7/3},\qquad
  \tfrac12\sum_{k>125} k^{-7/3}\le \tfrac{3}{8\cdot625}.
 \tag{7}
$$
For the first inequality use $k/(3k-1)^2\le 1/(2k)$.

Use $G=G_{\lambda_T}$. Its polynomial expansion in the nonnegative sequence has nonnegative coefficients: in particular the quadratic coefficient is $n-\lambda_T(n-1)>0$. Increasing entries except at 3 to their componentwise maxima with $u$, then increasing $x$ to $1/3$, gives
$$
             G(y)\le G(u+z)-(3-2\lambda_T)e/9 .
$$
We keep just the quadratic cost at index three; all the other increases at that index act in the favorable direction. We must now show that the growth from $u$ to $u+z$ is less than $0.2e$.

\newpage

# Linear variation about the triangle

Set $v_i=i(u_i+C_i(u))$. Half the coefficient of $z_i$ in the linear variation of $G$ is
$$
 g_i=v_i+\sum_{j\ge1} v_j u_{i+j}
          +\sum_{j<i}v_j u_{i-j}
          -\lambda_T(i-1)u_i .
$$
This differentiates both factors in each correlation. The sequence vanishes off multiples of three. Since $C_i(u)\le T u_{i+3}$ and $T<0.37$, write
$$
 V_i=i(u_i+0.37u_{i+3}),\qquad
 \sum v_i\le 1+T+T(1+T-3u_3)<1.51 .
$$
On the support of $u$ use the upper expression
$$
   g_i^+=V_i+1.51 u_{i+3}
       +\sum_{j<i} V_j u_{i-j}-0.575(i-1)u_i.
$$
For $i=3k>375$, $g_i\le10 i u_i$. To see this, $V_j\le1.37 j u_j$ and the convolution with $u$ is at most
$$
  1.37\,(i/2)\sum_{j<i} u_j u_{i-j}
       \le 1.37\, i T\,u_{3\lceil k/2\rceil}.
$$
The last $u$ is at most $9 u_i$ since $p_{j+1}/p_j\ge(j/(j+1))^2$ for $j\ge2$ and $(3k-1)/(3\lceil k/2\rceil-1)<9/4$ here.

The linear variation divided by $e$ is therefore at most
$$
   \mathcal L=
   2\sum_{i=6,9,\ldots,375} g_i^+ A_i +20\cdot\frac{3}{8\cdot625}
$$
using the same tail estimate as (7).

\newpage

# The higher variations

Write $\|a\|^2=\sum i |a_i|^2$ and $*$ for ordinary sequence convolution, with no negative indices. We bound the terms beyond first order in $G(u+z)-G(u)$ in units of $V=\|z\|^2$. These estimates also justify expansion by absolute convergence.

The quadratic part of $G$ contributes at most $0.57 V$ since $z$ starts at four. For the cubic part, page 10 gives the remainder
$$
    \sum_k k\,[2(u*z)_k z_k+(z*z)_k(u_k+z_k)].
$$
For each shift by $i$, the norm of the forward shift of $z$ is at most $\sqrt{1+i/4}\|z\|$. Thus the first term is bounded by
$$
     2\left(T+(1+T)/8\right)V<1.083 V .
$$
For the second term involving $u_k$, use $(z*z)_k\le\sum z_i^2\le V/4$ and $\sum_{k\ge8} k u_k=1+T-1-6/45$, giving less than $0.06 V$ when $V>0$. The pure $z$ term is at most $2 Z' V$ as on page 10.

For the quartic term put $B=C(u+z)-C(u)$. Its remainder after subtraction of the linear part is exactly
$$
                \|B\|^2+2\sum n C_n(u) C_n(z).
$$
Since $C_n(z)\le V/4$ and $\sum n C_n(u)\le T(1+T-3u_3)=T^2$, the last term is bounded by $0.069 V$. It remains to handle the norm of the difference, which contains two differently ordered mixed correlations.

\newpage

# Closing the sharp isotropic bound

The terms $\sum_j (u_j+z_j)z_{n+j}$ in $B_n$ have combined norm at most $(T+Z')\sqrt V$ by the shift estimate from page 7. For the other term, Cauchy–Schwarz gives
$$
 \sum_n n\left(\sum_{j\ge4} z_j u_{n+j}\right)^2
 \le V\sum_{k\ge6} u_k^2
                   \sum_{4\le j<k}\frac{k-j}{j}.
$$
The inner sum is at most $k^2/4$, so the right side is at most
$$
              \frac V4\left(\sum_{k\ge6} k u_k\right)^2
                        =T^2 V/4 .
$$
Thus $\|B\|^2\le(0.37+0.101+0.185)^2 V$. Including all the other terms, the factor multiplying $V$ is at most
$$
 0.57+1.083+0.06+0.202+0.069+0.656^2<2.5 .
$$
Using the rational upper sums in (6)–(7) and on page 16, routine **near** gives, with decimals here rounded upward,
$$
 \mathcal L<0.0844,\qquad \mathcal V<0.0316,\qquad
 \mathcal L+2.5\mathcal V<0.2 .
$$
The program checks the last comparison before converting any output to floating point. Since $(3-2\lambda_T)/9>0.2$, this proves $G(y)<G(u)$ whenever $0<e\le0.02$, as required on page 9.

Combining this with page 11, only $e=0$ can give equality. The identification on page 8 proves Theorem 1. In fact we have bounded the energy even before pivot minimization when the pivot is the origin of the normalized map. For the equilateral triangle this origin minimizes the energy.

\newpage

# Enclosing a family of kites

We now use real coefficients and the product (3). Each parameter may range over a closed interval. The routine **coefficients** expands the four factors through degree $N$, multiplying the conjugate pair as the sum of squares of their real and imaginary coefficient polynomials. Thus no branch selection on the unit circle is needed. It checks $D_1=0$, $D_2=-h$ for interval consistency and inserts the known coefficients.

Let $E$ be any upper bound in $[0,1]$ for $1-\sum_{n=2}^N W_n$. By (1) with $s=2$ the omitted part of $d$ is at most $E/N^2$. For $1\le j\le N$ truncate both factors in the sum defining $Y_j$. The error is bounded by
$$
       \left(\frac{E}{[N\max(1,N-j)]^3}\right)^{1/2}.
$$
Indeed in each omitted pair $i,i+j$ the weighted factors have squared sums bounded by 1 and $E$, with $i-1\ge\max(1,N-j)$ and $i+j-1\ge N$.

For the full tail use
$$
   \sum_{j>N} j |Y_j|^2\le D_S:=6\frac{N+1}{N^3} E .
$$
The weighted norm of the tail of $b$ is at most $\sqrt{(N+1)E/N^3}$. The shifted tails in $Y$ multiply that norm bound by at most $1+\sum |b_i|\le1+\sqrt{\sum_{j\ge1}j^{-3}}<\sqrt6$. Here and below a shifted tail always moves higher indices into lower ones.

For $L$, if the product sum ends at $j=N-1$, add an error at most
$$
      N |Y_N|\sqrt{E/N^3}+\sqrt{D_S E}/N .
$$
The first term accounts for $b_{N+1}$ and the second follows by Cauchy–Schwarz for $j>N$. Page 4 now encloses both observables.

\newpage

# Matching both masses exactly

Use target $r=5/8$ and $t=0.54$. With $h=-a$, the two endpoints
$$
                 a=0.3879,\qquad a=0.3880
$$
give values of $r$ strictly below and strictly above the target, respectively. On this entire closed interval $R>0.3135$. The intermediate value theorem and scaling therefore give an exact match. There is no reliance on monotonicity or on rounding an optimized parameter to a nearby decimal.

To exclude all the indicated simpler competitors take $t=1$ for triangles and $t=0$ for rhombi. For each sign of $h$, start from $5/16\le |h|\le5/8$ and bisect an interval unless its image in $r$ excludes $5/8$ or its image in $R$ is strictly below $0.312$. Closed intervals are used on both sides of every subdivision.

\begin{center}
\begin{tabular}{lrrr}
Family & Sign of $h$ & Leaves & Using inertia\\
\hline
Kite witness & $-$ & 1 & 1\\
Rhombus & $-$ & 15 & 2\\
Rhombus & $+$ & 15 & 2\\
Triangle & $-$ & 22 & 2\\
Triangle & $+$ & 56 & 5
\end{tabular}
\end{center}

The table gives the counts from **kite.py**, first with 96 modes and 144 bits, then with 156 modes and 224 bits. Both runs gave the same counts. The endpoint checks for the kite witness are separate.

This proves Theorem 2. The comparison is only with isosceles triangles and rhombi. In particular it would be incorrect to infer that the displayed kite wins even among kites, or that no scalene triangle can do better.

\newpage

# A certificate against the proposed family

A negative answer can use a polynomial $F$ on page 3 with complex rational coefficients. The candidate routine in **kite.py** checks
$$
 \operatorname{Re}\big((D-zD')\overline D\big)>0
                    \qquad(|z|=1)
 \tag{8}
$$
by enclosing this expression on a collection of closed arcs covering the circle. In particular $D$ has no boundary zero.

There is a useful zero-counting precaution. Positivity of the boundary quotient alone would not give positivity inside in the presence of poles. Here the mean of $\operatorname{Re}(1-zD'/D)$ on the circle is one minus the number of zeros of $D$ inside, by the argument principle. Its positivity forces this number to vanish. The minimum principle and the convexity criterion on page 5 now apply. The image of the unit circle itself is strictly convex, with nonzero tangent and total turn $2\pi$.

The program evaluates the finite expressions of page 4, including the mixed moment for a general complex pivot. A certificate uses rational numbers $0\le a\le b<1$ and $s>0$ with
$$
             r_{\rm candidate}\in[a,b],\qquad R_{\rm candidate}>s .
$$
For both signs of $h$ the comparison rectangle is
$$
             |h|\in [a/2,b],\qquad t\in[0,1].
$$
Each cell must have its $r$ range disjoint from $[a,b]$ or satisfy $R<s$ throughout. The program bisects one coordinate at a time. A positive certificate requires both the candidate calculation and the rectangle exclusion in the same run. Failure of any test, insufficient precision, a box limit or a depth cutoff is inconclusive.

\newpage

# Why polynomial witnesses suffice

Suppose a body defeats the entire comparison family at $r_0$, with value $R_0$. Page 7 gives a strict gap. In fact there exists an interval about $r_0$, relative to $[0,1)$, on which every comparison body has value below a common $s<R_0$. Otherwise take a sequence approaching $r_0$ with values tending to at least $R_0$. The parameters lie in a compact subrectangle away from $|h|=1$, so a convergent subsequence would contradict the gap.

Apply the dilation of coefficients $b_n\mapsto \rho^n b_n$ for $0<\rho<1$. This replaces $D(z)$ and $P(z)$ by $D(\rho z)$ and $P(\rho z)$, and gives a strict version of (8). As $\rho$ increases to one, $d$ and the coefficient sequences converge in the norms used on pages 7 and 19. In particular $Y$ converges in the weighted square norm: split a correlation difference into a change of the summable multiplier and a change of the shifted sequence. Cauchy–Schwarz controls the change of $L$, and $H-2|h|$ stays positive in the limit. Thus both observables converge.

For fixed $\rho$ the power series extends across the unit circle. Truncate and then perturb the finitely many coefficients to complex rationals. This preserves the strict condition (8) for sufficiently accurate approximations and keeps the observables within the open gap. This proves that a polynomial with rational data would suffice to disprove the assertion, even if a first counterexample had corners.

One can then choose a rational band and threshold strictly within the gap. The argument does not put a uniform bound on the degree, precision or resources of a successful search. The checker is intended for individual proposals, not as a decision procedure for the universal assertion.

\newpage

# Boundary calculation and controls

The auxiliary program **boundary.py** evaluates the derivative directly on the boundary as the product of four complex powers. It multiplies by $i e^{i\theta}$ to get the boundary velocity with respect to angle. Fourier integration, dropping the small numerical mean and an arbitrary position constant, recovers the contour. This route uses no truncated Taylor expansion of the factors.

For the recovered contour $z$, form the three real traces
$$
           |z|^2,\quad 2\operatorname{Re}z,\quad 2\operatorname{Im}z .
$$
Their positive-frequency Gram matrix with weights $n$ is the real energy matrix divided by $\pi$. Diagonalizing the linear block and taking its Schur complement yields $r$ and $R$ without using the explicit formulas for $L$ and its contribution.

The 131072-node calculation at parameters estimated from a coarser grid gave $R$ about $0.310110$, $0.309741$ and $0.314104$ for the three examples on page 2; $r$ was within $0.000004$ of $5/8$. At zero anisotropy the equilateral output was $0.235084662$. These checks do not supply the strict inequalities on page 20.

A separate check at $b_2=1/5+i/7$, $b_3=1/50+i/40$ and no other coefficients gave $R$ about $0.109435783$ by the trace matrix and by the complex candidate checker. For $b_2=1/3$ alone and for $b_2=i/3$ alone both give $r=0.6$, $R=0.18$ by direct substitution, also recovered by the checker. Wrong inertia, nonconvex and invalid exterior map examples are rejected.

All comparisons use the reduced inertia. A prescribed pivot, added rigid material inertia, circulation, a free surface or a finite container would change the question.

\newpage

# References and scope

- J. Vankerschaver, E. Kanso and J. E. Marsden, [The Geometry and Dynamics of Interacting Rigid Bodies and Point Vortices](https://arxiv.org/abs/0810.1490v1), Eq. (4.4), for the added energy matrix. Only the potential part is needed here.
- O. Glass, C. Lacave, A. Munnier and F. Sueur, [Dynamics of rigid bodies in a two dimensional incompressible perfect fluid](https://arxiv.org/abs/1902.07082v2), Eq. (2.1), for the normal data of translation and rotation. Their container geometry differs from the unbounded setting here.
- J. N. Newman, [Added Moment of Inertia of Two-Dimensional Cylinders](https://doi.org/10.5957/jsr.1979.23.1.1) (1979), on rotation in an unbounded ideal fluid. The abstract describes a square and a circle with symmetric fins.
- A. I. Korotkin, [The Added Masses of Planar Contours Moving in an Ideal Unlimited Fluid](https://doi.org/10.1007/978-1-4020-9432-3_2) (2009).
- M. Chuaqui and B. Osgood, [Best Möbius approximations of convex and concave mappings](https://arxiv.org/abs/2308.03911), Eqs. (1.4)–(1.5) and the Blaschke representation just below. Our $w$ is their $z\omega$.
- M. Chuaqui and C. Pommerenke, [On Schwarz-Christoffel mappings](https://arxiv.org/abs/1207.6143v2), Eq. (1.4) for exterior polygon maps and their convexity criterion.

The question on page 1 is proposed here. The two theorems are partial results offered for review. The first resolves the equal-mass case. The second explains why even two particularly simple families do not suffice. It remains open in this analysis whether the larger family dominates arbitrary convex sections at all positive anisotropies.

