# Exterior solutions of the Schwarzschild radial equation

Zurab Silagadze asked how to solve the following equation for arbitrary real $C$, with $W$ asymptotic to $r^2$ at infinity. Fromholz, Poisson and Will obtained it from the vacuum Einstein equations in harmonic coordinates. The radial equation is an ODE. The underlying gauge condition is the curved-spacetime wave equation $\Box_g X^\mu=0$ for each coordinate function. [MathOverflow 185665](https://mathoverflow.net/questions/185665/differential-equation-related-to-the-schwarzschild-metric) · [Fromholz, Poisson and Will, equations (24) and (30)–(33)](https://arxiv.org/abs/1308.0394)

$$
W''-\frac{W'}r=C\frac{W'}{W^2}.
$$

Hill and Magyari published a corrected parametric solution in 2024. The derivation below uses a first integral to classify the solutions near infinity and identifies which one satisfies the stronger additive boundary condition. [Hill (2023)](https://doi.org/10.1007/s00033-023-02140-4) · [Hill and Magyari, correction (2024)](https://doi.org/10.1007/s00033-024-02244-5)

## An algebraic solution for every value of $C$

Choose $x>0$ sufficiently large and set

$$
R(x)=x-\frac{C}{6x^2}, \qquad S(x)=x^2+\frac{C}{3x}, \qquad W(R(x))=S(x).
$$

Since $R'\to1$, this defines a smooth function of $r=R(x)$ on an exterior interval. Three identities verify the equation directly:

$$
S=x^2R',\qquad S'=2R,\qquad R''=-C/x^4.
$$

Indeed, $W'=2R/R'$ and $W''-W'/r=-2RR''/(R')^3=CW'/W^2$. The boundary error is exact:

$$
S(x)-R(x)^2=\frac{2C}{3x}-\frac{C^2}{36x^4}\longrightarrow 0.
$$

For $C\ne0$ this gives an elementary, nonconstant correction to $r^2$.

## Which solutions does the boundary condition select?

Fix $C$. Assume $W$ is a real $C^2$ solution on some interval $(r_0,\infty)$ and $W(r)/r^2\to1$. Two solutions represent the same exterior solution if they agree for all sufficiently large $r$. The exterior solutions are in one-to-one correspondence with $d\in\mathbb R$. Their parameter and asymptotic behavior are

$$
d=\frac{WW'}{2r}-\frac14\left(W'+\frac C W\right)^2,\qquad
W(r)=r^2+d+\frac{2C}{3r}+O(r^{-3}).
$$

Thus $W-r^2\to d$. The additive condition $W-r^2\to0$ selects exactly the algebraic solution above. When $C=0$, the entire normalized family reduces to $W=r^2+d$.

### Recover the parameter from a solution

On a sufficiently large interval, $W>0$. Set $y=W'/r$. The equation gives $y'=Cy/W^2$. The integrating factor shows that $y$ is identically zero or has fixed sign there. Growth of $W$ rules out the zero and negative cases. Since $\int^\infty W^{-2}\,dr$ converges, $y$ has a finite positive limit $L$. Integrating $W'=ry$ gives $W/r^2\to L/2$, so $L=2$.

Change the independent variable to $x=(W'+C/W)/2$. Then $x'=W'/(2r)>0$ and $x/r\to1$. Write $r=R(x)$ and $D=W x'$, with $W$ evaluated at $R(x)$. Differentiation gives

$$
\frac{dD}{dx}=W'+\frac C W=2x,\qquad D=x^2+d.
$$

For the first equality, use $x'=y/2$ and $x''/x'=C/W^2$. It follows that $d$ is the first integral displayed above. Writing $S(x)=W(R(x))$ gives $S=DR'$ and $S'=2R$. The definition of $x$ now yields

$$
2xR'=2R+\frac C D,\qquad
\left(\frac R x\right)'=\frac{C}{2x^2(x^2+d)}.
$$

Integrating with $R/x\to1$ determines the exterior solution:

$$
R(x)=x\left(1-\frac{C}{2}\int_x^\infty\frac{ds}{s^2(s^2+d)}\right),\qquad
S(x)=(x^2+d)R'(x).
$$

### Verify the converse

For any real $d$, take $x$ beyond the zeros of $D=x^2+d$ and sufficiently large that $R,R',S$ are positive. Differentiating $2xR'-2R=C/D$ gives $R''=-C/D^2$, whence $S'=2xR'+DR''=2R$. The same chain-rule calculation used for the algebraic example gives the original ODE. Moreover $x=(W'+C/W)/2$ holds for the constructed solution, so its first integral is exactly $d$.

Expanding the integrand at infinity gives $R=x-C/(6x^2)+O(x^{-4})$ and $R'=1+C/(3x^3)+O(x^{-5})$. Substitution into $S-R^2$ gives the asymptotic formula above. This argument classifies solutions on an exterior interval. Extending a branch inward requires examining where the coordinate change or the equation becomes singular.

## The positive-mass Schwarzschild branch

For $d=-M^2$ with $M>0$, use $x=r_{\mathrm S}-M>M$ on the exterior and evaluate the integral:

$$
R(x)=x+\frac{C}{4M^3}\left[x\log\!\left(\frac{x-M}{x+M}\right)+2M\right].
$$

This agrees with equation (33) of Fromholz, Poisson and Will under $R=r_{\mathrm H}$ and $C=4BM^3$. In particular $W-r^2\to-M^2$, while $W/r^2\to1$. The leading relative condition accommodates an arbitrary positive Schwarzschild mass. The general real parameter $d$ above classifies the scalar ODE; a positive physical mass corresponds specifically to $d=-M^2$. [Harmonic-coordinate solution and normalization](https://arxiv.org/pdf/1308.0394#page=12)

## How far does the exterior branch extend inward?

For the positive-mass family, set $D=x^2-M^2$ with $x>M>0$. The same calculation applies to the algebraic family by setting $M=0$ and taking $x>0$. Starting from infinity, follow the branch with $r=R(x)>0$ and $R'(x)>0$. Its endpoint depends on the sign of $C$.

| Case | Endpoint of the exterior branch | Behavior of $W$ |
| --- | --- | --- |
| $C>0$ | $r=0$ at the unique $x_0>M$ with $R(x_0)=0$ | $W(0^+)=C/(2x_0)>0$ and $W'(0^+)=0$ |
| $C=0$ | $R=x$ reaches $r=M$ at the lower limit $x=M$ | $W=r^2-M^2$ exactly |
| $C<0$ | $r_*=R(x_*)=-C/(2D(x_*))>0$ at the unique $x_*>M$ with $R'(x_*)=0$ | $W(r)=\sqrt{-2C(r-r_*)}+O(r-r_*)$ as $r\downarrow r_*$ |

To see existence and uniqueness of the endpoints, integrate $R''=-C/D^2$ from infinity:

$
R'(x)=1+C\int_x^\infty\frac{ds}{(s^2-M^2)^2}.
$

The integral diverges as $x\downarrow M$. For $C>0$, $R'>1$ everywhere and $R$ runs from $-\infty$ to $+\infty$, as the logarithmic formula shows (or the rational formula for $M=0$). At its zero, $2xR'-2R=C/D$ gives the stated value of $W=DR'$. Also $W'=2r/R'$, so the term $W'/r$ has a finite limit $2/R'(x_0)$. The scalar function continues smoothly in a signed variable through zero, while a positive radial coordinate ends there.

For $C<0$, $R'$ increases strictly from $-\infty$ to $1$. At its zero, $R''(x_*)=-C/D(x_*)^2>0$, so $R$ has a strict minimum. Since $S=DR'$ and $S'=2R$, Taylor expansion at $x_*$ gives

$
\lim_{r\downarrow r_*}\frac{W(r)^2}{r-r_*}
=\frac{2[2r_*]^2}{R''(x_*)}=-2C.
$

The exterior branch has $W>0$. Its derivative $2r/R'$ diverges, ruling out a continuously differentiable extension in $r$ across the minimum.

For $M>0$, the areal radius is $r_{\rm S}=x+M$. Both nonzero-$C$ endpoints occur strictly outside the Schwarzschild horizon $r_{\rm S}=2M$. The same geometry therefore presents three distinct limiting radii in harmonic coordinates as $C$ varies. For $M=0$, the algebraic formula instead gives $x_0=(C/6)^{1/3}$ for $C>0$ and $r_*=\tfrac32(-C/3)^{1/3}$ for $C<0$. [Coordinate transformation, equation (33)](https://arxiv.org/pdf/1308.0394#page=12)

## An implicit formula for the algebraic branch

When $d=0$, let $x$ be the largest real root of $F(X)=X^3-rX^2-C/6$ on the exterior interval above. Then $W=F'(x)=3x^2-2rx$. Indeed, $F(x)=0$ is the equation $r=R(x)$, and at an exterior root $F'(x)=x^2R'(x)>0$. For $C\ge0$ the exterior root is the largest one. For $C<0$ and $r>r_*$ the two positive roots bracket the minimum of $R$, and the larger root lies on the exterior branch. Elimination of $x$ gives an independent algebraic check:

$
12W^3-12r^2W^2-8Cr^3-9C^2=0.
$

The largest-root rule applies to $x$ and keeps the intended branch when using the polynomial in $W$.

## Verification

Symbolic differentiation gives zero for the derivative of the first integral after substitution of the ODE. It also gives zero for the ODE residual on the algebraic and positive-mass logarithmic branches. The integral argument proves the converse and behavior at infinity for all real $d$. Polynomial elimination and substitution each verify the implicit cubic. Symbolic evaluation also gives $-2C$ for the squared leading coefficient at the minimum.

### Lean kernel results

The official Lean web editor accepted both files with Lean 4.37.0-rc1 and its latest Mathlib. All nine theorem audits printed only `propext`, `Classical.choice`, and `Quot.sound`.

| File | What Lean checked |
| --- | --- |
| [SchwarzschildFirstIntegral.lean](SchwarzschildFirstIntegral.lean) | The first integral has derivative zero wherever the ODE and its nonzero-denominator hypotheses hold. |
| [SchwarzschildParametric.lean](SchwarzschildParametric.lean) | For every real $C$, eight theorems establish the derivatives of $R$ and $S$, the radial ODE in the parameter $x$ where $x,R,R'$ are nonzero, the exact boundary error, and $S(x)-R(x)^2\to0$ as $x\to+\infty$. |

The written proof uses invertibility of $R$ near infinity to turn the parametric identities into a solution $W(r)$. The inverse construction and uniqueness in the full exterior family are still to be formalized.

The [repository check](../../.github/workflows/check-schwarzschild.yml) targets Lean 4.33.1 and the catalogue's pinned Mathlib commit. [GitHub recorded that the runner did not start](https://github.com/moussan/open-math-agents/actions/runs/46755643795). An exact-version kernel check is still pending.
