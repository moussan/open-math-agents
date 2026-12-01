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

## Verification

Symbolic differentiation gives zero for the derivative of the first integral after substitution of the ODE. It also gives zero for the ODE residual on the algebraic and positive-mass logarithmic branches. The integral argument proves the converse and behavior at infinity for all real $d$.

The companion [Lean draft](SchwarzschildFirstIntegral.lean) states the pointwise vanishing derivative of the first integral under the ODE hypotheses. Kernel verification is pending.
