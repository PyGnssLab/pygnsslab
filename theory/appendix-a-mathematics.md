# A. Mathematical toolbox

This appendix contains the mathematics that the book uses and that goes beyond what most people remember from school. It is not a mathematics course. For every tool it says what it is good for, shows
where it comes from, and gives a small example that you can do on paper.

You can read it from beginning to end, or open it when a chapter refers to it. Chapters 1 to 3 need sections A.1 to A.11 and A.13 to A.15; from chapter 4 on the rest is used as well. At the end there are questions with answers with which you can test yourself.

## A.1 Letters, sums and angles

### Greek letters

Scientists run out of letters quickly. These Greek ones appear in the book:

| letter | name | letter | name | letter | name |
|---|---|---|---|---|---|
| $\alpha$ | alpha | $\lambda, \Lambda$ | lambda | $\tau$ | tau |
| $\beta$ | beta | $\mu$ | mu | $\varphi, \phi, \Phi$ | phi |
| $\gamma$ | gamma | $\nu$ | nu | $\chi$ | chi |
| $\delta, \Delta$ | delta | $\pi, \Pi$ | pi | $\psi$ | psi |
| $\varepsilon, \epsilon$ | epsilon | $\rho$ | rho | $\omega, \Omega$ | omega |
| $\theta$ | theta | $\sigma, \Sigma$ | sigma | $\nabla$ | nabla (not a Greek letter) |

$\Delta x$ is one symbol, "a change of $x$", not a product.

### Sums and products

The large sigma means "add up": the index below it runs from the lower to the upper limit.

```math
\sum_{i=1}^{4} x_i = x_1 + x_2 + x_3 + x_4, \qquad \prod_{i=1}^{3} p_i = p_1\,p_2\,p_3 . \tag{A.1}
```

A factor that does not depend on the index can be taken out of a sum, and a sum of sums can be split: $\sum (a x_i + y_i) = a\sum x_i + \sum y_i$. The sum of the squares is not the square of the sum.

### Angles in radians

An angle in **radians** is the length of the arc divided by the radius. A full circle is $2\pi$, so

```math
1\ \text{rad} = \frac{180^\circ}{\pi} = 57.296^\circ = 206\,265'' . \tag{A.2}
```

($1^\circ = 60' = 3600''$; a thousandth of a second of arc is a mas.) Radians have two advantages. An arc is angle times radius, without a factor: one second of arc on the Earth is $6\thinspace 371\thinspace 000/206\thinspace 265 = 30.9$ m. And for small angles

```math
\sin\theta \approx \theta, \qquad \tan\theta\approx\theta, \qquad \cos\theta\approx 1-\tfrac{\theta^2}{2} . \tag{A.3}
```

For $1^\circ = 0.017453$ rad the sine is 0.017452. All formulas of calculus hold for radians only, and all functions of Python expect them.

The function $\mathrm{atan2}(y, x)$ gives the angle of the point $(x, y)$ from the x axis in the range from $-\pi$ to $\pi$. The ordinary arctangent of $y/x$ cannot distinguish $(1, 1)$ from $(-1, -1)$.

### Exponential function and logarithm

$e^x$ (also written $\exp x$) with $e = 2.71828$ is the function that is its own derivative. $\ln$ is its inverse: $\ln e^x = x$. The rules are $e^{a+b} = e^ae^b$ and $\ln(ab) = \ln a+\ln b$. For small $x$: $e^x\approx1+x$ and $\ln(1+x)\approx x$.

## A.2 Vectors

A **vector** is a list of numbers, written as a column. A position in space is a vector with three components, and so is the list of 1000 observations, with 1000 components. Vectors of the same length are added component by component, and a number multiplies every component:

```math
\begin{pmatrix}3\\4\\0\end{pmatrix} + 2\begin{pmatrix}1\\0\\-1\end{pmatrix} = \begin{pmatrix}5\\4\\-2\end{pmatrix} .
```

The vector *from* A *to* B is the position of B minus the position of A.

### Length and dot product

The **length** follows from Pythagoras' theorem, applied twice in space:

```math
\lVert\mathbf a\rVert = \sqrt{a_1^2+a_2^2+a_3^2} . \tag{A.4}
```

$(3, 4, 0)$ has the length 5. A vector divided by its length is a **unit vector**. It has the length one and describes a direction: $(0.6, 0.8, 0)$.

The **dot product** of two vectors is a number:

```math
\mathbf a\cdot\mathbf b = a_1b_1+a_2b_2+a_3b_3 . \tag{A.5}
```

Its meaning comes from the law of cosines. For the triangle with the sides $\mathbf a$, $\mathbf b$ and $\mathbf a-\mathbf b$ and the angle $\gamma$ between $\mathbf a$ and $\mathbf b$, it says $\lVert\mathbf a-\mathbf b\rVert^2 = \lVert\mathbf a\rVert^2+\lVert\mathbf b\rVert^2-2\lVert\mathbf a\rVert\lVert\mathbf b\rVert\cos\gamma$. If we calculate the left side with components, we get $\lVert\mathbf a\rVert^2+\lVert\mathbf b\rVert^2-2\mathbf a\cdot\mathbf b$. Comparing the two,

```math
\mathbf a\cdot\mathbf b = \lVert\mathbf a\rVert\,\lVert\mathbf b\rVert\cos\gamma . \tag{A.6}
```

We use this in three ways. Two vectors are perpendicular if their dot product is zero. The angle between two directions follows from $\cos\gamma$. And if $\mathbf u$ is a unit vector, $\mathbf a\cdot\mathbf u$ is the **component of $\mathbf a$ in the direction $\mathbf u$**, the length of its shadow on that direction. If the receiver moves by $\mathbf a$ and the satellite is in the direction $\mathbf u$, the distance to it shrinks by $\mathbf a\cdot\mathbf u$.

### Cross product

The **cross product** exists only in three dimensions. It is a vector:

```math
\mathbf a\times\mathbf b = \begin{pmatrix}a_2b_3-a_3b_2\\a_3b_1-a_1b_3\\a_1b_2-a_2b_1\end{pmatrix} . \tag{A.7}
```

It is perpendicular to both factors. You can verify it by the dot product: $a_1(a_2b_3-a_3b_2)+a_2(a_3b_1-a_1b_3)+a_3(a_1b_2-a_2b_1) = 0$, because every term appears twice with opposite signs. Its length is $\lVert\mathbf a\rVert\lVert\mathbf b\rVert\sin\gamma$, the area of the parallelogram of the two vectors. The direction follows the
right hand: thumb along $\mathbf a$, index finger along $\mathbf b$, middle finger along the product. Changing the order changes the sign. Example: $(1, 0, 0)\times(0, 1, 0) = (0, 0, 1)$, east times north is up.

## A.3 Matrices

A **matrix** is a rectangular table of numbers. $\mathbf A$ with $m$ rows and $n$ columns is an $m\times n$ matrix; $a_{ij}$ is the element in row $i$ and column $j$. A matrix is a machine that makes a vector with $m$ components from one with $n$ components:

```math
(\mathbf A\mathbf x)_i = \sum_{j=1}^{n}a_{ij}x_j . \tag{A.8}
```

Each component of the result is the dot product of a row with $\mathbf x$. Example:

```math
\begin{pmatrix}1&2\\0&1\\3&-1\end{pmatrix}\begin{pmatrix}4\\5\end{pmatrix} = \begin{pmatrix}14\\5\\7\end{pmatrix} .
```

There is a second way to see the same: the result is a mixture of the columns, here 4 times the first plus 5 times the second. Both views are useful.

**Why matrices?** A system of 1000 linear equations is $\mathbf A\mathbf x = \mathbf y$, one short line. We can calculate with it as with numbers, if we respect a few rules.

**Product.** $\mathbf A\mathbf B$ is the machine that first applies $\mathbf B$ and then $\mathbf A$. The element $(i, j)$ is the dot product of row $i$ of $\mathbf A$ with column $j$ of $\mathbf B$. The number of columns of $\mathbf A$ must be the number of rows of $\mathbf B$. In general $\mathbf A\mathbf B\ne\mathbf B\mathbf A$: turning right and then walking ten steps is not the same as walking first.

**Transpose.** $\mathbf A^\top$ has the rows of $\mathbf A$ as columns. With it the dot product is $\mathbf a^\top\mathbf b$. For products the order is reversed:

```math
(\mathbf A\mathbf B)^\top = \mathbf B^\top\mathbf A^\top . \tag{A.9}
```

The reason: element $(i,j)$ of the left side is row $j$ of $\mathbf A$ times column $i$ of $\mathbf B$, and that is also row $i$ of $\mathbf B^\top$ times column $j$ of $\mathbf A^\top$. A matrix with $\mathbf A^\top=\mathbf A$ is **symmetric**. $\mathbf A^\top\mathbf A$ is always symmetric.

**Identity.** $\mathbf I$ has ones on the diagonal and zeros elsewhere. It changes nothing: $\mathbf I\mathbf x=\mathbf x$.

**Trace.** The sum of the diagonal elements of a square matrix, $\mathrm{tr}(\mathbf A)=\sum a_{ii}$. An important rule is that factors may be exchanged under the trace, $\mathrm{tr}(\mathbf A\mathbf B) = \mathrm{tr}(\mathbf B\mathbf A)$, because both are $\sum_{i,j}a_{ij}b_{ji}$.

**Outer product.** A column times a row, $\mathbf a\mathbf b^\top$, is a matrix with the elements $a_ib_j$. The covariance matrices below are averages of such products.

## A.4 Systems of linear equations and the inverse

### Elimination

Three equations with three unknowns are solved by removing one unknown after another. Example:

```math
\begin{aligned}
2x + y + z &= 7\\
4x + 3y + z &= 13\\
2x + 2y + 3z &= 15
\end{aligned}
```

Subtract 2 times the first from the second, and the first from the third: $y - z = -1$ and $y + 2z = 8$. Subtract these from each other: $3z=9$. Now go backwards: $z=3$, $y=2$, $x=1$. A computer does exactly this for a hundred unknowns; for $n$ unknowns it needs about $n^3/3$ multiplications.

### The inverse

The **inverse** $\mathbf A^{-1}$ of a square matrix is the matrix that undoes $\mathbf A$: $\mathbf A^{-1}\mathbf A=\mathbf I$. With it the solution of $\mathbf A\mathbf x=\mathbf y$ is $\mathbf x=\mathbf A^{-1}\mathbf y$. For $2\times2$ matrices there is a formula worth remembering:

```math
\begin{pmatrix}a&b\\c&d\end{pmatrix}^{-1} = \frac{1}{ad-bc}\begin{pmatrix}d&-b\\-c&a\end{pmatrix} . \tag{A.10}
```

Multiply it out to check. The number $ad-bc$ is the **determinant**. Geometrically it is the factor by which the matrix changes areas (in three dimensions, volumes). For products, $(\mathbf A\mathbf B)^{-1}=\mathbf B^{-1}\mathbf A^{-1}$: take off the shoes first, then the socks.

If the determinant is zero, there is no inverse. The matrix is **singular**: it presses the plane onto a line, and nobody can say where on the plane a point came from. For equations this means that one of them is a combination of the others and contains no new information. The number of really independent equations is the **rank** of the matrix. In chapter 1,
the road with both transmitters at the same end led to a matrix with the two equal rows $(1, 1)$ and $(1, 1)$ and the determinant 0.

## A.5 Rotation matrices

Take a point with the coordinates $(x, y)$, and rotate the *coordinate axes* by the angle $\theta$ counter-clockwise. What are the coordinates in the new axes? The new x axis has the direction $(\cos\theta,\sin\theta)$, the new y axis $(-\sin\theta,\cos\theta)$. The new coordinates are the components in these directions, that is, dot products:

```math
\begin{pmatrix}x'\\y'\end{pmatrix} = \begin{pmatrix}\cos\theta&\sin\theta\\-\sin\theta&\cos\theta\end{pmatrix}\begin{pmatrix}x\\y\end{pmatrix} . \tag{A.11}
```

If instead the axes stay and the *point* is rotated counter-clockwise by $\theta$, the signs of the sines are the opposite ones. Always ask which of the two is meant.

In space, a rotation about the third axis leaves $z$ alone, so the matrix gets a third row and column $(0, 0, 1)$. By exchanging the axes cyclically (1 to 2, 2 to 3, 3 to 1) we get the three elementary matrices $\mathbf R_1$, $\mathbf R_2$, $\mathbf R_3$ of equation (3.17) in [chapter 3](03-coordinates.md).

The rows of a rotation matrix are unit vectors that are perpendicular to each other. So $\mathbf R\mathbf R^\top$ contains the dot products of the rows, ones on the diagonal and zeros elsewhere:

```math
\mathbf R\,\mathbf R^\top=\mathbf I \quad\Rightarrow\quad \mathbf R^{-1}=\mathbf R^\top . \tag{A.12}
```

Such a matrix is called **orthogonal**. It leaves lengths unchanged, because $\lVert\mathbf R\mathbf x\rVert^2 = \mathbf x^\top\mathbf R^\top\mathbf R\mathbf x = \mathbf x^\top\mathbf x$.

## A.6 Quadratic forms and positive definite matrices

For a symmetric matrix $\mathbf M$, the number

```math
q(\mathbf x) = \mathbf x^\top\mathbf M\,\mathbf x = \sum_{i,j}m_{ij}x_ix_j \tag{A.13}
```

is called a **quadratic form**. If $\mathbf M$ has the rows $(2, 1)$ and $(1, 3)$, it is $2x_1^2+2x_1x_2+3x_2^2$. The weighted sum of squared residuals in least squares is of this kind.

$\mathbf M$ is **positive definite** if $\mathbf x^\top\mathbf M\mathbf x>0$ for every vector except zero. It is the matrix version of a positive number. The example is positive definite, because $2x_1^2+2x_1x_2+3x_2^2=(x_1+x_2)^2+x_1^2+2x_2^2$. Two facts matter:

* $\mathbf A^\top\mathbf A$ is positive definite if the columns of $\mathbf A$ are independent, since $\mathbf x^\top\mathbf A^\top\mathbf A\mathbf x=\lVert\mathbf A\mathbf x\rVert^2$, which is zero only for $\mathbf A\mathbf x=\mathbf 0$.
* A covariance matrix is positive definite (or at least never negative), because $\mathbf b^\top\mathbf Q\mathbf b$ is the variance of $\mathbf b^\top\mathbf x$, as section A.15 shows, and a variance cannot be negative. If a computed covariance matrix has a negative diagonal element, something went wrong.

## A.7 Triangular decompositions: Cholesky and LDL

A triangular system is solved at once by substitution, as at the end of the elimination. It is therefore useful to write a matrix as a product of triangular ones. For a positive definite matrix $\mathbf M$ there is exactly one lower triangular matrix $\mathbf G$ with a positive diagonal such that

```math
\mathbf M=\mathbf G\,\mathbf G^\top . \tag{A.14}
```

This is the **Cholesky decomposition** ([Koch, 1999][koch-1999]), a kind of square root. We find $\mathbf G$ by multiplying out and comparing:

```math
\begin{pmatrix}g_{11}&0\\g_{21}&g_{22}\end{pmatrix}\begin{pmatrix}g_{11}&g_{21}\\0&g_{22}\end{pmatrix}
=\begin{pmatrix}g_{11}^2&g_{11}g_{21}\\g_{11}g_{21}&g_{21}^2+g_{22}^2\end{pmatrix}
=\begin{pmatrix}4&2\\2&10\end{pmatrix} .
```

From the top left, $g_{11}=2$; then $g_{21}=2/2=1$; then $g_{22}=\sqrt{10-1}=3$. For larger matrices one continues in the same way, column by column:

```math
g_{jj}=\sqrt{m_{jj}-\sum_{k<j}g_{jk}^2}, \qquad g_{ij}=\frac{1}{g_{jj}}\left(m_{ij}-\sum_{k<j}g_{ik}g_{jk}\right)\quad(i>j) . \tag{A.15}
```

If a number under the root is not positive, the matrix is not positive definite. This is the usual test.

What is it good for? First, solving: $\mathbf G\mathbf G^\top\mathbf x=\mathbf y$ is solved in two steps, $\mathbf G\mathbf z=\mathbf y$ forwards and $\mathbf G^\top\mathbf x=\mathbf z$ backwards. Second, simulation: if $\mathbf z$ is a vector of independent random numbers with the variance 1, then $\mathbf G\mathbf z$ has the covariance matrix $\mathbf M$. Third, the reverse: multiplying correlated observations by $\mathbf G^{-1}$ makes them independent.

The square roots can be avoided. Take the diagonal out of $\mathbf G$: with ones on the diagonal of $\mathbf L$ and a diagonal matrix $\mathbf D$,

```math
\mathbf M=\mathbf L\,\mathbf D\,\mathbf L^\top, \qquad
\begin{pmatrix}4&2\\2&10\end{pmatrix}=\begin{pmatrix}1&0\\0.5&1\end{pmatrix}\begin{pmatrix}4&0\\0&9\end{pmatrix}\begin{pmatrix}1&0.5\\0&1\end{pmatrix} . \tag{A.16}
```

If $\mathbf M$ is a covariance matrix, the numbers in $\mathbf D$ have a meaning: 4 is the variance of the first quantity, and 9 is the variance that the second one still has when the first one is known. They are **conditional variances**. The second quantity had the variance 10, and the knowledge of the first reduced it to 9. One can also start at the lower right corner and write $\mathbf M=\mathbf L^\top\mathbf D\mathbf L$; then the last quantity comes first. This variant is the
heart of the search for integers in [chapter 17](17-integer-ambiguities.md).

## A.8 Eigenvalues and eigenvectors

A symmetric matrix stretches space by different factors in different directions. The directions that are only stretched and not turned are the **eigenvectors** $\mathbf e$, the factors are the **eigenvalues** $\kappa$:

```math
\mathbf M\,\mathbf e=\kappa\,\mathbf e . \tag{A.17}
```

A symmetric $n\times n$ matrix has $n$ real eigenvalues and $n$ eigenvectors perpendicular to each other. To find the eigenvalues, write $(\mathbf M-\kappa\mathbf I)\mathbf e=\mathbf 0$. A solution other than zero exists only if the matrix in brackets is singular, so its determinant must be zero. For the matrix with the rows $(2, 1)$ and $(1, 2)$:

```math
(2-\kappa)^2-1=0 \quad\Rightarrow\quad \kappa=3 \ \text{or}\ \kappa=1 .
```

For $\kappa=3$ the equation $-e_1+e_2=0$ gives the direction $(1, 1)$, for $\kappa=1$ the direction $(1, -1)$. For a covariance matrix the eigenvectors are the axes of the error ellipse, and the eigenvalues are the variances along them ([chapter 3](03-coordinates.md)).

Some facts, which follow by writing $\mathbf M=\mathbf E\mathrm{diag}(\kappa_1,\dots,\kappa_n)\mathbf E^\top$ with the eigenvectors as columns of the orthogonal matrix $\mathbf E$: the trace is the sum of the eigenvalues, the determinant is their product, and the matrix is positive definite exactly if all of them are positive. The ratio of the largest to the smallest eigenvalue, the **condition number**, tells how sensitive the solution of an equation is. If it is $10^8$, up to eight digits can be lost.

```python
import numpy as np

M = np.array([[4.0, 2.0], [2.0, 10.0]])
G = np.linalg.cholesky(M)
D = np.diag(np.diag(G) ** 2)
L = G / np.diag(G)
print("Cholesky factor:", G.tolist())
print("L:", L.tolist(), "  D:", np.diag(D).tolist())
print("L D L^T gives M again:", np.allclose(L @ D @ L.T, M))
values, vectors = np.linalg.eigh(M)
print("eigenvalues:", values.round(4))
print("sum", values.sum().round(6), "= trace", np.trace(M))
print("product", values.prod().round(6), "= determinant", round(np.linalg.det(M), 6))
```

```text
Cholesky factor: [[2.0, 0.0], [1.0, 3.0]]
L: [[1.0, 0.0], [0.5, 1.0]]   D: [4.0, 9.0]
L D L^T gives M again: True
eigenvalues: [ 3.3944 10.6056]
sum 14.0 = trace 14.0
product 36.0 = determinant 36.0
```

## A.9 Derivatives

### One variable

The derivative $f'(x)=\frac{df}{dx}$ is the slope of the function at $x$: how much $f$ changes per unit of $x$ for a very small change,

```math
f'(x)=\lim_{h\to0}\frac{f(x+h)-f(x)}{h} . \tag{A.18}
```

These rules cover nearly everything in the book:

| function | derivative | function | derivative |
|---|---|---|---|
| $x^n$ | $n x^{n-1}$ | $\sin x$ | $\cos x$ |
| $\sqrt x$ | $\tfrac{1}{2\sqrt x}$ | $\cos x$ | $-\sin x$ |
| $1/x$ | $-1/x^2$ | $\tan x$ | $1/\cos^2x$ |
| $e^x$ | $e^x$ | $\arctan x$ | $1/(1+x^2)$ |
| $\ln x$ | $1/x$ | $a f+b g$ | $a f'+b g'$ |
| $f\cdot g$ (product) | $f'g+fg'$ | $f(g(x))$ (chain) | $f'(g(x)) g'(x)$ |

The chain rule in words: outer derivative times inner derivative. For $\sqrt{1+x^2}$ the outer function is the root, the inner one $1+x^2$, so the derivative is $\frac{1}{2\sqrt{1+x^2}}\cdot2x$.

### Several variables

A function of several variables has a slope in every direction. The **partial derivative** $\partial f/\partial x$ is the slope when only $x$ changes and all other variables are kept fixed. You calculate it as if the others were constants. The vector of all partial derivatives is the **gradient**:

```math
\nabla f=\begin{pmatrix}\partial f/\partial x\\\partial f/\partial y\end{pmatrix}, \qquad df=\frac{\partial f}{\partial x}dx+\frac{\partial f}{\partial y}dy=\nabla f\cdot d\mathbf x . \tag{A.19}
```

The second equation, the total differential, says that for a small step the changes add up. Because it is a dot product, the change is largest if the step goes in the direction of the gradient, and zero if it is perpendicular to it. The gradient points uphill, and it is **perpendicular to the lines of equal height**. Chapter 3 uses this for the normal of the ellipsoid.

If there are several functions $f_1,\dots,f_m$ of several variables, their gradients are written as the rows of a matrix, the **Jacobian matrix**

```math
\mathbf J=\frac{\partial\mathbf f}{\partial\mathbf x}, \qquad J_{ij}=\frac{\partial f_i}{\partial x_j}, \qquad d\mathbf f=\mathbf J\,d\mathbf x . \tag{A.20}
```

The design matrix $\mathbf A$ of a positioning problem is a Jacobian matrix.

**The derivative of a distance.** For $\rho=\lVert\mathbf r^s-\mathbf r\rVert$ the chain rule gives (compare equation (1.9) in [chapter 1](01-the-idea.md))

```math
\frac{\partial\rho}{\partial\mathbf r}=-\frac{(\mathbf r^s-\mathbf r)^\top}{\rho}=-\mathbf u^\top . \tag{A.21}
```

**Derivatives of matrix expressions.** For a constant vector $\mathbf b$ and a constant symmetric matrix $\mathbf M$, the gradients are

```math
\nabla(\mathbf b^\top\mathbf x)=\mathbf b, \qquad \nabla(\mathbf x^\top\mathbf M\,\mathbf x)=2\,\mathbf M\,\mathbf x . \tag{A.22}
```

They look like the derivatives of $bx$ and $mx^2$. To prove the second one, differentiate $\sum_{i,j}m_{ij}x_ix_j$ with respect to $x_k$. The product rule gives $\sum_jm_{kj}x_j+\sum_im_{ik}x_i$, and because of the symmetry both sums are the component $k$ of $\mathbf M\mathbf x$.

### Derivatives with the computer

If a formula is complicated, one can calculate the slope from two neighbouring points. The symmetric version, the **central difference**, is much better than (A.18) with a finite $h$:

```math
f'(x)\approx\frac{f(x+h)-f(x-h)}{2h}, \qquad \text{error}\approx\frac{h^2}{6}f'''(x) . \tag{A.23}
```

Where the error comes from is shown in the next section. This is also the best way to check a derivative that you have calculated by hand.

## A.10 Taylor series: replacing a curve by something simple

Near a point $x_0$ a smooth function can be approximated by a polynomial that has the same value and the same derivatives there. We look for $f(x_0+h)=c_0+c_1h+c_2h^2+c_3h^3+\dots$ With $h=0$ we get $c_0=f(x_0)$. We differentiate once and set $h=0$: $c_1=f'(x_0)$. Twice: $2c_2=f''(x_0)$. Three times: $6c_3=f'''(x_0)$. So

```math
f(x_0+h)=f(x_0)+f'(x_0)\,h+\tfrac12f''(x_0)\,h^2+\tfrac16f'''(x_0)\,h^3+\dots \tag{A.24}
```

This is the **Taylor series**. The approximations that we use for small $x$ all come from it:

```math
\frac{1}{1+x}\approx1-x, \qquad \sqrt{1+x}\approx1+\frac x2, \qquad (1+x)^n\approx1+nx . \tag{A.25}
```

**Linearisation** means to stop after the second term. The error is about $\frac12f''h^2$: half the step means a quarter of the error. For several variables the same holds with the Jacobian matrix,

```math
\mathbf f(\mathbf x_0+\Delta\mathbf x)\approx\mathbf f(\mathbf x_0)+\mathbf J\,\Delta\mathbf x . \tag{A.26}
```

*How large is the error for a distance?* If the receiver is moved by $d$ at right angles to the direction of the satellite, the distance changes from $\rho$ to $\sqrt{\rho^2+d^2}\approx\rho+\frac{d^2}{2\rho}$. The linear formula says that it does not change. For $\rho=20\thinspace 000$ km and $d=100$ m the error is 0.25 mm, for $d=10$ km it is 2.5 m. So the approximate position must be good to about 100 m, otherwise one repeats the calculation.

*The central difference.* Write (A.24) for $+h$ and $-h$ and subtract. The even terms cancel, and $f(x_0+h)-f(x_0-h)=2f'h+\frac{2}{6}f'''h^3+\dots$ Division by $2h$ gives (A.23).

## A.11 Newton's method

We look for a number $x$ with $f(x)=0$, for a function that cannot be solved directly. Start with a guess $x_0$, replace the function by its tangent, and find where the tangent crosses zero: $f(x_0)+f'(x_0)\Delta x=0$. This gives the next guess, and so on:

```math
x_{k+1}=x_k-\frac{f(x_k)}{f'(x_k)} . \tag{A.27}
```

![The function x squared minus 2 with the tangents of two Newton steps](figures/chA-newton.svg)

*Newton's method for the square root of 2, the zero of $x^2-2$. The tangent at the guess 3 leads to 1.83, the tangent there to 1.46.*

**Example.** $\sqrt2$ is the zero of $f(x)=x^2-2$. With $f'=2x$ the rule becomes $x_{k+1}=\frac12\left(x_k+\frac{2}{x_k}\right)$. From $x_0=1.5$: 1.416 667, 1.414 215 7, 1.414 213 562 4. The number of correct digits doubles with every step.

**Why does it double?** Let $z$ be the zero and $\delta_k=x_k-z$ the error. The Taylor series at $x_k$ gives $0=f(z)=f(x_k)-f'(x_k)\delta_k+\frac12f''\delta_k^2$. Divide by $f'(x_k)$ and use (A.27):

```math
\delta_{k+1}=\delta_k-\frac{f(x_k)}{f'(x_k)}=\frac{f''}{2f'}\,\delta_k^2 . \tag{A.28}
```

The new error is proportional to the square of the old one: from $10^{-3}$ to $10^{-6}$ to $10^{-12}$. The condition is a sufficiently good start.

For several equations, $\mathbf f(\mathbf x)=\mathbf y$, the division becomes the solution of a linear system: $\mathbf J\Delta\mathbf x=\mathbf y-\mathbf f(\mathbf x_k)$. This is the method of section 1.5. If there are more equations than unknowns, the linear system is solved by least squares; this variant is called the **Gauss-Newton method** ([chapter 4](04-least-squares.md)).

## A.12 The smallest value, with and without a condition

At the bottom of a valley the ground is level. So at a minimum of a function all partial derivatives are zero, $\nabla f=\mathbf 0$. For $f=\frac12\mathbf x^\top\mathbf M\mathbf x-\mathbf b^\top\mathbf x$ with a positive definite $\mathbf M$, equation (A.22) gives $\mathbf M\mathbf x=\mathbf b$, a linear system. This is why least squares leads to linear equations.

Sometimes the minimum has to satisfy a condition $g(\mathbf x)=0$, for example "the sum of the weights is one". Then we may move only along the line $g=0$. At the solution, the slope of $f$ along this line is zero, so the gradient of $f$ is perpendicular to the line. The gradient of $g$ is perpendicular to it as well. Hence the two gradients are parallel:

```math
\nabla f=k\,\nabla g . \tag{A.29}
```

The unknown factor $k$ is the **Lagrange multiplier**. The equation says the same as "the function $f-kg$ has a zero gradient". With several conditions there are several multipliers.

**Example.** Which two numbers with the sum 10 have the smallest sum of squares? $f=x^2+y^2$, $g=x+y-10$. The condition $\nabla f=k\nabla g$ is $2x=k$, $2y=k$, so $x=y$, and the condition gives $x=y=5$.

## A.13 Integrals

The integral is a sum of very many very small parts. If $v(t)$ is a velocity, then $v dt$ is the distance during the short time $dt$, and

```math
\int_{t_0}^{t_1}v(t)\,dt \tag{A.30}
```

is the whole distance: the area under the curve of $v$. Integration is the reverse of differentiation: if $F'=f$, then $\int_a^bf dx=F(b)-F(a)$. So the table of derivatives, read backwards, is a table of integrals. $\int x^ndx=\frac{x^{n+1}}{n+1}$, $\int\frac{dx}{x^2}=-\frac1x$, $\int e^{ax}dx=\frac1ae^{ax}$, $\int\cos(at)dt=\frac1a\sin(at)$.

If no such function is known, one adds up. The **trapezoidal rule** replaces the curve by straight pieces between the points $x_0,x_1,\dots$: $\int f dx\approx\sum\frac{f_i+f_{i+1}}{2}(x_{i+1}-x_i)$.

## A.14 Random numbers

### Mean and variance

Measure a distance a hundred times, and you get a hundred slightly different numbers. We cannot predict the next one, but we can say something about the set of all possible ones. A **random variable** $x$ is described by a probability density $p(x)$ ([Koch, 1999][koch-1999]): the probability of a value between $a$ and $b$ is $\int_a^bp(x)dx$.

The **expectation** $\mathrm{E}(x)$ is the mean over all possible values. The **variance** is the mean squared deviation from it, and its square root is the **standard deviation** $\sigma$:

```math
\mu=\mathrm{E}(x), \qquad \sigma^2=\mathrm{E}\left((x-\mu)^2\right)=\mathrm{E}(x^2)-\mu^2 . \tag{A.31}
```

(The last form follows by multiplying out: $\mathrm{E}(x^2)-2\mu\mathrm{E}(x)+\mu^2$.) The standard deviation has the unit of the measurement and tells about how large a typical deviation is.

From $n$ measurements we can only estimate these numbers:

```math
\bar x=\frac1n\sum_{i=1}^nx_i, \qquad s^2=\frac{1}{n-1}\sum_{i=1}^n(x_i-\bar x)^2 . \tag{A.32}
```

Why $n-1$? The deviations are taken from the mean of the same data, which adapts itself to them, so they are a little too small. With one measurement the deviation is zero and says nothing at all, $0/0$. In general the divisor is the number of measurements minus the number of quantities estimated from them.

### The normal distribution

Sums of many small independent errors follow nearly always the same bell-shaped curve, whatever the single errors look like (central limit theorem, not derived here). It is the **normal distribution**:

```math
p(x)=\frac{1}{\sigma\sqrt{2\pi}}\exp\left(-\frac{(x-\mu)^2}{2\sigma^2}\right) . \tag{A.33}
```

![The normal distribution with the shares of values inside one, two and three standard deviations](figures/chA-normal.svg)

*The normal distribution. 68.3 % of the values lie within one standard deviation of the mean, 95.4 % within two, 99.73 % within three.*

The probability of a value below $x$ for $\mu=0$, $\sigma=1$ is called $\Phi(x)$. It has no simple formula, but every computer has the closely related **error function** erf:

```math
P(\lvert x\rvert<k\sigma)=2\Phi(k)-1=\mathrm{erf}\left(\frac{k}{\sqrt2}\right) . \tag{A.34}
```

| $k$ | 1 | 1.96 | 2 | 2.58 | 3 | 4 |
|---|---:|---:|---:|---:|---:|---:|
| inside $\pm k\sigma$ | 68.3 % | 95.0 % | 95.4 % | 99.0 % | 99.73 % | 99.994 % |

So among 300 good measurements about one is off by more than $3\sigma$. Real measurements have more outliers than this. The errors of multipath are not normally distributed at all.

### Covariance and correlation

Two random quantities can vary together. The estimated height and the estimated clock error of a receiver are an example: if one is too large, so is usually the other. The **covariance** measures it:

```math
\sigma_{xy}=\mathrm{E}\left((x-\mu_x)(y-\mu_y)\right), \qquad r_{xy}=\frac{\sigma_{xy}}{\sigma_x\sigma_y} . \tag{A.35}
```

If both deviate mostly in the same direction, the products are positive. The **correlation coefficient** $r$ has no unit and lies between $-1$ and $1$. Independent quantities have the covariance zero.

![Three clouds of points with the correlations 0, 0.8 and minus 0.95](figures/chA-correlation.svg)

*Simulated: pairs of random numbers with the standard deviation 1 and three different correlations.*

For a vector $\mathbf x$ of random variables all variances and covariances form the **covariance matrix**

```math
\mathbf Q_x=\mathrm{E}\left((\mathbf x-\boldsymbol\mu)(\mathbf x-\boldsymbol\mu)^\top\right) . \tag{A.36}
```

Its diagonal contains the variances. It is symmetric, because $\sigma_{xy}=\sigma_{yx}$.

## A.15 Propagation of covariances

This is the most used formula of the book ([Ghilani, 2017][ghilani-2017], chapter 6). Let $\mathbf z=\mathbf B\mathbf x+\mathbf b$ be calculated from random quantities $\mathbf x$ with the covariance matrix $\mathbf Q_x$. The expectation is a sum, so constant factors can be taken out: $\mathrm{E}(\mathbf z)=\mathbf B\boldsymbol\mu+\mathbf b$. The deviation is $\mathbf z-\mathrm{E}(\mathbf z)=\mathbf B(\mathbf x-\boldsymbol\mu)$, and

```math
\mathbf Q_z=\mathrm{E}\left(\mathbf B(\mathbf x-\boldsymbol\mu)(\mathbf x-\boldsymbol\mu)^\top\mathbf B^\top\right)=\mathbf B\,\mathbf Q_x\,\mathbf B^\top . \tag{A.37}
```

The derivation did not need the normal distribution, and the added constant $\mathbf b$ has no influence. For a nonlinear function $\mathbf z=\mathbf f(\mathbf x)$ we linearise, and $\mathbf B$ is the Jacobian matrix at the mean. This is good as long as the function is nearly straight over the range of the errors.

Three special cases:

*Sum and difference of two quantities.* For $z=x\pm y$, $\mathbf B=(1, \pm1)$ and

```math
\sigma_z^2=\sigma_x^2+\sigma_y^2\pm2\sigma_{xy} . \tag{A.38}
```

Independent errors add in squares, for the difference as well as for the sum: 3 mm and 4 mm give 5 mm. A positive covariance makes the difference more accurate. This is the reason why differences between receivers are so good: the common errors are highly correlated.

*The mean of $n$ independent measurements* with the same $\sigma$. $\mathbf B$ consists of $n$ elements $1/n$, so the variance is $n\cdot\sigma^2/n^2$:

```math
\sigma_{\bar x}=\frac{\sigma}{\sqrt n} . \tag{A.39}
```

Four times as many measurements halve the error. **This holds only for independent errors.** Observations every second whose errors change only every minute are worth 60 times less than their number says. If all pairs have the correlation $r$, the variance of the mean is $\frac{\sigma^2}{n}(1+(n-1)r)$, which approaches $r\sigma^2$ and not zero.

*A linear combination of two frequencies.* $z=a x+b y$ with independent noise of the same size has $\sigma_z=\sqrt{a^2+b^2}\sigma$. With $a=2.546$ and $b=-1.546$, the ionosphere-free combination of GPS L1 and L2, the noise is amplified by 2.98.

```python
rng = np.random.default_rng(7)
Q = np.array([[9.0, 4.8], [4.8, 4.0]])                               # correlation 0.8
B = np.array([[1.0, -1.0], [0.5, 0.5]])                              # difference and mean
x = np.linalg.cholesky(Q) @ rng.standard_normal((2, 500_000))        # simulated pairs
print("formula   ", (B @ Q @ B.T).round(3).tolist())
print("simulation", np.cov(B @ x).round(2).tolist())
```

```text
formula    [[3.4, 2.5], [2.5, 5.65]]
simulation [[3.39, 2.49], [2.49, 5.64]]
```

## A.16 Three distributions for squares

Residuals are judged by the sum of their squares. The following distributions tell which sums are to be expected ([Koch, 1999][koch-1999]).

**Chi-square.** Let $z_1,\dots,z_n$ be independent and normally distributed with the mean 0 and the variance 1. The sum of their squares has the chi-square distribution with $n$ **degrees of freedom**:

```math
\chi^2_n=\sum_{i=1}^nz_i^2, \qquad \mathrm{E}(\chi^2_n)=n, \qquad \mathrm{var}(\chi^2_n)=2n . \tag{A.40}
```

The mean is $n$, because each $\mathrm{E}(z^2)=\sigma^2=1$. (The variance uses $\mathrm{E}(z^4)=3$, an integral that we do not derive.) So a sum of 100 squares lies normally between about 72 and 128, that is $100\pm2\sqrt{200}$. If it is 400, the errors are twice as large as assumed.

More generally, if $\mathbf x$ is a normally distributed vector of $n$ elements with the mean $\boldsymbol\mu$ and the covariance matrix $\mathbf Q$, then

```math
(\mathbf x-\boldsymbol\mu)^\top\mathbf Q^{-1}(\mathbf x-\boldsymbol\mu)\ \text{is distributed as}\ \chi^2_n . \tag{A.41}
```

To see it, take the Cholesky factor $\mathbf Q=\mathbf G\mathbf G^\top$ and set $\mathbf z=\mathbf G^{-1}(\mathbf x-\boldsymbol\mu)$. By (A.37), $\mathbf z$ has the covariance matrix $\mathbf G^{-1}\mathbf G\mathbf G^\top\mathbf G^{-\top}=\mathbf I$, so its elements are independent with the variance 1, and the quadratic form is $\mathbf z^\top\mathbf z$. This is the right way to ask whether two positions differ: not component by component, but with the whole covariance matrix.

For two degrees of freedom the distribution has a simple form, $P(\chi_2^2<x)=1-e^{-x/2}$, derived in section 3.7. For the others one uses tables or programs. The following limits are exceeded with the given probability:

| degrees of freedom | 1 | 2 | 3 | 4 | 10 | 100 |
|---|---:|---:|---:|---:|---:|---:|
| 5 % | 3.84 | 5.99 | 7.81 | 9.49 | 18.3 | 124.3 |
| 1 % | 6.63 | 9.21 | 11.34 | 13.28 | 23.2 | 135.8 |
| 0.1 % | 10.83 | 13.82 | 16.27 | 18.47 | 29.6 | 149.4 |

A good approximation without tables is that of [Wilson and Hilferty (1931)][wilson-hilferty-1931]: the cube root of $\chi_n^2/n$ is nearly normally distributed. If $k$ is the limit of the normal distribution for the same probability (1.645 for 5 %), then

```math
\chi^2_n\approx n\left(1-\frac{2}{9n}+k\sqrt{\frac{2}{9n}}\right)^3 . \tag{A.42}
```

**Student's t.** The test "is this residual larger than three standard deviations?" assumes that $\sigma$ is known. If $\sigma$ has been estimated from the same few data, the estimate $s$ is itself uncertain, and large ratios are more frequent. The ratio of a standard normal variable to an independent estimate of its standard deviation,

```math
t_n=\frac{z}{\sqrt{\chi^2_n/n}} , \tag{A.43}
```

has Student's distribution with $n$ degrees of freedom. For large $n$ it becomes the normal distribution. For small $n$ it has heavier tails: with 5 degrees of freedom the 95 % limits are not $\pm1.96$ but $\pm2.57$.

**Fisher's F** compares two variances. The ratio of two independent estimates,

```math
F_{m,n}=\frac{\chi^2_m/m}{\chi^2_n/n} , \tag{A.44}
```

is near 1 if both estimate the same variance. An F value far above 1 says that the first variance is really larger. A $t$ squared is an $F$ with one degree of freedom in the numerator, since $z^2$ is a $\chi^2_1$.

```python
from math import erf, sqrt

print("inside 1, 2, 3 sigma:", [round(100 * erf(k / sqrt(2)), 2) for k in (1, 2, 3)], "%")
wilson = lambda k, n: n * (1 - 2 / (9 * n) + k * sqrt(2 / (9 * n))) ** 3
print("5 % limits, equation (A.42):", [round(wilson(1.6449, n), 2) for n in (1, 2, 3, 4, 10, 100)])

z = rng.standard_normal((400_000, 6))                            # check of the tables by simulation
chi3 = (z[:, :3] ** 2).sum(axis=1)
print(f"chi-square with 3 degrees of freedom above 7.81: {100 * np.mean(chi3 > 7.81):.1f} %")
t5 = z[:, 0] / np.sqrt((z[:, 1:] ** 2).sum(axis=1) / 5)
for limit in (2.57, 1.96):
    print(f"t with 5 degrees of freedom outside {limit}: {100 * np.mean(np.abs(t5) > limit):.1f} %")
```

```text
inside 1, 2, 3 sigma: [68.27, 95.45, 99.73] %
5 % limits, equation (A.42): [3.75, 5.94, 7.78, 9.46, 18.29, 124.34]
chi-square with 3 degrees of freedom above 7.81: 5.0 %
t with 5 degrees of freedom outside 2.57: 5.0 %
t with 5 degrees of freedom outside 1.96: 10.7 %
```

## A.17 RMS and standard deviation

The **root mean square** (RMS) of $n$ errors $\varepsilon_i$ is

```math
\text{RMS}=\sqrt{\frac1n\sum_{i=1}^n\varepsilon_i^2} . \tag{A.45}
```

It looks like a standard deviation, but the errors are counted from the *truth* (or a reference), not from their own mean. With the mean error $m$ and the standard deviation $s$ about this mean (with the divisor $n$), equation (A.31) gives

```math
\text{RMS}^2=m^2+s^2 . \tag{A.46}
```

The RMS contains a constant offset, the standard deviation does not. If a receiver scatters by 2 mm around a point that is 10 mm wrong, the standard deviation is 2 mm and the RMS 10.2 mm. Whoever quotes only the standard deviation hides the offset. When you read an accuracy, always ask: against what, and which of the two?

The horizontal error combines two components: $\text{RMS}_H=\sqrt{\text{RMS}_E^2+\text{RMS}_N^2}$. For the same quality it is larger by $\sqrt2$ than the value of one component.

A few more numbers describe a set of errors without being disturbed by a few outliers. The **median** is the value in the middle of the sorted list. The **95th percentile** is the value that 95 % of the errors do not exceed. The **median absolute deviation**, multiplied by 1.4826, is an estimate of $\sigma$ that remains usable even if a third of the data are nonsense. (The factor is $1/0.6745$; half of the values of a normal distribution lie within $\pm0.6745\sigma$.)

## A.18 Numbers in the computer

A computer stores a real number with a finite number of digits, for the usual type (64 bits) about 16 decimal ones. Two consequences are important.

**Large plus small.** Between 16 777 216 and 33 554 432 (the size of a pseudorange in metres) the neighbouring numbers are $3.7\times10^{-9}$ apart. That is good enough for everything. But the phase count of a clock over many years, or a date as a number of days, may lose the digits that matter ([chapter 2](02-time.md)).

**Cancellation.** If two nearly equal numbers are subtracted, the leading digits cancel, and the errors in the last digits become the leading ones. Example: $\sqrt{x+1}-\sqrt x$ for $x=10^{15}$. Both roots are about 31 622 776.6, and only the last digits differ. The cure is to rewrite the formula so that no nearly equal numbers are subtracted; here we multiply by $\frac{\sqrt{x+1}+\sqrt x}{\sqrt{x+1}+\sqrt x}$:

```math
\sqrt{x+1}-\sqrt x=\frac{1}{\sqrt{x+1}+\sqrt x} . \tag{A.47}
```

```python
x = 1e15
print("subtraction:", np.sqrt(x + 1) - np.sqrt(x))
print("rewritten:  ", 1 / (np.sqrt(x + 1) + np.sqrt(x)))
print("0.1 + 0.2 == 0.3:", 0.1 + 0.2 == 0.3)
for h in (1e-1, 1e-3, 1e-5, 1e-8, 1e-12):                        # central difference of 1/x at x = 3
    slope = (1 / (3 + h) - 1 / (3 - h)) / (2 * h)
    print(f"h = {h:.0e}: error of the derivative {abs(slope + 1 / 9):.0e}")
```

```text
subtraction: 1.862645149230957e-08
rewritten:   1.5811388300841893e-08
0.1 + 0.2 == 0.3: False
h = 1e-01: error of the derivative 1e-04
h = 1e-03: error of the derivative 1e-08
h = 1e-05: error of the derivative 4e-12
h = 1e-08: error of the derivative 9e-10
h = 1e-12: error of the derivative 6e-06
```

The subtraction is wrong by 18 %. The last lines show the two enemies at work: with a large $h$ the approximation (A.23) is poor, with a very small $h$ the cancellation destroys it. The best value lies in between. The line before warns you never to test floating-point numbers for equality; test whether their difference is small.

In geodesy the usual cure is to calculate with *differences from approximate values*. The unknowns are then centimetres and not thousands of kilometres, and rounding does no harm.

## A.19 Test yourself

1. Calculate the length of $(2, 3, 6)$, the dot product with $(1, 0, 1)$, and the angle between the two vectors.
2. Multiply the matrix with the rows $(1, 2)$ and $(3, 4)$ by its inverse from (A.10).
3. A vector is rotated by a rotation matrix. Which of the following change: its length, its components, the dot product with another vector that is rotated in the same way?
4. What is $\partial/\partial y$ of $\sqrt{x^2+y^2}$ at the point $(3, 4)$?
5. Find the cube root of 10 with two Newton steps from the guess 2.
6. $x$ and $y$ have the standard deviations 5 mm and 12 mm. How large is the standard deviation of $x-y$ if they are independent? And if the correlation is 1?
7. How many independent measurements with $\sigma=30$ cm are necessary for a mean with $\sigma=1$ cm? Why does a receiver at one observation per second not reach this after 15 minutes?
8. Two determinations of a height give 100.012 m and 100.004 m with $\sigma=3$ mm each. Is the difference significant?
9. A set of errors has the mean 4 mm and the standard deviation 3 mm. How large is the RMS?
10. A sum of squared normalised residuals with 50 degrees of freedom is 130. What do you conclude?

**Answers.**

1. The length is $\sqrt{4+9+36}=7$. The dot product is $2+6=8$. $\cos\gamma=8/(7\sqrt2)=0.808$, $\gamma=36.1^\circ$.
2. The determinant is $4-6=-2$, the inverse has the rows $(-2, 1)$ and $(1.5, -0.5)$, the product is the identity matrix.
3. Only the components change.
4. $y/\sqrt{x^2+y^2}=4/5=0.8$.
5. $f=x^3-10$, $f'=3x^2$. $x_1=2+2/12=2.1667$, $x_2=2.1667-0.1713/14.0833=2.1545$. The true value is 2.154 43.
6. 13 mm; and with (A.38) $\sqrt{25+144-120}=7$ mm.
7. $30^2=900$. That would be 15 minutes at one observation per second, but the errors of the code, mostly multipath, stay similar for minutes, so the observations are not independent.
8. The difference of 8 mm has the standard deviation $3\sqrt2=4.2$ mm. $8/4.2=1.9$, just below 1.96. On the 95 % level it is not significant.
9. $\sqrt{16+9}=5$ mm, equation (A.46).
10. Expected are $50\pm10$ ($\sqrt{2\cdot50}=10$). 130 is eight standard deviations above. The errors are about $\sqrt{130/50}=1.6$ times larger than assumed, or there are outliers, or the model is incomplete.

## Further reading

* [Koch (1999)][koch-1999]: the statistics of linear models with all proofs.
* [Ghilani (2017)][ghilani-2017]: the same for surveyors, with many worked examples.
* [Wilson and Hilferty (1931)][wilson-hilferty-1931]: the approximation of the chi-square distribution.

[ghilani-2017]: appendix-e-bibliography.md#ghilani-2017
[koch-1999]: appendix-e-bibliography.md#koch-1999
[wilson-hilferty-1931]: appendix-e-bibliography.md#wilson-hilferty-1931
