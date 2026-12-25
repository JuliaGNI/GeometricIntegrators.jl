```@meta
CurrentModule = GeometricIntegrators.Integrators
```

# [Variational Partitioned Runge-Kutta Integrators](@id vprk)

Variational partitioned Runge-Kutta methods solve Lagrangian systems in implicit form, i.e.,
```math
\begin{aligned}
p       &= \dfrac{\partial L}{\partial \dot{q}} (q, \dot{q}) , &
\dot{p} &= \dfrac{\partial L}{\partial q}       (q, \dot{q}) , 
\end{aligned}
```
by the following scheme,
```math
\begin{equation}\label{eq:vprk}
\begin{aligned}
P_{n,i} &= \dfrac{\partial L}{\partial v} (Q_{n,i}, V_{n,i}) , &
Q_{n,i} &= q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} , &
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} , \\
F_{n,i} &= \dfrac{\partial L}{\partial q} (Q_{n,i}, V_{n,i}) , &
P_{n,i} &= p_{n} + h  \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} , &
p_{n+1} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} .
\end{aligned}
\end{equation}
```
Here, $s$ denotes the number of internal stages, $a_{ij}$ and $\bar{a}_{ij}$ are the coefficients of the Runge-Kutta method and $b_{i}$ and $\bar{b}_{i}$ the corresponding weights.
If the coefficients satisfy the symplecticity conditions,
```math
\begin{aligned}
b_{i} \bar{a}_{ij} + \bar{b}_{j} a_{ji} &= b_{i} \bar{b}_{j} &
& \text{and} &
\bar{b}_{i} &= b_{i} ,
\end{aligned}
```
these methods correspond to the position-momentum form of the discrete Lagrangian [[MarsdenWest:2001](@cite)]
```math
\begin{equation}\label{eq:vprk-discrete-lagrangian}
L_{d} (q_{n}, q_{n+1}) = h \sum \limits_{i=1}^{s} b_{i} \, L \big( Q_{n,i}, V_{n,i} \big) .
\end{equation}
```

While these integrators show favourable properties for systems with regular Lagrangian, they are usually not applicable for degenerate Lagrangian systems, in particular those with Lagrangians of the form $L (q, \dot{q}) = \vartheta(q) \cdot \dot{q} - H(q)$.
While variational integrators are still applicable in the case of $\vartheta$ being a linear function of $q$, they are often found to be unstable when $\vartheta$ is a nonlinear function of $q$ as is the case with Lotka-Volterra systems, various nonlinear oscillators, guiding centre dynamics and other reduced charged particle models.
To mitigate this problem, projection methods have been developed, which can be used in conjunction with variational integrators. These projected variational integrators provide long-time stable methods for general degenerate Lagrangian systems that maintain conservation of energy and momenta over long integration periods [[Kraus:2017](@cite)].

GeometricIntegrators.jl provides the following VPRK methods:

| Integrator                  | Description                                                                                          |
|:----------------------------|:-----------------------------------------------------------------------------------------------------|
| [`VPRK`](@ref)              | Variational Partitioned Runge-Kutta (VPRK) integrator without projection                             |
| [`VPRKpStandard`](@ref)     | VPRK integrator with [standard projection](@ref sec:standard-projection)                             |
| [`VPRKpSymmetric`](@ref)    | VPRK integrator with [symmetric projection](@ref sec:symmetric-projection)                           |
| [`VPRKpMidpoint`](@ref)     | VPRK integrator with [midpoint projection](@ref sec:midpoint-projection)                             |
| [`VPRKpVariational`](@ref)  | VPRK integrator with [variational projection](@ref sec:variational-projection) on P, the same method as [`VPRKpVariationalP`](@ref) (*unstable*) |
| [`VPRKpSecondary`](@ref)    | VPRK integrator with projection on secondary constraint (*deprecated*, use [`GeometricIntegrators.SPARK.VSPARKsecondary`](@ref Main.GeometricIntegrators.SPARK.VSPARKsecondary) with an `LDAEProblem`) |
| [`VPRKpInternal`](@ref)     | VPRK integrator with [projection on the internal stages](@ref sec:internal-stage-projection) of the Runge-Kutta method |
| [`VPRKpLegendre`](@ref)     | VPRK integrator with [Legendre projection](@ref sec:legendre-projection)                             |
| [`VPRKpTableau`](@ref)      | Gauss-Legendre VPRK integrator with projection in the tableau of the Runge-Kutta method (*experimental*) |

For testing purposes [`VPRKpStandard`](@ref) provides some additional constructors (*note that these methods are generally unstable*):

| Integrator                  | Description                                                                                          |
|:----------------------------|:-----------------------------------------------------------------------------------------------------|
| [`VPRKpVariationalQ`](@ref) | VPRK integrator with [variational projection](@ref sec:variational-projection) on $(q_{n}, p_{n+1})$ |
| [`VPRKpVariationalP`](@ref) | VPRK integrator with [variational projection](@ref sec:variational-projection) on $(p_{n}, q_{n+1})$ |
| [`VPRKpSymplectic`](@ref)   | VPRK integrator with [symplectic projection](@ref sec:symplectic-projection)                         |

The variational projections, [`VPRKpVariational`](@ref), [`VPRKpVariationalP`](@ref) and [`VPRKpVariationalQ`](@ref), can be solved only where the Jacobian $\nabla \vartheta$ of the one-form is invertible.
On a degenerate Lagrangian with a component of $\vartheta$ that is zero everywhere, such as the guiding-centre problem of GeometricProblems, the Jacobian of the projection is singular, the first step fails with the solver status `SINGULAR`, and the run ends with `retcode` `InternalLinearSolveFailed` (known issue K57).

All of the above integrators that are available are applied to either an [`IODEProblem`](@extref GeometricEquations.IODEProblem) or [`LODEProblem`](@extref GeometricEquations.LODEProblem) and instantiated as follows:
```julia
int = GeometricIntegrator(iode, VPRK(Gauss(1)))
```
where the constructor of each method needs to be supplied with a Runge-Kutta or partitioned Runge-Kutta method.
A named VPRK method such as `VPRKGauss(2)`, also inside a projection, builds its tableau in the time type of the problem, while `VPRK(Gauss(1))` holds a `Float64` tableau and `VPRK(Gauss(1), Float32)` a `Float32` one; a held tableau of another element type than the time type of the problem is an `ArgumentError`, as for the [Runge-Kutta methods](rk.md).


## Discrete Action Principle

Symplectic partitioned Runge-Kutta integrators have been shown to be variational integrators [[MarsdenWest:2001](@cite), [HairerLubichWanner:2006](@cite)].
Here, the discrete Lagrangian \eqref{eq:vprk-discrete-lagrangian} has $s$ internal points (or stages) located at $t_{n} + h c_{i}$ with weights $b_{i}$ which are all non-zero and sum up to one.
The internal stages $Q_{n,i} \approx q(t_{n} + h c_{i})$ are given by
```math
Q_{n,i} = q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} .
```
In contrast to the composition methods, we do not require $c_{1} = 0$ and $c_{s} = 1$. Instead the discrete action is extremised under the constraints
```math
q_{n+1} = q_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} ,
```
which we add to the action with the Lagrange multiplier $\lambda_{n+1}$, so that we can write
```math
\begin{equation}\label{eq:vprk-action-gauss}
\mathcal{A}_{d} = \sum \limits_{n=1}^{N-1} \bigg[ h \sum \limits_{i=1}^{s} b_{i} \, L \big( Q_{n,i}, V_{n,i} \big) + \lambda_{n+1} \cdot \bigg( q_{n+1} - q_{n} - h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} \bigg) \bigg] .
\end{equation}
```
Computing variations of the action leads to
```math
\begin{aligned}
\delta \mathcal{A}_{d}
&= \sum \limits_{n=1}^{N-1}\left[ h \sum \limits_{i=1}^{s} h b_{i} a_{ij} \, \dfrac{\partial L}{\partial q} (Q_{n,i}, V_{n,i}) 
 + h b_{j} \, \dfrac{\partial L}{\partial v} (Q_{n,j}, V_{n,j})
 - h b_{j} \, \lambda_{n+1} \right] \cdot \delta V_{n,j} \\
&+ \sum \limits_{n=1}^{N-1}\left[ h \sum \limits_{i=1}^{s} b_{i} \, \dfrac{\partial L}{\partial q} (Q_{n,i}, V_{n,i}) 
 - \lambda_{n+1} + \lambda_{n} \right] \cdot \delta q_{n} \\
&+ \sum \limits_{n=1}^{N-1} \bigg[ q_{n+1} - q_{n} - h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} \bigg] \cdot \delta \lambda_{n+1}
 = 0 .
\end{aligned}
```
We define discrete forces and momenta as
```math
F_{n,i} = \dfrac{\partial L}{\partial q} (Q_{n,i}, V_{n,i})
\hspace{3em}
\text{and}
\hspace{3em}
P_{n,i} = \dfrac{\partial L}{\partial v} (Q_{n,i}, V_{n,i}) ,
```
so that the terms of the variation which are multiplying $\delta V_{n,j}$ become
```math
P_{n,j} = \lambda_{n+1} - h \sum \limits_{i=1}^{s} \dfrac{b_{i} a_{ij}}{b_{j}} \, F_{n,i} .
```
The terms of the variations which are multiplying $\delta q_{n}$ become
```math
\lambda_{n+1} = \lambda_{n} + h \sum \limits_{i=1}^{s} b_{i} \, F_{n,i} .
```
Similar to classical [variational integrators](@ref variational-integrators), we can use the discrete fibre derivative
```math
\begin{equation}\label{eq:discrete-fibre-derivative}
\begin{aligned}
\mathbb{F}^{-} L_{d} : (q_{n}, q_{n+1}) &\mapsto (q_{n},   p_{n})   = \big( q_{n}  , - D_{1} L_{d} (q_{n}, q_{n+1}) \big) , \\
\mathbb{F}^{+} L_{d} : (q_{n}, q_{n+1}) &\mapsto (q_{n+1}, p_{n+1}) = \big( q_{n+1},   D_{2} L_{d} (q_{n}, q_{n+1}) \big) .
\end{aligned}
\end{equation}
```
to define the position-momentum form of the integrator,
```math
\begin{equation}\label{eq:vi-position-momentum-form}
\begin{aligned}
p_{n  }
&=           -  D_{1} L_{d} (q_{n}, q_{n+1})
 = \lambda_{n+1} - h \sum \limits_{i=1}^{s} b_{i} \, F_{n,i} , \\
p_{n+1}
&= \hphantom{-} D_{2} L_{d} (q_{n}, q_{n+1})
 = \lambda_{n+1} .
\end{aligned}
\end{equation}
```
Replacing $\lambda_{n+1}$ in the second equation with its expression obtained from the first equation, we get
```math
p_{n+1} = p_{n} + h \sum \limits_{i=1}^{s} b_{i} \, F_{n,i} ,
```
which states that the second symplecticity condition ($b_{i} = \bar{b}_{i}$) is automatically satisfied.
In the same fashion, we obtain
```math
P_{n,i} = p_{n} + h \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} ,
```
with
```math
\bar{a}_{ij} = b_{j} - b_{j} a_{ji} / b_{i} ,
```
such that the first symplecticity condition is also satisfied.
In summary, we obtain the variational-partitioned Runge-Kutta integrator \eqref{eq:vprk}.
If the fibre derivative is invertible, an equivalent set of equations can be obtained by applying
```math
\begin{aligned}
V_{n,i} &=   \dfrac{\partial H}{\partial p} (Q_{n,i}, P_{n,i}) , &
F_{n,i} &= - \dfrac{\partial H}{\partial q} (Q_{n,i}, P_{n,i}) ,
\end{aligned}
```
to the Hamiltonian $H(q,p)$ obtained via the Legendre transform. The interested reader can find more details on this in [[HairerLubichWanner:2006](@cite)] and references therein.

**As implemented.** On an `IODEProblem` or an `LODEProblem` with $q \in \mathbb{R}^{d}$, one step of [`VPRK`](@ref) solves the equations \eqref{eq:vprk}, where the functions $\vartheta$ and $f$ of the problem compute the momenta and the forces,
```math
P_{n,i} = \vartheta (t_{n} + \bar{c}_{i} h, Q_{n,i}, V_{n,i}) ,
\hspace{3em}
F_{n,i} = f (t_{n} + \bar{c}_{i} h, Q_{n,i}, V_{n,i}) ,
```
and $c_{i}$ and $\bar{c}_{i}$ are the nodes of the tableaus of $q$ and of $p$.
The unknowns are the stage velocities $(V_{n,1}, \dotsc, V_{n,s})$, in this order, and the nonlinear system has the size $s d$.
The residual has $d$ components for each stage,
```math
r_{i} = - ( P_{n,i} - p_{n} ) + h \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} ,
\hspace{3em}
i = 1, \dotsc, s .
```
A method with a null vector $(d_{1}, \dotsc, d_{s})$ solves the equations \eqref{eq:vprk-lobatto} instead, and the null vector adds no unknown: with $l = \lfloor (s+1) / 2 \rfloor$, the multiplier $\mu_{n} = ( \bar{b}_{l} / d_{l} ) \, r_{l}$ is eliminated, $r_{l}$ is replaced by $\sum_{i} d_{i} V_{n,i}$, and each other $r_{i}$ by $r_{i} - ( d_{i} / \bar{b}_{i} ) \, \mu_{n}$.
The update is $q_{n+1} = q_{n} + h \sum_{i} b_{i} V_{n,i}$ and $p_{n+1} = p_{n} + h \sum_{i} \bar{b}_{i} F_{n,i}$.
Here and in the paragraphs below, the sums of $V_{n,j}$ and $F_{n,j}$ in the stages and in the update take the coefficients of the tableau together with their stored corrections, `a` with `â` and `b` with `b̂`; every other sum takes the coefficients alone.
By default (`HermiteExtrapolation`, overridable via `initialguess`), the initial guess of $V_{n,i}$ is the derivative at $t_{n} + c_{i} h$ of the cubic Hermite polynomial through the solution and its vector field at $t_{n-1}$ and $t_{n}$ (copying the latest state and vector field where two consecutive history values are equal).
The tableau is a pair of two tableaus with the same number of stages, or one tableau that serves for $q$ and $p$.
The methods `VPRKLobattoIIIAIIIB`, `VPRKLobattoIIIBIIIA`, `VPRKLobattoIIIAIIIĀ` and `VPRKLobattoIIIBIIIB̄` carry a null vector, and `VPRK(tableau, d)` takes one as its second argument; the null vector needs $d_{l} \ne 0$ and weights $\bar{b}_{i} \ne 0$.
The methods `VPRKLobattoIII`, `VPRKLobattoIIIA` and `VPRKLobattoIIIB` use one tableau for $q$ and $p$ and carry no null vector.
They integrate a problem with a regular Lagrangian, but not one with a degenerate Lagrangian (where $\partial \vartheta / \partial v$ is singular, including the velocity-independent case): the stage system is then singular, and the first step ends with a failed linear solve.
For `VPRKLobattoIII` and `VPRKLobattoIIIA`, the first row of $(a_{ij})$ is zero, so that $Q_{n,1} = q_{n}$ and $r_{1} = p_{n} - \vartheta (t_{n}, q_{n}, V_{n,1})$ has $-\partial \vartheta / \partial v$ as the only nonzero block in the first block row of the stage Jacobian (in particular, when $\vartheta$ does not depend on the velocity, $r_{1} = p_{n} - \vartheta (t_{n}, q_{n})$ contains no unknown).
For `VPRKLobattoIII` and `VPRKLobattoIIIB`, the last column is zero, so that $V_{n,s}$ enters only $P_{n,s} = \vartheta (t_{n} + c_{s} h, Q_{n,s}, V_{n,s})$ in $r_{s}$ and $-\partial \vartheta / \partial v$ is the only nonzero block in the last block column of the stage Jacobian (in particular, when $\vartheta$ does not depend on the velocity, no residual contains $V_{n,s}$).
For a degenerate Lagrangian, use a pair with a null vector, such as `VPRKLobattoIIIAIIIB`, or another tableau, such as that of `VPRKGauss`.
Without a projection, a long run with either can still become unstable.
On the pendulum, the tests of the package measure the order 4 for `VPRKGauss(2)`, 6 for `VPRKGauss(3)`, and 2 for `VPRKLobattoIIIAIIIB(2)`, `VPRKLobattoIIIF̄(2)` and `VPRKLobattoIIIG(2)`; `VPRKLobattoIIIAIIIB(3)` does not reach the order 4 there.
Where the coefficients satisfy the two symplecticity conditions above, the step is a symplectic map of $(q_{n}, p_{n})$ with respect to the canonical form $\ext p_{i} \wedge \ext q^{i}$.
The step does not enforce $p_{n+1} = \vartheta (q_{n+1})$, which the projections below do.


## Lobatto Methods

Some words of caution are in order. The above derivation works well, if all discrete velocities $V_{n,i}$ are linearly independent. This is the case e.g. for Gauss-Legendre Runge-Kutta discretizations but not for Lobatto discretizations (see [OberBloebaum:2016](@cite) for details).
For discretizations of Lobatto-IIIA type, where the first internal stage coincides with the solution at the previous time step, the velocities $V_{n,i}$ are not linearly independent and the discrete action \eqref{eq:vprk-action-gauss} needs to be augmented by an additional constraint to take this dependence into account,
```math
\begin{equation}\label{eq:vprk-action-lobatto}
\begin{aligned}
\mathcal{A}_{d} =
\sum \limits_{n=0}^{N-1} \Bigg\lgroup
h \sum \limits_{i=1}^{s} b_{i} \, \bigg[ L \big( Q_{n,i}, V_{n,i} \big)
+ F_{n,i} \cdot \bigg( Q_{n,i} - q_{n} - h \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} \bigg) \bigg] \\
- p_{n+1} \cdot \bigg( q_{n+1} - q_{n} - h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} \bigg)
+ \mu_{n} \cdot \bigg( \sum \limits_{i=1}^{s} d_{i} V_{n,i} \bigg)
\Bigg\rgroup .
\end{aligned}
\end{equation}
```
Requiring stationarity of \eqref{eq:vprk-action-lobatto}, we obtain a modified system of equations,
```math
\begin{equation}\label{eq:vprk-lobatto}
\begin{aligned}
P_{n,i} &= \dfrac{\partial L}{\partial v} (Q_{n,i}, V_{n,i}) , &
F_{n,i} &= \dfrac{\partial L}{\partial q} (Q_{n,i}, V_{n,i}) , \\
Q_{n,i} &= q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} , &
P_{n,i} &= p_{n} + h \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} - \mu_{n} \dfrac{d_{i}}{b_{i}} , \\
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i}  \, V_{n,i} , &
p_{n+1} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i}  \, F_{n,i} , \\
0 &= \sum \limits_{i=1}^{s} d_{i} V_{n,i} ,
\end{aligned}
\end{equation}
```
accounting for the linear dependence of the $\dot{Q}_{n,i}$ and consequently also of the $P_{n,i}$.
The particular values of $d_{i}$ depend on the number of stages $s$ and the definition of the $q_{n,i}$ [[OberBloebaum:2016](@cite)]. For two stages, we have $d_{1} = - d_{2}$, so that we can choose, for example, $d = (+1, -1)$, and \eqref{eq:vprk-lobatto} becomes equivalent to the variational integrator of the trapezoidal Lagrangian. For three stages, we can choose $d = (\tfrac{1}{2}, -1, \tfrac{1}{2})$, and for four stages we can use $d = (+1, -\sqrt{5}, +\sqrt{5}, -1)$.
In GeometricIntegrators, these vectors can be obtained via the function [`RungeKutta.Tableaus.lobatto_nullvector`](@extref RungeKutta.Tableaus.lobatto_nullvector) from [RungeKutta.jl](https://github.com/JuliaGNI/RungeKutta.jl), which no longer exports it.

Another approach that always works is to use directly compute the position-momentum form \eqref{eq:vi-position-momentum-form} of the variational integrator for the discrete Lagrangian \eqref{eq:vprk-discrete-lagrangian} instead of applying the discrete action principle.
Such subtleties, which are easily overlooked, can be avoided by starting the discretisation of the action from a more fundamental point of view, namely by approximating the function spaces of the trajectories, which leads us to [Galerkin Variational Integrators](@ref cgvi).


## [Degenerate Lagrangians](@id sec:degenerate-lagrangian-systems)

Degenerate Lagrangian systems are relevant for the study of population models, point vortex dynamics or reduced charged particle models like the guiding centre system.
Here, we consider degenerate Lagrangian systems characterized by a Lagrangian that is linear or singular in the velocities. In particular, we consider the class of systems whose Lagrangian is of the form
```math
\begin{equation}\label{eq:degenerate-lagrangian}
L (q, v) = \vartheta(q) \cdot v - H(q) .
\end{equation}
```
The Lagrangian $L$ is a function on the tangent bundle $\tb{\mf{M}}$,
```math
\begin{equation}\label{eq:lagrangian-tangent-bundle}
L : \tb{\mf{M}} \rightarrow \mathbb{R} ,
\end{equation}
```
where $\mf{M}$ denotes the configuration manifold of the system which is assumed to be of dimension $d$. The cotangent bundle of the configuration manifold $\mf{M}$ is denoted by $\cb{\mf{M}}$.
Further, we denote the coordinates of a point $m \in \mf{M}$ by $q(m) = (q^{1} (m), \dotsc, q^{d} (m))$ and similarly coordinates of points in $\tb{\mf{M}}$ by $(q^{i}, v^{i})$ and coordinates of points in $\cb{\mf{M}}$ by $(q^{i}, p^{i})$.
In the following, we will always assume the existence of a global coordinate chart, so that $\mf{M}$ can be identified with the Euclidean space $\mathbb{R}^{d}$. For simplicity, we often use short-hand notation where we write $q$ to refer to both a point in $\mf{M}$ as well as its coordinates. Similarly, we often denote points in the tangent bundle $\tb{\mf{M}}$ by $(q, v)$.
In local coordinates, the Lagrangian \eqref{eq:lagrangian-tangent-bundle} is thus written as a map $(q, v) \mapsto L(q, v)$.

In Equation \eqref{eq:degenerate-lagrangian}, $\vartheta = \vartheta_{i} (q) \, \ext q^{i}$ is a differential one-form $\vartheta : \mf{M} \rightarrow \cb{\mf{M}}$, whose components $\vartheta_{i} : \mf{M} \rightarrow \mathbb{R}$ are general, possibly nonlinear functions of $q$, some of which (but not all) could be identically zero.
For details on differential forms, tangent and cotangent bundles the interested reader may consult any modern book in mathematical physics or differential geometry. We recommend [Dray:2014](@cite), [BaezMuniain:1994](@cite), [Darling:1994](@cite), [Frankel:2011](@cite) for more physics oriented accounts and [Lee:2012](@cite), [Lee:2009](@cite), [Tu:2011](@cite), [Morita:2001](@cite) for more mathematics oriented accounts. In the following we assume a basic understanding of these concepts. To see their usefulness for classical mechanics we refer to [AbrahamMarsden:1978](@cite), [MarsdenRatiu:2002](@cite), [Holm:2009](@cite).


## [Dirac Constraints](@id sec:dirac-constraints)

Degenerate systems of the form \eqref{eq:degenerate-lagrangian} can also be formulated in terms of the phasespace trajectory $(q, p)$ in the cotangent bundle $\cb{\mf{M}}$, subject to a primary constraint in the sense of Dirac, determined by the function $\phi : \cb{\mf{M}} \rightarrow \mathbb{R}^{d}$, given by
```math
\begin{equation}\label{eq:dirac_constraint}
\phi (q, p) = p - \vartheta(q) = 0 ,
\end{equation}
```
and originating from the fibre derivative $\mathbb{F} L : \tb{\mf{M}} \rightarrow \cb{\mf{M}}$,
```math
\begin{equation}\label{eq:fibre-derivative-general}
\mathbb{F} L (v_{q}) \cdot w_{q} = \dfrac{d}{d\epsilon} \bigg\vert_{\epsilon=0} L(v_{q} + \epsilon w_{q}) ,
\end{equation}
```
where $v_{q} = (q, v)$ and $w_{q} = (q, w)$ denote two points in $\tb{\mf{M}}$ which share the same base point $q$ and are thus elements of the same fibre of $\tb{\mf{M}}$.
By acting point-wise for each $t$, the fibre derivative maps the curve $(q, \dot{q})$ in the tangent bundle $\tb{\mf{M}}$ into the curve $(q, p)$ in the cotangent bundle $\cb{\mf{M}}$,
```math
\begin{equation}\label{eq:fibre_derivative}
(q (t), p (t)) = \left( q (t), \dfrac{\partial L}{\partial v} (q (t), \dot{q} (t)) \right) = (q (t), \vartheta (q (t))) ,
\end{equation}
```
where the last equality follows for Lagrangians of the form \eqref{eq:degenerate-lagrangian}.
The Dirac constraint arising from the degenerate Lagrangian restricts the dynamics to the submanifold
```math
\begin{equation}\label{eq:constraint-submanifold}
\Delta = \big\{ (q, p) \in \cb{\mf{M}} \, \big\vert \, \phi (q, p) = 0  \big\} \subset \cb{\mf{M}} .
\end{equation}
```
In the preceding and the following, we assume that the Lagrangian is degenerate in all velocity components, that is, the Lagrangian is either linear or singular in each component of $v$, so that
```math
\dfrac{\partial^{2} L}{\partial v^{i} \, \partial v^{j}} = 0
\hspace{3em}
\text{for all $1 \leq i,j \leq d$.}
```
For instructive reasons, however, assume for a moment that the Lagrangian is degenerate in only $m < d$ components of $v$ and, e.g., quadratic in the other $d-m$ components. That is to say we can write
```math
p (t)
= \big( \beta_{1} (q (t), \dot{q} (t)), \dotsc, \beta_{d-m} (q (t), \dot{q} (t)), \, \vartheta_{d-m+1} (q (t)), \dotsc, \vartheta_{d} (q (t)) \big)^{T} ,
```
where
```math
\dfrac{\partial L}{\partial v^{i}} (q (t), \dot{q} (t)) = \begin{cases}
\beta_{i} (q (t), \dot{q} (t)) & 1 \leq i \leq d - m , \\
\vartheta_{i} (q (t)) & d-m+1 \leq i \leq d . \\
\end{cases}
```
We can then denote coordinates in $\Delta$ by $(q^{i}, \pi^{j})$ with $1 \leq i \leq d$ and $1 \leq j \leq d-m$, where the $\pi^{i}$ denote those momenta which are ``free'', i.e., not determined by the Dirac constraint. The inclusion map $i : \Delta \rightarrow \cb{\mf{M}}$ can then be written as
```math
\begin{equation}\label{eq:dirac-inclusion_genereal}
i : (q, \pi) \mapsto (q, \pi, \vartheta (q)) .
\end{equation}
```
In the fully degenerate case, however, we have $m=d$, so that the configuration manifold $\mf{M}$ and the constraint submanifold $\Delta$ are isomorphic and we can label points in $\Delta$ by the same $q$ we use to label points in $\mf{M}$.
The inclusion map $i : \Delta \rightarrow \cb{\mf{M}}$ simplifies accordingly and reads
```math
\begin{equation}\label{eq:dirac-inclusion}
i : q \mapsto (q, \vartheta (q)) ,
\end{equation}
```
where it is important to keep in mind that $q$ denotes a point in $\Delta$.
The inverse operation is given by the projection $\pi_{\Delta} : \cb{\mf{M}} \rightarrow \Delta$, defined such that $\pi_{\Delta} \circ i = \id$.

As we are lacking a general framework for constructing structure-preserving numerical algorithms for noncanonical Hamiltonian systems on $\mf{M}$, we will construct such algorithms on $i(\Delta)$. This can be achieved by using canonically symplectic integrators on $\cb{\mf{M}}$ and assuring that their solution stays on $i(\Delta)$. To this end we will employ various projection methods.


## Projection Methods

Projection methods are a standard technique for the integration of ordinary differential equations on manifolds [[Hairer:2001](@cite), [HairerLubichWanner:2006](@cite)].
The problem of constructing numerical integrators on manifolds with complicated structure is often difficult and thus avoided by embedding the manifold into a larger space with simple, usually Euclidean structure, where standard integrators can be applied.
Projection methods are then used to ensure that the solution stays on the correct subspace of the extended solution space, as that is usually not guaranteed by the numerical integrator itself.

In the standard projection method, a projection is applied after each step of the numerical algorithm.
Assuming that the initial condition lies in the manifold, the solution of the projected integrator will stay in the manifold.
The problem with this approach is that even though assuming that the numerical integrator is symmetric, the whole algorithm comprised of the integrator and the projection will not be symmetric.
This often leads to growing errors in the solution and consequently a drift in the total energy of the system.
This can be remedied by symmetrizing the projection [[Hairer:2000](@cite), [Hairer:2001](@cite), [ChanChartierMurua:2004](@cite), [HairerLubichWanner:2006](@cite)], where the initial data is first perturbed out of the constraint submanifold, before the numerical integrator is applied, and then projected back to the manifold.
This leads to very good long-time stability and improved energy behaviour.

While such projection methods, both standard and symmetric ones, are standard procedures for conserving energy, as well as holonomic and non-holonomic constraints, not much is known about their application to Dirac constraints. 
Some authors consider general differential algebraic systems of index two [[HairerLubichRoche:1989](@cite), [AscherPetzold:1991](@cite), [ChanChartierMurua:2002](@cite), [ChanChartierMurua:2004](@cite), [Jay:2003](@cite), [Jay:2006](@cite)], the class to which the systems considered here belong, but a discussion of symplecticity seems to be mostly lacking from the literature, aside from some remarks on the conservation of quadratic invariants by the post-projection method of [[ChanChartierMurua:2002](@cite)].

In the following, we apply several projection methods (standard, variational, symmetric, symplectic, midpoint, internal-stage, Legendre) to variational integrators in position-momentum form.
As it turns out, the standard, the symmetric, the midpoint (known issue K4), the internal-stage and the Legendre projection (known issue K71) are not symplectic. The symmetric projection nevertheless shows very good long-time stability, as it can be shown to be pseudo-symplectic. The symplectic projection method of the literature, as the name suggests, is indeed symplectic, although in a generalized sense; [`VPRKpSymplectic`](@ref) is a different scheme and is not symplectic, see [its section](@ref sec:symplectic-projection).
Each of the following sections ends with a paragraph that states the scheme that the package computes for an `IODEProblem` or an `LODEProblem`. There, $g (t, q, v, \lambda) = \nabla \vartheta (q)^{T} \lambda$ is the function `g` of the problem, with the components $g_{i} = \lambda^{k} \vartheta_{k,i}$, and a velocity argument that has no effect for $\vartheta = \vartheta (q)$ is written only where the code passes a value other than zero.

The general procedure of the standard, the symmetric, the symplectic and the midpoint projection is as follows.
We start with initial conditions $q_{n}$ on $\Delta$ (recall that for the particular Lagrangian \eqref{eq:degenerate-lagrangian} considered here, the configuration manifold $\mf{M}$ and the constraint submanifold $\Delta$ are isomorphic, so that we can use the same coordinates on $\Delta$ as we use on $\mf{M}$).
We compute the corresponding momentum $p_{n}$ by the continuous fibre derivative \eqref{eq:fibre-derivative-general}, which yields initial conditions $(q_{n}, p_{n} = \vartheta(q_{n}))$ on $\cb{\mf{M}}$ satisfying the constraint $\phi(q_{n}, p_{n}) = 0$. This corresponds to the inclusion map \eqref{eq:dirac-inclusion}.
Then, we may or may not perturb these initial conditions off the constraint submanifold by applying a map $(q_{n}, p_{n}) \mapsto (\bar{q}_{n}, \bar{p}_{n})$ which is either the inverse $\mathbb{P}^{-1}$ of a projection $\mathbb{P} : \cb{\mf{M}} \rightarrow i(\Delta)$ or, in the case of the [standard projection](@ref sec:standard-projection), just the identity.
The perturbation is followed by the application of some canonically symplectic algorithm $\Psi_{h}$ on $\cb{\mf{M}}$, namely a variational integrator in position-momentum form \eqref{eq:vi-position-momentum-form} or a variational Runge-Kutta method \eqref{eq:vprk} or \eqref{eq:vprk-lobatto}, in which cases we have that $\Psi_{h} = \big( \mathbb{F}^{+} L_{d} \big) \circ \big( \mathbb{F}^{-} L_{d} \big)^{-1}$.
In general, the result of this algorithm, $(\bar{q}_{n+1}, \bar{p}_{n+1}) = \Psi_{h} (\bar{q}_{n}, \bar{p}_{n})$, will not lie on the constraint submanifold \eqref{eq:constraint-submanifold}. Therefore we apply a projection $(\bar{q}_{n+1}, \bar{p}_{n+1}) \mapsto (q_{n+1}, p_{n+1})$ which enforces $\phi (q_{n+1}, p_{n+1}) = p_{n+1} - \vartheta(q_{n+1}) = 0$. As this final result is a point in $i(\Delta)$ it is completely characterized by the value $q_{n+1}$.

![Orthogonal and Ω-orthogonal gradient of the constraint function](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/omega-orthogonal-projection/omega-orthogonal-projection_light.svg)
![Orthogonal and Ω-orthogonal gradient of the constraint function](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/omega-orthogonal-projection/omega-orthogonal-projection_dark.svg)

*Gradient of the constraint function $\phi$ orthogonal and $\Omega$-orthogonal to constant surfaces of $\phi(q, p) = p - \sqrt{p_{0}^{2} - q^{2}}$ for $p_{0} \in \{ 1, 2, 3 \}$.*

Let us emphasize that in contrast to standard projection methods, where the solution is projected orthogonal to the constrained submanifold, along the gradient of $\phi$, here the projection has to be $\Omega$-orthogonal, where $\Omega$ is the canonical symplectic matrix
```math
\begin{equation}\label{eq:canonical-symplectic-matrix}
\Omega = \begin{pmatrix}
\mathbb{0} &           -  \mathbb{1} \\
\mathbb{1} & \hphantom{-} \mathbb{0} 
\end{pmatrix} .
\end{equation}
```
That is, denoting by $\lambda$ the Lagrange multiplier, the projection step is given by $\Omega^{-1} \nabla \phi^{T} \lambda$ instead of an orthogonal projection $\nabla \phi^{T} \lambda$.

Let us also note that, practically speaking, the momenta $p_{n}$ and $p_{n+1}$ are merely treated as intermediate variables much like the internal stages of a Runge-Kutta method.
The Lagrange multiplier $\lambda$, on the other hand, is determined in different ways for the different methods and can be the same or different in the perturbation and the projection. It thus takes the role of an internal variable only for the standard, symmetric projection and midpoint projection, but not for the symplectic projection.


### Geometric Aside: Projected Fibre Derivatives

In the following, we will try to underpin the construction of the various projection methods with some geometric ideas.
We already mentioned several times that the position-momentum form of the variational integrator \eqref{eq:vi-position-momentum-form} suffers from the problem that it does not preserve the constraint submanifold $\Delta$ defined in \eqref{eq:constraint-submanifold}.
That is, even though it is applied to a point in $i(\Delta)$, it usually returns a point in $\cb{\mf{M}}$, but outside of $i(\Delta)$.
In order to understand the reason for this, let us define $\Delta_{\mf{M}}^{-}$ and $\Delta_{\mf{M}}^{+}$ as the subsets of $\mf{M} \times \mf{M}$ which are mapped into the constraint submanifold $i(\Delta)$ by the discrete fibre derivatives $\mathbb{F}^{-} L_{d}$ and $\mathbb{F}^{+} L_{d}$, respectively, i.e.,
```math
\begin{equation}\label{eq:constraint-submanifold_QxQ}
\begin{aligned}
\Delta_{\mf{M}}^{-} &= \{ (q_{n}, q_{n+1}) \in \mf{M} \times \mf{M} \, \big\vert \, \mathbb{F}^{-} L_{d} (q_{n}, q_{n+1}) = (q_{n}, p_{n}) \in i(\Delta) \big\} , \\
\Delta_{\mf{M}}^{+} &= \{ (q_{n}, q_{n+1}) \in \mf{M} \times \mf{M} \, \big\vert \, \mathbb{F}^{+} L_{d} (q_{n}, q_{n+1}) = (q_{n+1}, p_{n+1}) \in i(\Delta) \big\} ,
\end{aligned}
\end{equation}
```
or more explicitly,
```math
\begin{equation}\label{eq:constraint-submanifold_QxQ_coordinates}
\begin{aligned}
\Delta_{\mf{M}}^{-} &= \{ (q_{n}, q_{n+1}) \in \mf{M} \times \mf{M} \, \big\vert \, - D_{1} L_{d} (q_{n}, q_{n+1}) = \vartheta(q_{n}) \big\} , \\
\Delta_{\mf{M}}^{+} &= \{ (q_{n}, q_{n+1}) \in \mf{M} \times \mf{M} \, \big\vert \, D_{2} L_{d} (q_{n}, q_{n+1}) = \vartheta(q_{n+1}) \big\} .
\end{aligned}
\end{equation}
```
A sufficient condition for the position-momentum form of the variational integrator \eqref{eq:vi-position-momentum-form} to preserve the constraint submanifold \eqref{eq:constraint-submanifold} would be that $\Delta_{\mf{M}}^{-}$ and $\Delta_{\mf{M}}^{+}$ are identical. 
In principle, slightly weaker necessary conditions can be formulated, however in practice it is unclear how to prove any of these conditions and in general they are not satisfied.

In order to construct a modified algorithm which does preserve the constraint submanifold, we compose the discrete fibre derivatives $\mathbb{F}^{\pm}$ with appropriate projections $\mathbb{P}^{\pm}$,
```math
\begin{equation}\label{eq:position_momentum_projection}
\begin{aligned}
(q_{n}, p_{n  })
&= \big( \mathbb{P}^{-} \circ \mathbb{F}^{-} L_{d} \big) (q_{n}, q_{n+1})
 = \mathbb{P}_{\lambda_{n}^{-}}^{-} \big( q_{n}, -  D_{1} L_{d} (q_{n}, q_{n+1}) \big) , \\
(q_{n+1}, p_{n+1})
&= \big( \mathbb{P}^{+} \circ \mathbb{F}^{+} L_{d} \big) (q_{n}, q_{n+1})
 = \mathbb{P}_{\lambda_{n+1}^{+}}^{+} \big( q_{n+1}, D_{2} L_{d} (q_{n}, q_{n+1}) \big) , 
\end{aligned}
\end{equation}
```
so that they take any point in $\mf{M} \times \mf{M}$ to the constraint submanifold $\Delta$.
The Lagrange multiplier $\lambda$ is indicated as subscript and implicitly determined by requiring that the constraint $\phi$ is satisfied by the projected values of $q$ and $p$.
These projected fibre derivatives will not be a fibre-preserving map anymore, but they will change both $q$ and $p$.
Noting that the nullspace of $\mathbb{P}_{\lambda}$ is the span of $\Omega^{-1} \nabla \phi$, a natural candidate for the projection $\mathbb{P}_{\lambda}$ is given by
```math
\begin{equation}\label{eq:projector}
\begin{aligned}
\mathbb{P}_{\lambda}^{\pm} (q, p) : (q, p) &= (q, p) \pm h \, \Omega^{-1} \nabla \phi^{T} (q, p) \lambda , &
0 &= \phi(q, p) ,
\end{aligned}
\end{equation}
```
so that $( \mathbb{P}^{-} \circ \mathbb{F}^{-} L_{d} ) (q_{n}, q_{n+1})$ explicitly reads
```math
\begin{aligned}
q_{n} &= q_{n} - h \, \phi_{p}^{T} (q_{n}, p_{n}) \lambda_{n}^{-} , \\
p_{n} &= - D_{1} L_{d} (q_{n}, q_{n+1}) + h \, \phi_{q}^{T} (q_{n}, p_{n}) \lambda_{n}^{-} , \\
0 &= \phi(q_{n}, p_{n}) ,
\end{aligned}
```
and $( \mathbb{P}^{+} \circ \mathbb{F}^{+} L_{d} ) (q_{n}, q_{n+1})$ explicitly reads
```math
\begin{aligned}
q_{n+1} &= q_{n+1} + h \, \phi_{p}^{T} (q_{n+1}, p_{n+1}) \lambda_{n+1}^{+} , \\
p_{n+1} &= D_{2} L_{d} (q_{n}, q_{n+1}) - h \, \phi_{q}^{T} (q_{n+1}, p_{n+1}) \lambda_{n+1}^{+} , \\
0 &= \phi(q_{n+1}, p_{n+1}) .
\end{aligned}
```
The signs in front of the projections have been chosen in correspondence with the signs of the discrete forces in [MarsdenWest:2001](@cite), Chapter 3.
With these projections we obtain the algorithms of the standard, the symmetric and the symplectic projection, in a similar fashion to the definition of the position-momentum form of the variational integrator \eqref{eq:vi-position-momentum-form}, as a map $\Delta \rightarrow \Delta$ which can formally be written as
```math
\begin{equation}\label{eq:projection-composition-map}
\Phi_{h} = \big( \pi_{\Delta} \circ \mathbb{P}^{+} \circ \mathbb{F}^{+} L_{d} \big) \circ \big( \pi_{\Delta} \circ \mathbb{P}^{-} \circ \mathbb{F}^{-} L_{d} \big)^{-1} .
\end{equation}
```
In total, we obtain algorithms which map $q_{n}$ into $q_{n+1}$ via the steps
```math
\Delta
\xrightarrow{\pi_{\Delta}^{-1}}
i(\Delta)
\xrightarrow{(\mathbb{P}^{-})^{-1}}
\cb{\mf{M}}
\xrightarrow{(\mathbb{F}^{-} L_{d})^{-1}}
\mf{M} \times \mf{M}
\xrightarrow{\mathbb{F}^{+} L_{d}}
\cb{\mf{M}}
\xrightarrow{\mathbb{P}^{+}}
i(\Delta)
\xrightarrow{\pi_{\Delta}}
\Delta ,
```
where $\pi_{\Delta}^{-1}$ is identical to the inclusion \eqref{eq:dirac-inclusion}.
The difference of the various algorithms lies in the choice of $\lambda_{n}^{-}$ and $\lambda_{n+1}^{+}$ as follows

| Projection | $\lambda_{n}^{-}$ | $\lambda_{n+1}^{+}$                        |
|:----------:|:------------------|:-------------------------------------------|
| Standard   | $0$               | $\lambda_{n+1}$                            |
| Symplectic | $\lambda_{n}$     | $R (\infty) \, \lambda_{n+1\hphantom{/2}}$ |
| Symmetric  | $\lambda_{n+1/2}$ | $R (\infty) \, \lambda_{n+1/2}$            |
| Midpoint   | $\lambda_{n+1/2}$ | $R (\infty) \, \lambda_{n+1/2}$            |

For the symmetric, symplectic and midpoint projections, it is important to adapt the sign in the projection according to the stability function $R(\infty)$ of the basic integrator (for details see e.g. [ChanChartierMurua:2004](@cite)).
For the methods we are interested in, namely Runge-Kutta methods, the stability function is given by $R(z) = 1 + z b^{T} (\identity - zA)^{-1} e$ with $e = (1, 1, ..., 1)^{T} \in \mathbb{R}^{s}$, and we have, for Gauss-Legendre methods, $R(\infty) = (-1)^{s}$ and, for partitioned Gauss-Lobatto IIIA-IIIB and IIIB-IIIA methods, $R(\infty) = (-1)^{s-1}$.
`SymmetricProjection` and `MidpointProjection` of a Runge-Kutta, partitioned Runge-Kutta or VPRK method, and `SymplecticProjection` of a partitioned Runge-Kutta or VPRK method, take this projection parameter by default as $R(\infty)$ of the tableau of the basic integrator, which the internal function `GeometricIntegrators.Integrators.projection_parameter` computes from the coefficients with `RungeKutta.stability_at_infinity`, in the element type of the tableau; the field `R∞` of the tableau is not read.
On a `DAEProblem`, `SymmetricProjection` and `MidpointProjection` take the parameter 1 by default instead, because the Runge-Kutta step there evaluates only the vector field and not the multiplier, so that the projection is the one for an ODE on a manifold of [Hairer:2000](@cite), with the same multiplier at both ends.
The integrator sets this default when it is built, so the weights and `show` of the method give $R(\infty)$ until then; a parameter passed as the keyword `R∞` is used as given on every problem.
For a partitioned tableau, the parameter is $R(\infty)$ of the tableau of $q$, and $R(\infty)$ of the tableau of $p$ must agree with it, within `32 * eps(T)` for a floating-point element type `T` and exactly for any other element type.
This computation throws an `ArgumentError` where $R(\infty)$ of the tableau, or of the tableau of $q$ of a partitioned tableau, is not finite, as for Lobatto III, Lobatto IIIC̄ and the explicit tableaus, and where the two values of a partitioned tableau differ, as for Lobatto IIIC-IIIC̄.
`SymplecticProjection` also throws an `ArgumentError` for a parameter of zero, computed or passed, as for a partitioned Lobatto IIIC method, because the Lagrange multiplier then drops out of the equations of the projection; the symmetric and midpoint projections accept zero.
It counts as zero every parameter with `abs(R∞) ≤ 32 * eps(T)` for a floating-point element type `T` of the tableau, whatever the type of a passed value, and only `R∞ == 0` for any other element type, so that a `Float32` tableau rejects `R∞ = 1e-6`.
In these cases, or to use another value, pass the parameter as the keyword `R∞`, as in `SymmetricProjection(RK4(); R∞ = 1)`; `VPRKpSymmetric`, `VPRKpMidpoint` and `VPRKpSymplectic` pass the keyword to the projection.
`SymmetricProjection` and `MidpointProjection` take the keyword `R∞` only for a Runge-Kutta, partitioned Runge-Kutta or VPRK method, and `SymplecticProjection` only for a partitioned Runge-Kutta or VPRK method.
The symmetric and midpoint projections of any other method use the parameter 1, and a keyword `R∞` there throws a `MethodError`, as in `SymmetricProjection(ImplicitMidpoint(); R∞ = -1)`.

Let us remark that for the standard projection, the basic integrator and the projection step can be applied independently.
Similarly, for the symplectic projection, the three steps, namely perturbation, numerical integrator, and projection, decouple and can be solved consecutively, as we use different Lagrange multipliers $\lambda_{n}$ in the perturbation and $\lambda_{n+1}$ in the projection.
For the symmetric projection and the midpoint projection, however, this is not the case. 
There, we used the same Lagrange multiplier $\lambda_{n+1/2}$ in both the perturbation and the projection, so that the whole system has to be solved at once, which is more costly.
This also implies that for the projection methods where $\lambda_{n}^{-}$ and $\lambda_{n+1}^{+}$ are the same (possibly up to a sign due to $R(\infty)$), strictly speaking we cannot write the projected algorithm in terms of a composition of two steps as we did in \eqref{eq:projection-composition-map}. Instead the whole algorithm has to be treated as one nonlinear map.
The idea of the construction of the methods is still the same, though. Of the four projections in the table above, only the [midpoint projection](@ref sec:midpoint-projection) needs special treatment. There, the operator $\mathbb{P}_{\lambda}$ is defined in a slightly more complicated way than in \eqref{eq:projector}, using different arguments in the projection step, which does not quite fit the general framework outlined here.


### [Standard Projection](@id sec:standard-projection)

![Illustration of the standard projection method](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/standard-projection/standard-projection_light.svg)
![Illustration of the standard projection method](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/standard-projection/standard-projection_dark.svg)

*Illustration of the standard projection method: The solution is projected to the constraint submanifold $\Delta$ after each step of the numerical integrator $\Psi_{h}$.*

The standard projection method [[HairerLubichWanner:2006](@cite), Section IV.4] is the simplest projection method.
Starting from $q_{n}$, we use the continuous fibre derivative \eqref{eq:fibre-derivative-general} to compute $p_{n} = \vartheta (q_{n})$. Then we apply some symplectic one-step method $\Psi_{h}$ to $z_{n} = (q_{n}, p_{n})$ to obtain an intermediate solution $z_{n+1}$,
```math
\bar{z}_{n+1} = \Psi_{h} (z_{n}) ,
```
which is projected onto the constraint submanifold \eqref{eq:constraint-submanifold} by
```math
\begin{equation}\label{eq:orthogonal_projection}
z_{n+1} = \bar{z}_{n+1} + h \, \Omega^{-1} \nabla \phi^{T} (z_{n+1}) \lambda_{n+1} ,
\end{equation}
```
enforcing the constraint
```math
0 = \phi (z_{n+1}) .
```
This projection method, combined with the variational integrator in position-momentum form \eqref{eq:vi-position-momentum-form}, is not symmetric, and therefore not reversible. Moreover, it exhibits a drift of the energy, as has been observed before, e.g., for holonomic constraints [[Hairer:2000](@cite), [Hairer:2001](@cite), [HairerLubichWanner:2006](@cite)].

**As implemented.** [`VPRKpStandard`](@ref) solves two nonlinear systems per step.
The first is the system of the [`VPRK`](@ref) step, of size $s d$, which takes $(q_{n}, p_{n})$ to $(\bar{q}_{n+1}, \bar{p}_{n+1})$.
The second has the unknowns $(q_{n+1}, \lambda_{n+1})$, in this order, and the size $2 d$; its residual is
```math
\begin{aligned}
r_{1} &= q_{n+1} - \bar{q}_{n+1} - h \, \lambda_{n+1} , \\
r_{2} &= \vartheta (t_{n+1}, q_{n+1}) - \bar{p}_{n+1} - h \, g (t_{n+1}, q_{n+1}, \lambda_{n+1}) .
\end{aligned}
```
In the notation of the source, the weights of the perturbation before the step and of the projection after it are `RU = RG = [0, 1]`.
The update is $q_{n+1} = \bar{q}_{n+1} + h \lambda_{n+1}$ and $p_{n+1} = \bar{p}_{n+1} + h \, g (t_{n+1}, q_{n+1}, \lambda_{n+1})$.
The initial guess of the first system is that of `VPRK` (controlled by `parent_initialguess`); the initial guess of the second is $q_{n+1} = \bar{q}_{n+1}$ and $\lambda_{n+1} = 0$.
The tableau needs only what `VPRK` needs, and the method does not use $R(\infty)$.
The tests of the package measure no order of the method on an `IODEProblem`.
The method is not symplectic: on the massless charged particle, where $d = 2$, one step with `VPRKGauss(1)` has a relative defect of $\ext \vartheta$ that falls with an observed order between 4.2 and 4.3 for $h$ from 0.4 to 0.1 (`scripts/package_projection_symplecticity.jl`).
The Lotka-Volterra models do not show the defect (known issue K4).


### [Variational Projection](@id sec:variational-projection)

The correction $h \, \Omega^{-1} \nabla \phi^{T} \lambda = h \, ( \lambda, \nabla \vartheta (q)^{T} \lambda )$ of the standard projection changes $q$ and $p$ at the same end of the step.
The variational projections apply one of its two components after the step, and the other one, with the same multiplier, before the next step.
The projection on $(p_{n}, q_{n+1})$ perturbs the momentum and projects the position,
```math
\begin{equation}\label{eq:variational-projection-p}
\begin{aligned}
\bar{z}_{n} &= \big( q_{n}, \, p_{n} + h \, \nabla \vartheta (q_{n})^{T} \lambda_{n} \big) , &
\bar{z}_{n+1} &= \Psi_{h} (\bar{z}_{n}) , \\
q_{n+1} &= \bar{q}_{n+1} + h \, \lambda_{n+1} , &
p_{n+1} &= \bar{p}_{n+1} ,
\end{aligned}
\end{equation}
```
and the projection on $(q_{n}, p_{n+1})$ perturbs the position and projects the momentum,
```math
\begin{equation}\label{eq:variational-projection-q}
\begin{aligned}
\bar{z}_{n} &= \big( q_{n} + h \, \lambda_{n} , \, p_{n} \big) , &
\bar{z}_{n+1} &= \Psi_{h} (\bar{z}_{n}) , \\
q_{n+1} &= \bar{q}_{n+1} , &
p_{n+1} &= \bar{p}_{n+1} + h \, \nabla \vartheta (q_{n+1})^{T} \lambda_{n+1} .
\end{aligned}
\end{equation}
```
In both, $\lambda_{n+1}$ is determined by the constraint
```math
0 = \phi (z_{n+1}) .
```

**As implemented.** [`VPRKpVariationalP`](@ref) computes the scheme \eqref{eq:variational-projection-p}, [`VPRKpVariational`](@ref) is the same method, and [`VPRKpVariationalQ`](@ref) computes the scheme \eqref{eq:variational-projection-q}.
In the notation of the source, the weights of the perturbation and of the projection are `RU = [0, 1]` and `RG = [1, 0]` on P, and `RU = [1, 0]` and `RG = [0, 1]` on Q.
Each step starts from $(q_{n}, p_{n})$, adds the perturbation that the step before has stored, which is zero in the first step of a run, and solves the system of the `VPRK` step, of size $s d$, for $(\bar{q}_{n+1}, \bar{p}_{n+1})$.
A second system has the unknowns $(q_{n+1}, \lambda_{n+1})$, in this order, and the size $2 d$.
Its residual is, on P,
```math
\begin{aligned}
r_{1} &= q_{n+1} - \bar{q}_{n+1} - h \, \lambda_{n+1} , &
r_{2} &= \vartheta (t_{n+1}, q_{n+1}) - \bar{p}_{n+1} ,
\end{aligned}
```
and, on Q,
```math
\begin{aligned}
r_{1} &= q_{n+1} - \bar{q}_{n+1} , &
r_{2} &= \vartheta (t_{n+1}, q_{n+1}) - \bar{p}_{n+1} - h \, g (t_{n+1}, q_{n+1}, \lambda_{n+1}) .
\end{aligned}
```
The update is the last line of the respective scheme, and the step stores $g (t_{n+1}, q_{n+1}, \lambda_{n+1})$ on P and $\lambda_{n+1}$ on Q, which the next step multiplies by $h$ and adds.
The initial guess of the first system is that of `VPRK` (controlled by `parent_initialguess`); the initial guess of the second is $q_{n+1} = \bar{q}_{n+1}$ and $\lambda_{n+1} = 0$.
The tableau needs only what `VPRK` needs, and the methods do not use $R(\infty)$; the problem needs an invertible $\nabla \vartheta$ (known issue K57).
The tests of the package measure no order of the methods, and they state that a mode grows by a factor of about 2 per step on the Lotka-Volterra model.
No symplecticity verdict is measured: the step takes the multiplier of the step before, so that one step is no map of $q_{n}$ alone, and the Lotka-Volterra models cannot test the symplecticity of a projection (known issue K4).


### [Symmetric Projection](@id sec:symmetric-projection)

![Symmetric Projection +](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/symmetric-projection-plus/symmetric-projection-plus_light.svg)
![Symmetric Projection +](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/symmetric-projection-plus/symmetric-projection-plus_dark.svg)
![Symmetric Projection -](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/symmetric-projection-minus/symmetric-projection-minus_light.svg)
![Symmetric Projection -](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/symmetric-projection-minus/symmetric-projection-minus_dark.svg)

*Illustration of the symmetric projection method: The solution is first perturbed off the constraint submanifold $\Delta$, then one step of the numerical integrator $\Psi_{h}$ is performed, and the result is projected back onto $\Delta$.*

To overcome the shortcomings of the standard projection, we consider a symmetric projection of the variational Runge-Kutta integrators following [Hairer:2000](@cite), [Hairer:2001](@cite) and [ChanChartierMurua:2004](@cite), see also [HairerLubichWanner:2006](@cite), Section V.4.1. Here, one starts again by computing the momentum $p_{n}$ as a function of the coordinates $q_{n}$ according to the continuous fibre derivative, which can be expressed with the constraint function as
```math
\begin{equation}\label{eq:symmetric-symplectic-projection}
0 = \phi (z_{n}) .
\end{equation}
```
Then the initial value $z_{n}$ is first perturbed,
```math
\begin{equation}\label{eq:symmetric-projection-pre}
\bar{z}_{n} = z_{n} + h \, \Omega^{-1} \nabla \phi^{T} (z_{n}) \, \lambda_{n+1/2} , 
\end{equation}
```
followed by the application of some one-step method $\Psi_{h}$,
```math
\bar{z}_{n+1} = \Psi_{h} (\bar{z}_{n}) ,
```
and a projection of the result onto the constraint submanifold,
```math
\begin{equation}\label{eq:symmetric_projection_post}
z_{n+1} = \bar{z}_{n+1} + h \, R(\infty) \, \Omega^{-1} \nabla \phi^{T} (z_{n+1}) \lambda_{n+1/2} ,
\end{equation}
```
which enforces the constraint
```math
0 = \phi (z_{n+1}) .
```
Here, it is important to note that Lagrange multiplier $\lambda_{n+1/2}$ is the same in both the perturbation and the projection step, and to account for the stability function $R(\infty)$ of the basic integrator, as mentioned before.
The algorithm composed of the symmetric projection and some symmetric variational integrator in position-momentum form, constitutes a symmetric map
```math
\Phi_{h} : q_{n} \mapsto q_{n+1} ,
```
where, from a practical point of view, $p_{n}$, $p_{n+1}$ and $\lambda_{n+1/2}$ are treated as intermediate variables.
Unfortunately, the method is not symplectic but instead satisfies the relation
```math
\begin{multline}\label{eq:symmetric-projection-symplecticity-condition}
   \dfrac{1}{2} \bar{\Omega}_{ij} (q_{n}) \, \big( \ext q_{n}^{i} \wedge \ext q_{n}^{j}
 - h^{2} \, \ext \lambda_{n+1/2}^{i} \wedge \ext \lambda_{n+1/2}^{j} \big)
 + h^{2} \lambda_{n+1/2}^{k} \vartheta_{k,ij} (q_{n}) \, \ext q_{n}^{i} \wedge \ext \lambda_{n+1/2}^{j} = \\
 = \dfrac{1}{2} \bar{\Omega}_{ij} (q_{n+1}) \, \big( \ext q_{n+1}^{i} \wedge \ext q_{n+1}^{j}
 - h^{2} \, \ext \lambda_{n+1/2}^{i} \wedge \ext \lambda_{n+1/2}^{j} \big)
 + h^{2} \lambda_{n+1/2}^{k} \vartheta_{k,ij} (q_{n+1}) \, \ext q_{n+1}^{i} \wedge \ext \lambda_{n+1/2}^{j} .
\end{multline}
```

For certain systems, this method can even be shown to be symplectic. In general, though, it is not symplectic. Nevertheless, it tends to perform very well in long-time simulations.

**As implemented.** [`VPRKpSymmetric`](@ref) solves the perturbation, the [`VPRK`](@ref) step and the projection as one nonlinear system.
The unknowns are $(V_{n,1}, \dotsc, V_{n,s}, \hat{q}, \lambda)$, in this order, where $\hat{q}$ stands for $q_{n+1}$, and the size is $(s+2) d$.
With the velocity $\hat{v} = ( \hat{q} - q_{n} ) / h$ and the parameter $R_{\infty}$, the step is
```math
\begin{aligned}
\bar{q}_{n} &= q_{n} + \tfrac{h}{2} \, \lambda , &
\bar{p}_{n} &= p_{n} + \tfrac{h}{2} \, g (t_{n}, q_{n}, \hat{v}, \lambda) , \\
\bar{q}_{n+1} &= \bar{q}_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} , &
\bar{p}_{n+1} &= \bar{p}_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} , \\
q_{n+1} &= \bar{q}_{n+1} + h \, \tfrac{R_{\infty}}{2} \, \lambda , &
p_{n+1} &= \bar{p}_{n+1} + h \, \tfrac{R_{\infty}}{2} \, g (t_{n+1}, \hat{q}, \hat{v}, \lambda) .
\end{aligned}
```
The weights are thus `RU = RG = [1/2, R∞/2]` where the equations \eqref{eq:symmetric-projection-pre} and \eqref{eq:symmetric_projection_post} have $1$ and $R(\infty)$, so that $\lambda = 2 \lambda_{n+1/2}$ and the map $q_{n} \mapsto q_{n+1}$ is the same.
The residual holds the $s d$ components of the residual of `VPRK`, with $(\bar{q}_{n}, \bar{p}_{n})$ in place of $(q_{n}, p_{n})$ and with its elimination for a null vector, then
```math
\begin{aligned}
r_{s+1} &= \hat{q} - q_{n+1} , &
r_{s+2} &= \vartheta (t_{n+1}, q_{n+1}, v_{0}) - p_{n+1} ,
\end{aligned}
```
where $v_{0}$ is the velocity of the initial conditions of the problem, which no step updates.
The update evaluates the equations of the step at the solution of the system.
By default, the initial guess of $V_{n,i}$ is that of `VPRK` (controlled by `parent_initialguess`), that of $\hat{q}$ is the value at $t_{n} + h/2$, not at $t_{n+1}$, of the same Hermite polynomial (controlled by `initialguess`), and that of $\lambda$ is zero.
The tableau must give a parameter $R_{\infty}$, as described at the end of the *Geometric Aside*, or the keyword `R∞` sets it.
The tests of the package measure no order of the method on an `IODEProblem`.
The method is not symplectic: on the massless charged particle, where $d = 2$, one step with `VPRKGauss(1)` has a relative defect of $\ext \vartheta$ that falls with the observed order 5.0 for $h$ from 0.4 to 0.1 (`scripts/package_projection_symplecticity.jl`).
The Lotka-Volterra models do not show the defect (known issue K4).


### [Symplectic Projection](@id sec:symplectic-projection)

![Illustration of the post projection method](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/post-projection/post-projection_light.svg)
![Illustration of the post projection method](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/post-projection/post-projection_dark.svg)

*Illustration of the post projection method. Starting on the constraint submanifold $\Delta$, the numerical integrator $\Psi_{h}$ moves the solution away from $\Delta$ in the first step. After each step, the solution is projected back onto $\Delta$, but the perturbation at the beginning of each consecutive step is exactly the inverse of the previous projection, so that, practically speaking, the solution is projected back onto $\Delta$ only for output purposes.*

In the symplectic projection, we modify the perturbation \eqref{eq:symmetric-projection-pre} to use the Lagrange multiplier at the previous time step, $\lambda_{n}$, instead of $\lambda_{n+1/2}$.
This is the scheme of the literature; [`VPRKpSymplectic`](@ref) does not compute it, as the end of this section states.
As before, we assum the initial condition $z_{n}$ satisfies the constraint,
```math
\begin{equation}\label{eq:symplectic-projection-pre-constraint}
0 = \phi (z_{n}) .
\end{equation}
```
The initial condition is perturbed, using the Lagrange multiplier $\lambda_{n}$,
```math
\begin{equation}\label{eq:symplectic-projection-pre}
\bar{z}_{n} = z_{n} + h \, \Omega^{-1} \nabla \phi^{T} (z_{n}) \, \lambda_{n} .
\end{equation}
```
Then the usual one-step method $\Psi_{h}$ is applied,
```math
\bar{z}_{n+1} = \Psi_{h} (\bar{z}_{n}) ,
```
and the result is projected onto the constraint submanifold using the Lagrange multiplier $\lambda_{n+1}$,
```math
\begin{equation}\label{eq:symplectic-projection-post}
z_{n+1} = \bar{z}_{n+1} + h \, R(\infty) \, \Omega^{-1} \nabla \phi^{T} (z_{n+1}) \lambda_{n+1} ,
\end{equation}
```
in order to enforce the constraint
```math
\begin{equation}\label{eq:symplectic-projection-post-constraint}
0 = \phi (z_{n+1}) .
\end{equation}
```
The symplecticity condition \eqref{eq:symmetric-projection-symplecticity-condition} is modified as follows,
```math
\begin{multline}\label{eq:symplectic_projection_symplecticity_condition}
   \dfrac{1}{2} \bar{\Omega}_{ij} (q_{n}) \, \big( \ext q_{n}^{i} \wedge \ext q_{n}^{j}
 - h^{2} \, \ext \lambda_{n}^{i} \wedge \ext \lambda_{n}^{j} \big)
 + h^{2} \lambda_{n}^{k} \vartheta_{k,ij} (q_{n}) \, \ext q_{n}^{i} \wedge \ext \lambda_{n}^{j} = \\
 = \dfrac{1}{2} \bar{\Omega}_{ij} (q_{n+1}) \, \big( \ext q_{n+1}^{i} \wedge \ext q_{n+1}^{j}
 - h^{2} \, \ext \lambda_{n+1}^{i} \wedge \ext \lambda_{n+1}^{j} \big) \\
 + h^{2} \lambda_{n+1}^{k} \vartheta_{k,ij} (q_{n+1}) \, \ext q_{n+1}^{i} \wedge \ext \lambda_{n+1}^{j} ,
\end{multline}
```
implying the conservation of a modified symplectic form $\omega_{\lambda}$ defined on an extended phasespace $\mf{M} \times \mathbb{R}^{d}$ with coordinates $(q, \lambda)$ by
```math
\begin{equation}\label{eq:symplectic_projection_two_form}
\omega_{\lambda}
 = \dfrac{1}{2} \bar{\Omega}_{ij} (q) \, \ext q^{i} \wedge \ext q^{j}
 - \dfrac{h^{2}}{2} \bar{\Omega}_{ij} (q) \, \ext \lambda^{i} \wedge \ext \lambda^{j}
 + h^{2} \lambda^{k} \vartheta_{k,ij} (q) \, \ext q^{i} \wedge \ext \lambda^{j} ,
\end{equation}
```
with matrix representation
```math
\Omega_{\lambda} =
\begin{pmatrix}
\bar{\Omega} & h^{2} \lambda \cdot \vartheta_{qq} \\
- h^{2} \lambda \cdot \vartheta_{qq} & - h^{2} \bar{\Omega} \\
\end{pmatrix} .
```
This corresponds to a modified one-form $\vartheta_{\lambda}$, such that $\omega_{\lambda} = \ext \vartheta_{\lambda}$, given by
```math
\begin{equation}\label{eq:symplectic_projection_one_form}
\vartheta_{\lambda} = ( \vartheta_{i} (q) - h \, \lambda^{k} \vartheta_{k,i} (q) ) \, ( \ext q^{i} - h \, \ext \lambda^{i} )
\end{equation}
```
As noted by [ChanChartierMurua:2004](@cite), the modified perturbation \eqref{eq:symplectic-projection-pre-constraint}-\eqref{eq:symplectic-projection-pre} can be viewed as a change of variables from $(q, \lambda)$ on $\mf{M} \times \mathbb{R}^{d}$ to $(q, p)$ on $\cb{\mf{M}}$, and the projection \eqref{eq:symplectic-projection-post}-\eqref{eq:symplectic-projection-post-constraint} as a change of variables back from $(q, p)$ to $(q, \lambda)$.
The symplectic form $\omega_{\lambda}$ on $\mf{M} \times \mathbb{R}^{d}$ thus corresponds to the pullback of the canonical symplectic form $\omega$ on $\cb{\mf{M}}$ by this variable transformation.

Let us note that the sign in in front of the projection in \eqref{eq:symplectic-projection-post}, given by the stability function of the basic integrator, has very important implications on the nature of the algorithm.
If it is the same as in \eqref{eq:symplectic-projection-pre}, the character of the method is very similar to the symmetric projection method described before.
If the sign is the opposite of the one in \eqref{eq:symplectic-projection-pre}, like for Gauss-Legendre Runge-Kutta methods with an odd number of stages, the perturbation reverses the projection of the previous step, so that we effectively apply the post-projection method of [ChanChartierMurua:2002](@cite). That is, the projected integrator $\Phi_{h}$ is conjugate to the unprojected integrator $\Psi_{h}$ by
```math
\Phi_{h} = \mathbb{P}^{-1} \circ \Psi_{h} \circ \mathbb{P} ,
```
so that the following diagram commutes

![Commuting Diagram](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/commuting-diagram/commuting-diagram_light.svg)
![Commuting Diagram](https://juliagni.github.io/GeometricFigures.jl/figures/integrators/commuting-diagram/commuting-diagram_dark.svg)

and the projection is effectively only applied for the output of the solution, but the actual advancement of the solution in time happens outside of the constraint submanifold.
In other words, applying $n$ times the algorithm $\Phi_{h}$ to a point $(q_{0}, 0)$ is equivalent to applying the perturbation $\mathbb{P}^{-1}$, then applying $n$ times the algorithm $\Psi_{h}$ and projecting the result with $\mathbb{P}$.

Potentially, this might degrade the performance of the algorithm. If the accumulated global error drives the solution too far away from the constraint submanifold, the projection step might not have a solution anymore. Interestingly, however, post-projected Gauss-Legendre Runge-Kutta methods retain their optimal order of $2s$ [[ChanChartierMurua:2002](@cite)]. Moreover, for methods with an odd number of stages, the global error of the unprojected solution is $\mathcal{O}(h^{s+1})$, compared to $\mathcal{O}(h^{s})$ for methods with an even number of stages. In practice this seems to be at least part of the reason of the good long-time stability of these methods.

**As implemented.** [`VPRKpSymplectic`](@ref) applies no perturbation before the step: the weights are `RU = RG = [0, R∞]`, where the scheme above has $1$ and $R(\infty)$.
It is the [standard projection](@ref sec:standard-projection) with a rescaled multiplier.
Its first system is that of the [`VPRK`](@ref) step from $(q_{n}, p_{n})$ to $(\bar{q}_{n+1}, \bar{p}_{n+1})$, of size $s d$; its second has the unknowns $(q_{n+1}, \lambda_{n+1})$, in this order, the size $2 d$ and the residual
```math
\begin{aligned}
r_{1} &= q_{n+1} - \bar{q}_{n+1} - h \, R_{\infty} \, \lambda_{n+1} , \\
r_{2} &= \vartheta (t_{n+1}, q_{n+1}) - \bar{p}_{n+1} - h \, R_{\infty} \, g (t_{n+1}, q_{n+1}, \lambda_{n+1}) .
\end{aligned}
```
The update is $q_{n+1} = \bar{q}_{n+1} + h R_{\infty} \lambda_{n+1}$ and $p_{n+1} = \bar{p}_{n+1} + h R_{\infty} \, g (t_{n+1}, q_{n+1}, \lambda_{n+1})$.
The initial guess of the first system is that of `VPRK` (controlled by `parent_initialguess`); the initial guess of the second is $q_{n+1} = \bar{q}_{n+1}$ and $\lambda_{n+1} = 0$.
Since $g$ is linear in the multiplier, $R_{\infty} \lambda_{n+1}$ is the multiplier of [`VPRKpStandard`](@ref), and the two methods are the same map (known issue K4).
The tableau must give a parameter $R_{\infty} \ne 0$, or the keyword `R∞` sets it.
The tests of the package measure no order of the method on an `IODEProblem`.
The method is not symplectic: it does not preserve $\ext \vartheta$ and has the defect of `VPRKpStandard` (`scripts/package_projection_symplecticity.jl`).
The conservation of $\omega_{\lambda}$ belongs to the scheme with the perturbation \eqref{eq:symplectic-projection-pre} and says nothing about `VPRKpSymplectic`.


### [Midpoint Projection](@id sec:midpoint-projection)

We can also modify the symmetric projection in a different way, namely by evaluating the projection at the midpoint
```math
\begin{aligned}
\bar{z}_{n+1/2} &= (\bar{q}_{n+1/2}, \bar{p}_{n+1/2}) , &
\bar{q}_{n+1/2} &= \tfrac{1}{2} \big( \bar{q}_{n} + \bar{q}_{n+1} \big) , &
\bar{p}_{n+1/2} &= \tfrac{1}{2} \big( \bar{p}_{n} + \bar{p}_{n+1} \big) ,
\end{aligned}
```
so that the projection algorithm is modified as follows.
As always, the initial condition is expected to satisfy the constraint,
```math
\begin{equation}\label{eq:midpoint_projection_pre_constraint}
0 = \phi (z_{n}) .
\end{equation}
```
For the perturbation of the initial condition,
```math
\begin{equation}\label{eq:midpoint_projection_pre}
\bar{z}_{n} = z_{n} + h \, \Omega^{-1} \nabla \phi^{T} (\bar{z}_{n+1/2}) \, \lambda_{n+1/2} ,
\end{equation}
```
the gradient of the constraint is evaluated at the midpoint $\bar{z}_{n+1/2}$.
A one step method is applied,
```math
\bar{z}_{n+1} = \Psi_{h} (\bar{z}_{n}) ,
```
and the result is projected, again evaluating the gradient of $\phi$ at the midpoint $\bar{z}_{n+1/2}$,
```math
\begin{equation}\label{eq:midpoint_projection_post}
z_{n+1} = \bar{z}_{n+1} + h \, R(\infty) \, \Omega^{-1} \nabla \phi^{T} (\bar{z}_{n+1/2}) \lambda_{n+1/2} ,
\end{equation}
```
in order to force the solution to satisfy the constraint,
```math
\begin{equation}\label{eq:symplectic_projection_midpoint_post_constraint}
0 = \phi (z_{n+1}) .
\end{equation}
```
The construction aims at a map that is symplectic with respect to the original noncanonical symplectic form on $\mf{M}$ if the integrator $\Psi_{h}$ is a symmetric, symplectic Runge-Kutta method with an odd number of stages $s$, for which the central stage with index $m = (s+1)/2$ corresponds to $\bar{z}_{n+1/2}$.
The method is nevertheless not symplectic (known issue K4), because two hypotheses of the proof exclude each other.
The proof needs $R(\infty) = +1$, while a central stage at the midpoint means $a_{mj} = b_{j} / 2$ for all $j$, hence $b^{T} A^{-1} e = 2$ and $R(\infty) = 1 - b^{T} A^{-1} e = -1$.
With $R(\infty) = -1$, the method is solvable, and its symplecticity defect in one step is $\mathcal{O} (h^{3})$; with the factor $+1$ in its place, the multiplier drops out of the relation between the central stage and the endpoints, leaving the step singular (underdetermined for affine $\vartheta$, and in general unsolvable for nonlinear $\vartheta$).
For a tableau without a stage at the midpoint, the equations are solvable, and the method is not symplectic either.
The implicit midpoint rule, that is the Gauss-Legendre Runge-Kutta method with $s=1$, has a stage at the midpoint, but the higher-order Gauss-Legendre and the Gauss-Lobatto methods have none.
Following [OevelSofroniou:1997](@cite) and [ZhaoWei:2014](@cite), higher-order methods similar to Gauss-Legendre methods but with a stage at the midpoint can be obtained. The method with three stages, implemented as [`SRK3`](@ref), is an example. It has $R(\infty) = -1$, too, so that its midpoint projection is not symplectic.

**As implemented.** [`VPRKpMidpoint`](@ref) solves the same system as [`VPRKpSymmetric`](@ref), but for the evaluation of $g$.
The unknowns are $(V_{n,1}, \dotsc, V_{n,s}, \hat{q}, \lambda)$, in this order, where $\hat{q}$ stands for $q_{n+1}$, and the size is $(s+2) d$.
With $\hat{v} = ( \hat{q} - q_{n} ) / h$ and the parameter $R_{\infty}$, the step evaluates $g$ once,
```math
G = g \big( t_{n} + \tfrac{h}{2} , \, \tfrac{1}{2} ( q_{n} + \hat{q} ) , \, \hat{v} , \, \lambda \big) ,
```
and computes
```math
\begin{aligned}
\bar{q}_{n} &= q_{n} + \tfrac{h}{2} \, \lambda , &
\bar{p}_{n} &= p_{n} + \tfrac{h}{2} \, G , \\
\bar{q}_{n+1} &= \bar{q}_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} , &
\bar{p}_{n+1} &= \bar{p}_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} , \\
q_{n+1} &= \bar{q}_{n+1} + h \, \tfrac{R_{\infty}}{2} \, \lambda , &
p_{n+1} &= \bar{p}_{n+1} + h \, \tfrac{R_{\infty}}{2} \, G .
\end{aligned}
```
The weights are `RU = RG = [1/2, R∞/2]` where the equations \eqref{eq:midpoint_projection_pre} and \eqref{eq:midpoint_projection_post} have $1$ and $R(\infty)$, so that $\lambda = 2 \lambda_{n+1/2}$.
The point of evaluation is the midpoint of $q_{n}$ and $q_{n+1}$, not the midpoint $\bar{q}_{n+1/2}$ of the perturbed points $\bar{q}_{n}$ and $\bar{q}_{n+1}$; the two agree where $R_{\infty} = 1$.
The residual holds the $s d$ components of the residual of `VPRK`, with $(\bar{q}_{n}, \bar{p}_{n})$ in place of $(q_{n}, p_{n})$ and with its elimination for a null vector, then $r_{s+1} = \hat{q} - q_{n+1}$ and $r_{s+2} = \vartheta (t_{n+1}, q_{n+1}, v_{0}) - p_{n+1}$, where $v_{0}$ is the velocity of the initial conditions of the problem, which no step updates.
The update evaluates the equations of the step at the solution of the system.
By default, the initial guess of $V_{n,i}$ is that of `VPRK` (controlled by `parent_initialguess`), that of $\hat{q}$ is the value at $t_{n} + h/2$, not at $t_{n+1}$, of the same Hermite polynomial (controlled by `initialguess`), and that of $\lambda$ is zero.
The tableau must give a parameter $R_{\infty}$, as for the symmetric projection, or the keyword `R∞` sets it.
The tests of the package measure no order of the method on an `IODEProblem`.
The method is not symplectic (known issue K4): on the massless charged particle, where $d = 2$, one step with `VPRKGauss(1)` has a relative defect of $\ext \vartheta$ that falls with the observed order 3.1 for $h$ from 0.4 to 0.1 (`scripts/package_projection_symplecticity.jl`).


### [Internal Stage Projection](@id sec:internal-stage-projection)

The internal-stage projection perturbs the internal stages of the Runge-Kutta method instead of the initial condition of the step.
One multiplier $\lambda_{n}$ per step moves every stage,
```math
\begin{equation}\label{eq:internal-stage-projection-stages}
\begin{aligned}
Q_{n,i} &= q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} + h \, \lambda_{n} , &
P_{n,i} &= p_{n} + h \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} + h \, G_{n} , \\
P_{n,i} &= \vartheta (Q_{n,i}) , &
G_{n} &= \sum \limits_{i=1}^{s} b_{i} \, \nabla \vartheta (Q_{n,i})^{T} \lambda_{n} ,
\end{aligned}
\end{equation}
```
and the end of the step,
```math
\begin{equation}\label{eq:internal-stage-projection-update}
\begin{aligned}
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} + h \, \big( 1 + R(\infty) \big) \, \lambda_{n} , \\
p_{n+1} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} + h \, \big( 1 + R(\infty) \big) \, G_{n} ,
\end{aligned}
\end{equation}
```
and is determined by the constraint
```math
0 = \phi (z_{n+1}) .
```
In $q$, this is the symmetric projection: a perturbation $h \lambda_{n}$ before the step and a projection $h R(\infty) \lambda_{n}$ after it.
In $p$, both corrections take the gradient $\nabla \vartheta$ as an average over the stages, not at $q_{n}$ and $q_{n+1}$.

**As implemented.** [`VPRKpInternal`](@ref) is a method of its own and computes the scheme \eqref{eq:internal-stage-projection-stages}, \eqref{eq:internal-stage-projection-update} in one nonlinear system.
The unknowns are $(V_{n,1}, \dotsc, V_{n,s}, \lambda_{n})$, in this order, and the size is $(s+1) d$.
At the stages, $\vartheta$, $f$ and $g$ take the arguments $(t_{n} + c_{i} h, Q_{n,i}, V_{n,i})$, with the nodes $c_{i}$ of the tableau of $q$ also for $P_{n,i}$ and $F_{n,i}$, and
```math
G_{n} = \sum \limits_{i=1}^{s} b_{i} \, g (t_{n} + c_{i} h, Q_{n,i}, V_{n,i}, \lambda_{n}) .
```
The residual is
```math
\begin{aligned}
r_{i} &= - \big( \vartheta (t_{n} + c_{i} h, Q_{n,i}, V_{n,i}) - p_{n} \big) + h \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} + h \, G_{n} , \hspace{3em} i = 1, \dotsc, s , \\
r_{s+1} &= - \big( \vartheta (t_{n+1}, q_{n+1}, \tilde{v}_{n+1}) - p_{n} \big) + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} + h \, ( 1 + R_{\infty} ) \, G_{n} ,
\end{aligned}
```
where $\tilde{v}_{n+1}$ is the velocity of the initial guess at $t_{n+1}$, which stays fixed during the solve.
A null vector acts on $r_{1}, \dotsc, r_{s}$ as for [`VPRK`](@ref).
The update is \eqref{eq:internal-stage-projection-update} with $R_{\infty}$ in place of $R(\infty)$.
By default (`HermiteExtrapolation`, overridable via `initialguess`), the initial guess of $V_{n,i}$ is the derivative at $t_{n} + c_{i} h$, and $\tilde{v}_{n+1}$ the derivative at $t_{n+1}$, of the Hermite polynomial of `VPRK`; the initial guess of $\lambda_{n}$ is zero.
The tableau must give a finite parameter $R(\infty)$ that agrees for $q$ and $p$, or the keyword `R∞` sets $R_{\infty}$; a tableau with $R(\infty) = 0$, such as `VPRKRadauIIA`, gives a singular step unless `R∞` is set to another value.
The tests of the package measure the order $2s$ of `VPRKpInternal(VPRKGauss(s))` on the Lotka-Volterra model for $s = 1$ and $s = 2$.
The method is not symplectic (known issue K71): on the massless charged particle, where $d = 2$, one step with `VPRKGauss(1)` has a relative defect of $\ext \vartheta$ that falls with the observed order 3.1 for $h$ from 0.4 to 0.1 (`scripts/package_projection_symplecticity.jl`).


### [Legendre Projection](@id sec:legendre-projection)

The Legendre projection uses no multiplier.
It keeps the stages of the Runge-Kutta method,
```math
\begin{equation}\label{eq:legendre-projection-stages}
\begin{aligned}
Q_{n,i} &= q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} , &
P_{n,i} &= p_{n} + h \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} ,
\end{aligned}
\end{equation}
```
but does not impose the constraint $P_{n,i} = \vartheta (Q_{n,i})$ at each stage.
Instead, the first $s-1$ moments of the constraint vanish,
```math
\begin{equation}\label{eq:legendre-projection-moments}
0 = \sum \limits_{j=1}^{s} \bar{b}_{j} \, \bar{c}_{j}^{\, i-1} \, \big( \vartheta (Q_{n,j}) - P_{n,j} \big) ,
\hspace{3em}
i = 1, \dotsc, s-1 ,
\end{equation}
```
which is the same as orthogonality, in the quadrature of the tableau of $p$, to the Legendre polynomials of degree $0, \dotsc, s-2$.
The constraint at the end of the step takes the place of the last moment,
```math
\begin{equation}\label{eq:legendre-projection-update}
\begin{aligned}
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} , &
p_{n+1} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} , &
0 &= \phi (z_{n+1}) .
\end{aligned}
\end{equation}
```

**As implemented.** [`VPRKpLegendre`](@ref) is a method of its own and computes the scheme \eqref{eq:legendre-projection-stages}, \eqref{eq:legendre-projection-moments}, \eqref{eq:legendre-projection-update} in one nonlinear system.
The unknowns are $(Y_{n,1}, Z_{n,1}, V_{n,1}, \dotsc, Y_{n,s}, Z_{n,s}, V_{n,s}, \hat{q}, \hat{p})$, in this order, where $\hat{q}$ and $\hat{p}$ stand for $q_{n+1}$ and $p_{n+1}$, and the size is $(3s+2) d$.
The stages are $Q_{n,i} = q_{n} + h Y_{n,i}$ and $P_{n,i} = p_{n} + h Z_{n,i}$, with $\Phi_{n,i} = \vartheta (t_{n} + c_{i} h, Q_{n,i}, V_{n,i})$ and $F_{n,i} = f (t_{n} + c_{i} h, Q_{n,i}, V_{n,i})$, where $c_{i}$ are the nodes of the tableau of $q$.
The residual holds, in this order, the blocks
```math
\begin{aligned}
& Y_{n,i} - \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} , && i = 1, \dotsc, s , \\
& Z_{n,i} - \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} , && i = 1, \dotsc, s , \\
& \sum \limits_{j=1}^{s} \bar{b}_{j} \, \bar{c}_{j}^{\, i-1} \, \big( \Phi_{n,j} - P_{n,j} \big) , && i = 1, \dotsc, s-1 , \\
& \vartheta (t_{n+1}, \hat{q}, \tilde{v}_{n+1}) - \hat{p} , \\
& q_{n} - \hat{q} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} , \\
& p_{n} - \hat{p} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} ,
\end{aligned}
```
where $\tilde{v}_{n+1}$ is the velocity of the initial guess at $t_{n+1}$, which stays fixed during the solve.
The update computes $q_{n+1}$ and $p_{n+1}$ from the two sums of \eqref{eq:legendre-projection-update}, not from $\hat{q}$ and $\hat{p}$.
By default (`HermiteExtrapolation`, overridable via `initialguess`), the initial guess comes from the Hermite polynomial of [`VPRK`](@ref): its values $\tilde{Q}_{i}$, $\tilde{P}_{i}$ and its derivative $V_{n,i}$ at $t_{n} + c_{i} h$ give $Y_{n,i} = ( \tilde{Q}_{i} - q_{n} ) / h$ and $Z_{n,i} = ( \tilde{P}_{i} - p_{n} ) / h$, and its values at $t_{n+1}$ give $\hat{q}$ and $\hat{p}$.
The tableau needs only what `VPRK` needs; the method uses no $R(\infty)$ and ignores a null vector.
The tests of the package measure the order $2s$ of `VPRKpLegendre(VPRKGauss(s))` on the Lotka-Volterra model for $s = 1$ and $s = 2$.
The method is not symplectic (known issue K71): on the massless charged particle, where $d = 2$, one step with `VPRKGauss(1)` has a relative defect of $\ext \vartheta$ that falls with an observed order between 3.3 and 3.5 for $h$ from 0.4 to 0.1 (`scripts/package_projection_symplecticity.jl`).
