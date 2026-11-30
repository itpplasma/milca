# Animated particles and Eulerian free streaming

The first representation comparison solves

\[
\partial_t f+v\partial_x f=0,\qquad
x\in\mathbb R/(2\pi\mathbb Z),\quad v\in[-1,1].
\]

Velocity is constant, the electric field is prescribed zero, and no velocity
boundary condition is required. The demo starts from
\(f_0(x,v)=1+\tfrac12\cos x\). All quantities are nondimensional, and the
plotted density is \(n(x)=\tfrac12\int_{-1}^1 f(x,v)\,dv\). There is no
particle deposit, field solve, gather or field feedback.

## Numerical carriers and derivatives

The Eulerian state stores finite Fourier coefficients in position and
piecewise-linear coefficients on a velocity mesh. The linear free-streaming
operator is diagonal in each Fourier mode and velocity node. The solver
applies its rotation propagator to the supplied initial coefficients, without
evaluating the analytic distribution. This exact subflow has no time-stepping
error.
Velocity reconstruction and floating-point arithmetic still introduce errors.
Arbitrary finite Fourier/P1 initial data are admitted. The error of projecting
an external distribution into that model is not included.

The particles carry deterministic tensor midpoint quadrature weights from the
same initial data and move along unwrapped characteristics. Wrapping position
onto the plot is a display operation. Marker area represents the fixed weight,
and tracked cohorts show individual motion. These are characteristic
particles, with no Monte Carlo confidence claim.

FortSym retains the definitions and emits the characteristic and Fourier
propagator primal/JVP/VJP families. Unwrapped motion and the propagator are
smooth in their declared finite inputs. A wrapped coordinate has a chart jump
at a period crossing, and the derivative of that display jump is not a
production derivative. The emitted VJPs use Euclidean input/output pairings.
Mesh, integer Fourier degree, quadrature counts and cohort selection are fixed discrete choices.
Certified continuous density derivatives and parameter-derivative enclosures
are not provided. A tested nodal derivative is not such an enclosure.

## Continuous distribution enclosure

The checker encloses the nodal rotations using FortNum outward arithmetic.
For each initial velocity cell and spatial harmonic, define

\[
P_k(x,v,t)=a_k(v)\cos(k(x-vt))+b_k(v)\sin(k(x-vt)).
\]

The initial coefficients are linear on that cell. With \(h\) its width,

\[
|\partial_v^2P_k|\le M_k(t)
=2|kt|(|a_k'|+|b_k'|)
+(kt)^2\max_{\text{cell endpoints}}(|a_k|+|b_k|).
\]

The difference between this physical harmonic and its nodal linear
interpolant is at most \(M_kh^2/8\). The mode remainders are summed with the
enclosed nodal arithmetic. The bound applies to the physical harmonic, and
\(M_k\) does not bound the sum of the two rotated coefficient
curvatures. Density enclosures integrate the pointwise bound over velocity.
No exact solution enters the checker. The free-streaming propagator supplies
the a priori derivative estimate.

The density panel compares the Eulerian result with Fourier moments of the
weighted particles. These are weak observables, and the particle Dirac measure
has no pointwise distribution enclosure. Particle quadrature, arithmetic and
continuum velocity interpolation have distinct budgets. Connected plot bands
include an additional chord remainder over their entire displayed segments.
For a retained degree \(K\), the particle curve is the Fourier polynomial
with mean \(\sum_p w_p/(4\pi)\), cosine coefficients
\(\sum_p w_p\cos(kx_p)/(2\pi)\) and analogous sine coefficients.
The position midpoint count must exceed \(2K\), and velocity quadrature
subdivisions stay inside each original P1 cell. The admitted continuum
retains its finite spatial degree under free streaming, so an enclosed
quadrature error for that projection can enclose its true density.
Arbitrary supplied initial coefficients may give signed quadrature weights.
The demo's initial distribution is at least \(1/2\), so its markers have
positive weights and an area interpretation. Positivity is not inferred for
arbitrary packets.
Heatmaps display candidate centers, and the companion velocity slice displays
the full distribution enclosure. Rendering pixels are not a separately proved
physical observable.

## Verification

Independent higher-precision tests evaluate translated arbitrary Fourier/P1
initial data off mesh nodes, including nonuniform meshes and several modes.
Derivative tests check independent directional derivatives and adjoint
pairings. The analytical density of the demo,
\(1+\tfrac12(\sin t/t)\cos x\), with its continuous value at \(t=0\),
is a benchmark oracle, not a candidate or checker input.
