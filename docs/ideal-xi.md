# Displacement energy

`milca_ideal_xi` evaluates the plasma-volume second variation of the
map lane's fixed-pressure (`gamma=0`) frozen-in energy. It takes physical
displacement gradients and builds no global matrix. It supplies neither a global
stability eigenproblem nor a continuous bound. An external-kink threshold also
needs the vacuum and surface terms.

Both map and xi generators use `milca_symbolic_ideal:frozen_energy`:

\[
w(F)=\frac{|F B|^2}{2\mu_0\det F}-p\det F,\qquad \det F>0.
\]

Here the reference coordinates are physical Cartesian coordinates, so the
reference map is the identity, B is the reference magnetic field, and p is
frozen pressure. This is the map lane's pressure constraint. An adiabatic
compressional energy is a separate model.

For A = grad xi and C = grad eta, the local Hessian is

\[
\begin{split}
L_4(A,C)={}&\frac{(AB)\cdot(CB)}{\mu_0}
-\frac{(B\cdot AB)\operatorname{tr}C
       +(B\cdot CB)\operatorname{tr}A}{\mu_0}\\
&+\left(\frac{B^2}{2\mu_0}-p\right)
       \operatorname{tr}A\operatorname{tr}C
+\left(\frac{B^2}{2\mu_0}+p\right)\operatorname{tr}(AC).
\end{split}
\]

`gen/gen_ideal_xi.f90` differentiates the retained energy twice, sets
F=I, and proves all 81 coefficients equal to this independently written
formula with FortSym's exact zero test. A further exact test checks the
contraction. UNKNOWN and probe results fail. Production leaves, with JVP/VJP in
B, p, mu0 and both gradients, are emitted from the differentiated energy in FP64
and FP32 from one implementation include. FP64 is the default kind.

`xi_gradient_n(n,R,xi,dr,dz,A,status)` constructs the physical gradient
for amplitudes proportional to exp(+i n phi), with local orthonormal
components ordered **(R, phi, Z)** and gradient columns **(R, phi, Z)**.
The toroidal column is

\[
A_{:,\phi}=R^{-1}(in\xi_R-\xi_\phi,
                         in\xi_\phi+\xi_R,
                         in\xi_Z)^T.
\]

The two basis-rotation terms are essential. The constructor rejects R<=0 and
nonfinite inputs or jets, and regularity at the cylindrical axis is not
handled. The components are taken in a local orthonormal frame. This order
differs from the core evaluator's (R,Z,phi), so a core sampler must reorder
explicitly.

`xi_bilinear(B,p,mu0,A,C)` extends L4 sesquilinearly, conjugating C.
`xi_volume_energy` reduces caller-supplied physical volume weights times
L4(A,A)/2 with OpenMP, fixed-size stack scratch, and no allocation in its
quadrature loop. For one complex Fourier amplitude its output is

\[
\delta W_{n,\mathrm{complex}}=\tfrac12\int L_4(A,A^*)\,dV.
\]

Weights include the toroidal integration period. For the physical
perturbation Re[xi_n exp(i n phi)] with nonzero n, the real-mode energy is
one half of that complex-amplitude result. For n=0 with real coefficients,
the result is already the physical energy. Inertia uses the same convention.
The volume consumer rejects negative weights, nonpositive mu0 and nonfinite
inputs. Results are candidates without equilibrium-residual, quadrature or
discretization bounds.

The batch work is O(Nq), with fixed-size scratch per thread and no global
Hessian storage.

The native test compares all coefficients with the emitted map Hessian and
checks an independent tensor contraction, Hermitian pairing, JVP/VJP duality
and central differences in both kinds, Cartesian finite differences of the
cylindrical frame and the n=1 translation null jet.
The screw-pinch rigid helical translation gives the raw map plasma Hessian
q^2 (mu0=1, q=k Bz), matching the plasma piece used by the existing external
kink test. An axial shear-Alfven jet checks k^2 Bz^2/mu0 and the factor 1/2.
These analytic limits take priority over code comparisons.

## Frozen-in energy and batched form

`gen/milca_symbolic_ideal.f90` defines the frozen-in energy density
\(w(F)=|Fb|^2/(2\mu_0 J)-pJ\), \(J=\sigma\det F\): \(B=Fb/J\) is the
push-forward of a closed flux density \(b\), so B stays divergence-free and
every label keeps its flux. The map, xi and current-sheet generators use it.
The adiabatic extension and the Eulerian delta-W form used for global
stability are in `gen/gen_ideal_dw.f90`
([stability.md](stability.md#global-3d-ideal-mhd-stability-p1e)).

`xi_bilinear_batch(n,inputs,outputs)` has FP64, FP32 and
FP32-input/FP64-output overloads over the generated elemental leaves. Its SoA
input columns are B(3), p, mu, A(3,3), C(3,3) (column-major), then 23 tangent
entries and one cotangent. The 25 output columns are value, JVP and VJP(23).

The `ideal_mhd_batch_mixed_refinement` test uses FortNum's stage policy,
precision storage and defect correction on a manufactured transverse Alfvén
mode. The strict FP64 residual uses the generated KS3 action with independent
coefficient B^2 k^2/mu. For this condition-one operator the relative state error
equals the relative residual, so the gate follows the 1e-6 stopping test.
FP16/BF16 store candidate coefficients, with FP32 compute and FP64 corrections
and residuals. This limiting case does not admit mixed precision for the full
constrained equilibrium or S0 solver.
