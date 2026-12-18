"""The free-boundary operation milca_gs_free from JAX, PyTorch and Warp.

usage: check_gs_free_operation.py LIBRARY

Checks the fortad gradient kit (central differences, adjoint identity,
unmodified inputs), then the gradients of one loss from all three frameworks
against the operation's own VJP, the fixed inputs and the fixed output errors,
an event and a clockwise outer curve. Exits 77 (skipped) without fortad, JAX,
PyTorch or Warp, and fails with a fortad that lacks fixed outputs.
"""
import sys

try:
    import numpy as np
    import fortad
    import fortad.jax
    import fortad.torch
    import fortad.warp
    import jax
    import torch
    import warp as wp
    from fortad.testing import check_operation
except ImportError as error:
    print(f"skipped: {error}")
    sys.exit(77)
# An old fortad is a broken environment, not a missing optional tool.
if not hasattr(fortad.Operation, "differentiable_outputs"):
    print("FAIL: fortad without fixed outputs; install fortad from git main")
    sys.exit(1)

jax.config.update("jax_enable_x64", True)
wp.config.quiet = True
op = fortad.load(sys.argv[1]).op("milca_gs_free")
assert op.fixed == {"gamma_c", "chain", "coils", "incidence", "knots", "targets",
                    "hints", "seed", "segments", "config"}
assert op.fixed_outputs == {"errors"}

# Circular plasma at aspect ratio 4 between a vertical-field pair and a
# quadrupole, boundary flux the mean over 16 targets, P2 (the 'target'
# fixture of test_gs_free_operation.f90). Fortran shapes (2, n) are (n, 2).
mu0 = 4e-7*np.pi
r0, a = 2.0, 0.5


def ring(n, radius, shift=0.0):
    t = 2*np.pi*(np.arange(n) + shift)/n
    return np.stack([r0 + radius*np.cos(t), radius*np.sin(t)], axis=1)


gamma_c, chain, targets = ring(64, 2*a), ring(48, a), ring(16, a, 0.5)
coils = np.array([[3*r0, 1.5*r0, 0.1, 0.1, 1], [3*r0, -1.5*r0, 0.1, 0.1, 1],
                  [r0, 3*a, 0.1, 0.1, 1], [r0, -3*a, 0.1, 0.1, 1],
                  [r0 + 3*a, 0, 0, 0, 1], [r0 - 3*a, 0, 0, 0, 1]], dtype=float)
incidence = np.array([[1, 1, 0, 0, 0, 0], [0, 0, 1, 1, -1, -1]], dtype=float)
knots = np.array([0.0, 1.0])
hints = np.array([[r0, 0.0]])
seed = np.array([r0, 0.8*a, 0.8*a, 3e5])
segments = np.array([[r0 + 0.2, 0.05, r0 + 0.9, 0.05], [r0 - 0.03, -0.9, r0 - 0.03, -0.1]])
config = np.array([1.0, 0.4, 0.4])
currents = np.array([-3.5e5, 2e4])
pp = (0.6/(mu0*r0)*np.array([1.0, -1.0, 0.0, 0.0]))[None, :]
ff = (0.6*r0*np.array([1.0, -1.0, 0.0, 0.0]))[None, :]
points = np.array([[r0 + 0.1, 0.1], [r0 - 0.2, -0.15], [r0 + 0.31, 0.27], [r0 + 0.6, -0.3]])
f_vac = np.array([2*r0])
fixed = [gamma_c, chain, coils, incidence, knots, targets, hints, seed, segments, config]
ints = dict(nx=0, nr=12, order=2, mode=3, sign=1)


def inputs(currents=currents, pp=pp, ff=ff, points=points, f_vac=f_vac):
    return fixed + [currents, pp, ff, points, f_vac]


# The kit steps every input by step times the largest input (3e5 A): an
# absolute step of 1e-6 keeps the points inside their cells.
scale = max(np.max(np.abs(x)) for x in inputs())
errors = check_operation(op, inputs(), ints, step=1e-6/scale, adjoint_rtol=1e-10,
                         fd_rtol=1e-5)
print(f"check_operation: adjoint {errors['adjoint']:.2e}, "
      f"finite difference {errors['finite_difference']:.2e}")

outputs = op.value(inputs(), ints)
names = [o.name for o in op.outputs]
rng = np.random.default_rng(3)
weights = [rng.standard_normal(o.shape)/np.max(np.abs(o), initial=1.0) for o in outputs]
weights[names.index("errors")][...] = 0
reference = op.vjp(inputs(), weights, ints)[-5:]


def compare(name, got):
    error = max(np.max(np.abs(g - r))/np.max(np.abs(r)) for g, r in zip(got, reference))
    print(f"{name}: gradient relative to the VJP {error:.2e}")
    assert error < 1e-12, name


f = fortad.jax.function(op)
jnp = jax.numpy


def loss(currents, pp, ff, points, f_vac):
    result = f(*inputs(currents, pp, ff, points, f_vac), **ints)
    return sum(jnp.sum(w*o) for w, o in zip(weights, result))


compare("jax", jax.jit(jax.grad(loss, argnums=(0, 1, 2, 3, 4)))(currents, pp, ff, points,
                                                                   f_vac))

g = fortad.torch.function(op)
leaves = [torch.tensor(x, requires_grad=True) for x in (currents, pp, ff, points, f_vac)]
result = g(*[torch.tensor(x) for x in fixed], *leaves, **ints)
assert not result[names.index("errors")].requires_grad
sum((torch.tensor(w)*o).sum() for w, o in zip(weights, result)).backward()
compare("torch", [x.grad.numpy() for x in leaves])
try:
    g(*[torch.tensor(x) for x in fixed[:1]], torch.tensor(chain, requires_grad=True),
      *[torch.tensor(x) for x in fixed[2:]], *leaves, **ints)
    raise AssertionError("torch accepted a gradient of the fixed chain")
except fortad.DerivativeUnavailable:
    pass

h = fortad.warp.function(op)
device = "cpu"
leaves = [wp.array(x, dtype=wp.float64, device=device, requires_grad=True)
          for x in (currents, pp, ff, points, f_vac)]
with wp.Tape() as tape:
    result = h(*[wp.array(x, dtype=wp.float64, device=device) for x in fixed], *leaves,
               **ints)
assert not result[names.index("errors")].requires_grad
tape.backward(grads={o: wp.array(w, dtype=wp.float64, device=device)
                     for o, w, n in zip(result, weights, names) if n != "errors"})
compare("warp", [x.grad.numpy() for x in leaves])

# The fixed output errors has no derivative.
bad = [w.copy() for w in weights]
bad[names.index("errors")][1] = 1.0
try:
    op.vjp(inputs(), bad, ints)
    raise AssertionError("cotangent of errors accepted")
except fortad.DerivativeUnavailable as error:
    print(f"errors cotangent: {error}")

# Two limiter points at one place tie: the value exists, the derivative not.
tie = dict(ints, mode=2)
limited = inputs()
limited[5] = np.array([[1.55, 0.0], [1.55, 0.0]])
op.value(limited, tie)
try:
    op.vjp(limited, weights, tie)
    raise AssertionError("tied limiter points accepted")
except fortad.DerivativeUnavailable as error:
    print(f"tied limiters: {error}")

clockwise = inputs()
clockwise[0] = gamma_c[::-1].copy()
try:
    op.value(clockwise, ints)
    raise AssertionError("clockwise gamma_c accepted")
except fortad.InvalidInput as error:
    print(f"clockwise gamma_c: {error}")
print("PASS")
