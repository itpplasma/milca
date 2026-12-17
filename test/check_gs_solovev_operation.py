"""The Solov'ev operation milca_gs_solovev_fixed from JAX, PyTorch and Warp.

usage: check_gs_solovev_operation.py LIBRARY

Checks the fortad gradient kit (central differences, adjoint identity,
unmodified inputs), then the gradients of one loss from all three frameworks
against the operation's own VJP. Exits 77 (skipped) without fortad with fixed
inputs, JAX, PyTorch or Warp.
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
if not hasattr(fortad.Operation, "differentiable"):
    print("skipped: fortad without fixed inputs")
    sys.exit(77)

jax.config.update("jax_enable_x64", True)
wp.config.quiet = True
op = fortad.load(sys.argv[1]).op("milca_gs_solovev_fixed")
assert op.fixed == {"contour"}

# Miller D shape (R0 = 1, eps 0.32, kappa 1.7, delta 0.33); Fortran
# contour(2, nb) and points(2, ns) are Python (nb, 2) and (ns, 2).
t = 2*np.pi*np.arange(64)/64
contour = np.stack([1 + 0.32*np.cos(t + np.arcsin(0.33)*np.sin(t)),
                    0.32*1.7*np.sin(t)], axis=1)
phi = 2*np.pi*(np.arange(8) + 0.3)/8
points = np.stack([1 + 0.15*np.cos(phi), 0.013 + 0.3*np.sin(phi)], axis=1)
theta = np.array([-1.155, 0.155, 1.0])

errors = check_operation(op, [contour, theta, points], adjoint_rtol=1e-10)
print(f"check_operation: adjoint {errors['adjoint']:.2e}, "
      f"finite difference {errors['finite_difference']:.2e}")

w = np.cos(np.arange(8.0))
u = np.array([0.3, -1.1, 0.6, 0.9])
_, theta_ref, points_ref = op.vjp([contour, theta, points], [w, u])


def compare(name, got_theta, got_points):
    error = max(np.max(np.abs(got_theta - theta_ref))/np.max(np.abs(theta_ref)),
                np.max(np.abs(got_points - points_ref))/np.max(np.abs(points_ref)))
    print(f"{name}: gradient relative to the VJP {error:.2e}")
    assert error < 1e-12, name


f = fortad.jax.function(op)
jnp = jax.numpy


def loss(theta, points):
    psi, axis = f(contour, theta, points)
    return jnp.sum(w*psi) + jnp.sum(u*axis)


compare("jax", *jax.jit(jax.grad(loss, argnums=(0, 1)))(theta, points))

g = fortad.torch.function(op)
theta_t = torch.tensor(theta, requires_grad=True)
points_t = torch.tensor(points, requires_grad=True)
psi, axis = g(torch.tensor(contour), theta_t, points_t)
((torch.tensor(w)*psi).sum() + (torch.tensor(u)*axis).sum()).backward()
compare("torch", theta_t.grad.numpy(), points_t.grad.numpy())
try:
    g(torch.tensor(contour, requires_grad=True), theta_t, points_t)
    raise AssertionError("torch accepted a gradient of the fixed contour")
except fortad.DerivativeUnavailable:
    pass

h = fortad.warp.function(op)
theta_w = wp.array(theta, dtype=wp.float64, device="cpu", requires_grad=True)
points_w = wp.array(points, dtype=wp.float64, device="cpu", requires_grad=True)
with wp.Tape() as tape:
    psi, axis = h(wp.array(contour, dtype=wp.float64, device="cpu"), theta_w, points_w)
tape.backward(grads={psi: wp.array(w, dtype=wp.float64, device="cpu"),
                     axis: wp.array(u, dtype=wp.float64, device="cpu")})
compare("warp", theta_w.grad.numpy(), points_w.grad.numpy())

try:
    op(contour[::-1].copy(), theta, points)
    raise AssertionError("clockwise contour accepted")
except fortad.InvalidInput as error:
    print(f"clockwise contour: {error}")
print("PASS")
