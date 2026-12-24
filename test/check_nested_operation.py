"""The nested equilibrium operation milca_nested_fixed from JAX.

usage: check_nested_operation.py LIBRARY

With prescribed iota and with prescribed current: the VJP against the JVP through
the C entries, unmodified inputs, jax.grad against the VJP. test_nested_operation
has the differences. Exits 77 (skipped) without fortad or JAX.
"""
import sys

try:
    import numpy as np
    import fortad
    import fortad.jax
    import jax
except ImportError as error:
    print(f"skipped: {error}")
    sys.exit(77)

jax.config.update("jax_enable_x64", True)
op = fortad.load(sys.argv[1]).op("milca_nested_fixed")
grid = {"nfp": 2, "mpol": 3, "ntor": 1, "elements": 5, "degree": 5, "ns": 11}

# Modes (0,0), (0,1), (1,-1), (1,0), (1,1), (2,-1), ... of cos and sin(m theta - n nfp phi)
edge_r, edge_z = np.zeros((2, 11))
edge_r[[0, 1, 2, 3]] = 5.0, 0.12, 0.1, 1.0
edge_z[[1, 2, 3]] = 0.1, -0.08, 1.2
pressure, phiedge = np.array([2e4, -2e4]), np.array([6.0])

for ncurr, drive in ((0, np.array([0.45, 0.12])), (1, np.array([0.0, 2.4e6, -1.0e6]))):
    inputs = [edge_r, edge_z, drive, pressure, phiedge]
    ints = {"ncurr": ncurr, **grid}
    saved = [x.copy() for x in inputs]
    rng = np.random.default_rng(1)
    tangents = [rng.uniform(-1, 1, x.shape)*np.abs(x) for x in inputs]
    outputs, changes = op.jvp(inputs, tangents, ints)
    weights = [rng.uniform(-1, 1, a.shape) for a in outputs]
    expected = op.vjp(inputs, weights, ints)
    along = sum(np.vdot(w, d) for w, d in zip(weights, changes))
    error = abs(sum(np.vdot(g, t) for g, t in zip(expected, tangents))/along - 1)
    print(f"ncurr {ncurr}: VJP against JVP {error:.2e}")
    assert error < 1e-9, "adjoint"
    assert all(np.array_equal(x, y) for x, y in zip(inputs, saved)), "modified input"
    f = fortad.jax.function(op)

    def loss(*x):
        return sum(jax.numpy.sum(w*a) for w, a in zip(weights, f(*x, **ints)))

    for got, want in zip(jax.grad(loss, argnums=range(5))(*inputs), expected):
        assert np.max(np.abs(got - want)) <= 1e-10*np.max(np.abs(want)), "jax.grad"
print("PASS")
