"""
Regression tests for a DV ``offset`` combined with linear constraints.

An active linear constraint must be enforced about the correct intercept regardless of a DV offset.
SNOPT is the only backend that evaluates linear-constraint rows internally (as ``A @ x_opt`` in
optimizer space, where a DV offset shifts the row value); the other wrappers evaluate linear
constraints in user space via ``evaluateLinearConstraints`` (where the offset is already applied).
These tests cover both code paths, and both of SNOPT's sub-cases:

* ``test_scaling_with_nonlinear_constraint``: a nonlinear constraint is present alongside the linear one.
  Parameterized over DV scale/offset, constraint scale and objective scale; also checks the multipliers,
  which SNOPT once dropped for linear rows.
* ``test_offset_all_linear``: an all-linear problem with two linear constraints, so SNOPT has no nonlinear
  rows at all.

In every case the user-space optimum (and multipliers) must be invariant to the scaling and offset.
"""

# Standard Python modules
import unittest

# External modules
import numpy as np
from numpy.testing import assert_allclose
from parameterized import parameterized

# First party modules
from pyoptsparse import OPT, Optimization


def _objective(x):
    """Paraboloid centered at (2, 2); returns the value and its gradient."""
    value = (x[0] - 2.0) ** 2 + (x[1] - 2.0) ** 2
    grad = np.array([2.0 * (x[0] - 2.0), 2.0 * (x[1] - 2.0)])
    return value, grad


def nonlinear_objfunc(xdict):
    x = xdict["x"]
    value, _ = _objective(x)
    return {"obj": value, "nlcon": np.array([x[0] ** 2 + x[1] ** 2])}, False


def nonlinear_sens(xdict, funcs):
    x = xdict["x"]
    _, grad = _objective(x)
    return {"obj": {"x": grad}, "nlcon": {"x": np.array([[2.0 * x[0], 2.0 * x[1]]])}}, False


def linear_objfunc(xdict):
    value, _ = _objective(xdict["x"])
    return {"obj": value}, False


def linear_sens(xdict, funcs):
    _, grad = _objective(xdict["x"])
    return {"obj": {"x": grad}}, False


def options(optName, tag):
    if optName == "SNOPT":
        return {
            "Major feasibility tolerance": 1e-8,
            "Major optimality tolerance": 1e-8,
            "Print file": f"lincon_offset_{tag}_SNOPT.out",
            "Summary file": f"lincon_offset_{tag}_SNOPT_summary.out",
        }
    if optName == "IPOPT":
        return {"print_level": 0, "output_file": f"lincon_offset_{tag}_IPOPT.out"}
    return {}


class TestLinearConstraintOffset(unittest.TestCase):
    """A DV offset must not move the optimum of a problem with an active linear constraint.

    Both problems minimize the paraboloid centered at (2, 2) subject to the active linear constraint
    ``x + y <= 1``, whose true optimum is (0.5, 0.5). If the offset shifts the enforced linear bound,
    the constraint effectively deactivates and the solver returns the unconstrained minimum (2, 2).
    """

    @staticmethod
    def optimize(optName, optProb, sens, tag):
        try:
            opt = OPT(optName, options=options(optName, tag))
        except ImportError as e:
            raise unittest.SkipTest(f"Optimizer not available: {optName}") from e
        return opt(optProb, sens=sens)

    @staticmethod
    def nonlinear_plus_linear(offset, dvScale=1.0, conScale=(1.0, 1.0), objScale=1.0):
        # The nonlinear constraint (x^2 + y^2 <= 100) is inactive; the linear x + y <= 1 is active with
        # multiplier -3 (SNOPT sign convention), since grad f = (-3, -3) at (0.5, 0.5).
        optProb = Optimization("nonlinear_plus_linear", nonlinear_objfunc)
        optProb.addVarGroup("x", 2, lower=-50.0, upper=50.0, value=0.0, offset=offset, scale=dvScale)
        optProb.addObj("obj", scale=objScale)
        optProb.addConGroup("nlcon", 1, upper=100.0, wrt=["x"], scale=conScale[0])
        optProb.addConGroup(
            "lincon", 1, upper=1.0, wrt=["x"], linear=True, jac={"x": np.array([[1.0, 1.0]])}, scale=conScale[1]
        )
        return optProb

    @staticmethod
    def two_linear(offset):
        # All-linear: c0 is loose/inactive; the binding c1 (x + y <= 1) must be enforced correctly under
        # the offset.
        optProb = Optimization("two_linear", linear_objfunc)
        optProb.addVarGroup("x", 2, lower=-50.0, upper=50.0, value=0.0, offset=offset)
        optProb.addObj("obj")
        optProb.addConGroup("c0", 1, upper=100.0, wrt=["x"], linear=True, jac={"x": np.array([[1.0, -1.0]])})
        optProb.addConGroup("c1", 1, upper=1.0, wrt=["x"], linear=True, jac={"x": np.array([[1.0, 1.0]])})
        return optProb

    @parameterized.expand(
        [
            (f"{optName}_{name}", optName, offset, dvScale, conScale, objScale)
            for optName in ["SNOPT", "SLSQP", "IPOPT"]
            for name, offset, dvScale, conScale, objScale in [
                ("unscaled", 0.0, 1.0, (1.0, 1.0), 1.0),
                ("dv_scale", 0.0, 5.0, (1.0, 1.0), 1.0),
                ("dv_offset", 3.0, 1.0, (1.0, 1.0), 1.0),
                ("con_scale", 0.0, 1.0, (0.01, 10.0), 1.0),
                ("obj_scale", 0.0, 1.0, (1.0, 1.0), 0.01),
                ("combined", 3.0, 5.0, (0.01, 10.0), 0.01),
            ]
        ]
    )
    def test_scaling_with_nonlinear_constraint(self, label, optName, offset, dvScale, conScale, objScale):
        optProb = self.nonlinear_plus_linear(offset, dvScale=dvScale, conScale=conScale, objScale=objScale)
        sol = self.optimize(optName, optProb, nonlinear_sens, f"nl_{label}")
        assert_allclose(sol.xStar["x"], [0.5, 0.5], atol=1e-5, rtol=1e-5)
        assert_allclose(sol.fStar, 4.5, atol=1e-5, rtol=1e-5)
        # SLSQP does not report multipliers; IPOPT uses the opposite sign convention to SNOPT
        if optName != "SLSQP":
            lambda_sign = -1.0 if optName == "IPOPT" else 1.0
            assert_allclose(lambda_sign * sol.lambdaStar["nlcon"], 0.0, atol=1e-5)
            assert_allclose(lambda_sign * sol.lambdaStar["lincon"], -3.0, atol=1e-5, rtol=1e-5)

    @parameterized.expand(["SNOPT", "SLSQP", "IPOPT"])
    def test_offset_all_linear(self, optName):
        for offset in (0.0, 3.0):
            sol = self.optimize(optName, self.two_linear(offset), linear_sens, "lin")
            assert_allclose(sol.xStar["x"], [0.5, 0.5], atol=1e-5, rtol=1e-5)


if __name__ == "__main__":
    unittest.main()
