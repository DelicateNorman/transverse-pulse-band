"""Verify constants for the exterior-site comparison and time steps."""

from flint import arb as A, arb_mat as M, ctx

ctx.prec = 144


def require(b):
    if not b:
        raise ArithmeticError("inequality failed")


k = A("12.89")
b = 1 / k.sinh() ** 2
x = 2 * (-k).exp() + 13 * b
y = 13 * (4 * (-3 * k).exp() + b)
print("background, adjacent and distant integrals", *(z.str(8) for z in (b, x, y)))
require(b < A("3e-11") and x < A("5.1e-6") and y < A("3.4e-10"))
require(4 * (-k).exp() + b < A("1.1e-5"))
require((A(13) / 8).exp() * (1 + 64 * (1 + b)).sqrt() < 42)
require(42 * (2 + 64 * A("1.1e-5")).sqrt() < 60)
require(
    42 * 4 * 17 * x < A(".016") and 13 * 72 * x < A(".005") and 13 * 16 * y < A("8e-8")
)
require(13 * 16 * x < A(".0011") and 13 * 21 * y < A("1e-7"))
D = M([[1, "-.016", 0], [-4, ".995", "-8e-8"], [0, "-.0011", ".9999999"]])
# Structural inverse positivity follows by a positive strict supersolution.
for rhs, upper in [
    ((60, 22, "4.25"), (65, 300, 5)),
    ((0, "4e-7", "5e-7"), ("1e-8", "5e-7", "6e-7")),
]:
    margin = D * M([[v] for v in upper]) - M([[v] for v in rhs])
    print("margins", *[margin[j, 0].str(9) for j in range(3)])
    require(all(margin[j, 0] > 0 for j in range(3)))
require(4 * 6 * (1 / A(".25").cos() ** 2 + b) < 26 and A("6.5").exp() < 700)
require(A("5.99e-5") / A("1.28") ** 6 > A("6e-6"))
print("time Taylor and determinant margins passed")
