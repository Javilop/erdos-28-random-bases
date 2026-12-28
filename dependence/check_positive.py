"""Numerical checks of Theorem S1. Decimal arithmetic, not proof by intervals."""
from decimal import Decimal as D, getcontext

getcontext().prec = 72
half = D("0.5")
tol = D("1e-60")


def check(ok, *message):
    if not ok:
        raise ArithmeticError(message)


def rate(x, mean):
    return mean - x + x * (x / mean).ln()


def root(f, left, right):
    check(f(left) <= 0 <= f(right), left, right)
    for _ in range(225):
        mid = (left + right) / 2
        if f(mid) <= 0:
            left = mid
        else:
            right = mid
    return (left + right) / 2


def curve(a):
    high = 2*a + 3
    L = root(lambda m: rate(a, m)-1, a, high)
    b = root(lambda x: rate(x, L)-1, L, 3*L)
    check(abs(rate(a, L)-1) < tol and abs(rate(b, L)-1) < tol)
    return L, b


def check_second(a, L, b, u):
    tau = (half - u*(a/L).ln()) / (1 - a/L)
    cap = (half - (1 - b/L)*tau) / (b/L).ln()
    for x, t in [(a, u), (b, cap)]:
        check(abs(t*(x/L).ln() + (1-x/L)*tau - half) < tol)
        sign = D(-1 if x == a else 1)
        check((t + sign/10)*(x/L).ln() + (1-x/L)*tau > half)
        ell = D(10)**24
        l = ell.ln()
        # The second-order remainder is nonnegative by joint convexity.
        error = rate(x*ell + t*l, L*ell + tau*l) - ell - half*l
        check(-D("1e-43") <= error <= D("1e-10"), error)
    return tau, cap


if __name__ == "__main__":
    for raw in ["0.001", "0.01", "0.1", "1", "10", "50"]:
        a = D(raw)
        L, b = curve(a)
        vals = [check_second(a, L, b, D(v)) for v in [-20, -1, 0, 1, 20]]
        check(all(x[1] < y[1] for x, y in zip(vals, vals[1:])))
        print(f"a={a}, L={L:.10f}, b={b:.10f}, v*(0)={vals[2][1]:.10f}")
    print("All 30 numerical cases passed.")
