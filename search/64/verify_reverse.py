"""Check all constants for REVERSE.md. Dependencies are checked by check_all.py."""
from fractions import Fraction as Q


def verify():
    err = Q(1566449169705715320021813384258253,
            1208925819614629174706176000000000000)
    L = Q(17847, 10**6)
    U = Q(889863609913, 6400000000000)
    angle = Q(150001, 10**6)
    tests = [
        0 < L < Q(19143088889, 10**12) - err < U,
        1 - ((U-L)/(U+L))**2 > Q(63,100)**2,
        5 - 24*angle > 5*L/U,
        L/U > Q(71,100)**6,
    ]
    if not all(tests):
        raise ArithmeticError("reverse distance inequalities")
    print("PASS both base distances exceed 0.71 at a nonpositive minimum.")


if __name__ == "__main__":
    verify()
