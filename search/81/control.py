"""Negative controls, using only in-memory changes."""
import non81, large81
if __name__=="__main__":
    try: non81.check(c=tuple(-v for v in non81.COEFFICIENTS))
    except ArithmeticError as e:
        if str(e)!="nonnegative functional value": raise
    else: raise ArithmeticError("incorrect separation accepted")
    print("PASS rejected the reversed sign in the separation test.")
    try: large81.positive([[1,2],[2,1]])
    except (ValueError,ArithmeticError,RuntimeError) as e:
        print("PASS rejected a Gram matrix with a negative eigenvalue.",str(e))
    else: raise ArithmeticError("indefinite matrix accepted")
