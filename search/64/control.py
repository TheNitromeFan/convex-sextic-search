"""Negative controls, using only in-memory changes."""
import exact, sparse64
def reject(call):
    try: call()
    except ArithmeticError: return
    raise ArithmeticError("a negative control passed")
if __name__=="__main__":
    exact.C=[-v for v in exact.C]
    reject(exact.run)
    print("PASS rejected the reversed sign in the separation test.")
    sparse64.MARGIN=10**12
    reject(sparse64.run)
    print("PASS rejected the excessive curvature claim.")
