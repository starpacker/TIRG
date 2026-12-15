"""Bounds for the three-shell passive bridge. All norm arguments are nonnegative.

H2, H4 are L²(π), L⁴(π) norms of the Hilbert-Schmidt norm.
A2, A4 refer to the Euclidean norm of the real gradient.
Functions support float, NumPy, or mpmath.iv inputs. The latter use
integer ratios and exact half exponents, as needed by the certificate.
"""

def displacement(lag,H2,H4):
    if lag not in (0,1,2):
        raise ValueError('lag must be 0, 1 or 2')
    if lag==0:
        return 0*H4
    step=(H2**2/500+(H4*22604/10**6)**2)**.5
    if lag==1:
        return step
    return (2*step*(step+H4*30505/10**6))**.5

def rejection(lag,A4,H4):
    """RMS bound on sqrt(rho) times geometric correction, before h."""
    if lag not in (0,1,2):
        raise ValueError('lag must be 0, 1 or 2')
    return A4*1582/100+H4*(1500*lag+348)/1000

def price(lag,A2,A4,H2,H4):
    """Upper RMS of a single reverse martingale difference."""
    grad=A2+displacement(lag,H2,H4)+H4*22604/10**6
    r=rejection(lag,A4,H4)
    return (grad**2/500+(2*H2**2+r**2)/10**6)**.5
