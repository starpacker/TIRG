"""Check shell separation, Bessel and temporal exponent arithmetic."""
from fractions import Fraction as F

def check(ok, note):
    if not ok:
        raise ArithmeticError(note)

def main():
    shells = [('.20','.30'), ('.50','.60')]
    for low, high in shells:
        check(F(low)-F('.05') > F('.10') and F(high)+F('.05') < F('.70'),
              'product frequency inside actual projection')
    gap = F('.50')**2-F('.30')**2
    check(gap==F('.16'), 'weighted K averages')
    # 3D lattice block at radius j/R: O(j^2) modes times R^2/j^2;
    # summing j <= R brings this to R^3. Zero mode costs R^{-3/2}.
    a = F(13,24)
    check(a==(3-F(5,6))/4 and a-F(3,2)<0, 'dilation and zero component')
    check(6*F('.0972')/F('.10') < 9 and F('.15') > F('.10'),
          'retained gradient square')
    check(-2*a == -F(13,12) and a < F(75,76), 'RMS versus squared frequency')
    print('pass: separated K averages by', gap, 'RMS exponent', a)

if __name__ == '__main__':
    main()
