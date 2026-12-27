"""Exact checks of the numerical margins used in HIGH §§3–4."""
from fractions import Fraction as F

M = F(3, 20)
z = F(388, 1000)
assert M < z*z and F(9, 8)*z < F(44, 100)
assert 2+M+2*z-F(8,9) < F(11,5)
assert F(22,7)/F(256,693) < 9
assert F(9,5)*(2*F(9,8)**2)**5*M**4 < F(1,10)
assert 2*F(9,8)**2*M < 1
assert 2*F(7,10)*M < F(1,4)
assert F(75,100)+M-F(4,10) > 0
assert (F(75,100)+M-F(4,10))**2 > 2*F(75,100)*M
assert 1-F(8,10)*z-F(5,4)*z*z > F(1,2)
assert F(8,10)+F(5,4)*z < F(13,10)
assert F(13,10)**2 < 4*F(45,100)

for x, b in ((F(1,4), F(147,100)), (F(1,2), F(17,10))):
    d = x+F(22,10)*x*x+F(7,3)*x**3
    if x == F(1,4):
        assert F(1,10)/d+F(5,7) < F(96,100)
        assert F(3,4)+F(3,2)*F(96,100)**2 < b*b
    else:
        assert F(2,10)/d < F(15,100)
        assert F(5,4)**2+F(115,100)**2 < b*b
    assert b*d > F(14,10)*z
    assert (1-b*z)*(1+F(44,10)*x+7*x*x) > 1
    gap = (1-b*z)*d-x+F(7,10)*z*z
    assert gap > F(3,100)
    print(x, gap)
