from fractions import Fraction as Rat
from math import isqrt, nextafter, inf


def cubic(value):
    return 8*value**3 - 4*value**2 - 4*value + 1


def root_bounds(value):
    scale = 10**70
    lower = isqrt(int(value * scale**2))
    return Rat(lower, scale), Rat(lower+1, scale)


def density(value):
    return Rat(2, 97)*(-111 + 492*value - 356*value**2)


low, high = Rat(9, 10), Rat(1)
assert cubic(low) < 0 < cubic(high)
for step in range(220):
    middle = (low + high)/2
    if cubic(middle) < 0:
        low = middle
    else:
        high = middle
assert Rat(nextafter(0.9009688679024191, -inf)) < low < high < Rat(nextafter(0.9009688679024191, inf))
assert Rat(1.8019377358048) < 2*low
assert Rat(2.548) < 2*low*root_bounds(2)[0] < 2*high*root_bounds(2)[1] < Rat(2.5483247845270696)
assert density(low) > density(high) > 0
critical_hi = 7*high*root_bounds(1-low**2)[1]/(2*density(high))
assert Rat(1.5326754446782214) - critical_hi > Rat(15, 10**17)
print('Rational threshold checks passed')


class Field:
    def __init__(self, *coeff):
        values = list(map(Rat, coeff)) + [Rat(0)]*6
        while len(values) > 6:
            leading = values.pop()
            for index in range(6):
                values[-1-index] += (-1)**index * leading
        self.values = tuple(values)

    def __add__(self, other):
        if not isinstance(other, Field):
            other = Field(other)
        return Field(*(left+right for left, right in zip(self.values, other.values)))

    __radd__ = __add__

    def __neg__(self):
        return Field(*(-entry for entry in self.values))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Field):
            other = Field(other)
        result = [Rat(0)]*11
        for first, left in enumerate(self.values):
            for second, right in enumerate(other.values):
                result[first+second] += left*right
        return Field(*result)

    __rmul__ = __mul__

    def bar(self):
        return sum(weight*unit(-power) for power, weight in enumerate(self.values))

    def zero(self):
        return not any(self.values)


def unit(power):
    return Field(*([0]*(power % 14) + [1]))


def dot(first, second):
    product = first.bar()*second
    return (product + product.bar())*Rat(1, 2)


def cross_i(first, second):
    product = first.bar()*second
    return (product - product.bar())*Rat(1, 2)


cosine = dot(unit(0), unit(1))
base = 1 + cosine
normal_left, normal_right = unit(3), unit(5)
det_i = cross_i(normal_left, normal_right)
assert not det_i.zero()
scaled_apex = 2*cosine*normal_right - (2*cosine + dot(normal_right, base))*normal_left
centres = [Field(0), det_i*base, scaled_apex]
angles = [0, 0, 1]
contacts = [(0,2,4,1), (1,0,0,3), (1,2,5,2), (2,0,1,4), (2,1,2,5)]
velocities_over_i = [Field(0), unit(0), unit(3)]
for owner, other, vertex, edge in contacts:
    normal = unit(angles[owner]+2*edge+1)
    offset = centres[other] - centres[owner] + det_i*unit(angles[other]+2*vertex)
    assert (cross_i(normal, offset) - cosine*det_i).zero()
    assert cross_i(normal, velocities_over_i[other]-velocities_over_i[owner]).zero()
delta = Rat(2,97)*(-111+492*cosine-356*cosine*cosine)
assert (delta*dot(base, scaled_apex) - Rat(7,2)*cross_i(unit(0), unit(2))*det_i).zero()
print('Exact contact, flex and area identities passed')
