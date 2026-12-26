from sympy import cos, exp, integrate, limit, oo, pi, simplify, sqrt, symbols

r, c, K = symbols('r c K', positive=True)
u, t, s = symbols('u t s', real=True)
# The positive part is supported on u <= r, with u the radial coordinate.
profile = 1 - u**2/r**2
assert profile.subs(u, 0) == 1 and profile.subs(u, r) == 0
assert profile.subs(u, r + c).expand().is_negative
input_sq = simplify(2*pi*integrate(u*profile**2, (u, 0, r)))
assert input_sq == pi*r**2/3

# For |s| <= r, integrate along a chord. Outside this interval the line misses the disk.
a = sqrt(r**2 - s**2)
line = simplify(integrate(profile.subs(u**2, s**2+t**2), (t, -a, a)))
assert simplify(line - 4*a**3/(3*r**2)) == 0
output_sq = simplify(2*pi*integrate(line**2, (s, -r, r)))
assert output_sq == 1024*pi*r**3/315
for norm_sq in (input_sq, output_sq):
    assert norm_sq.is_positive and norm_sq.is_finite
ratio = simplify(output_sq/input_sq)
assert ratio == 1024*r/105 and limit(ratio, r, 0, '+') == 0
threshold = simplify(c**2*r/ratio)
assert simplify(ratio.subs(r, threshold) - c**2) == 0
# A radius below both 1 and the threshold, for every proposed c.
witness = threshold/(1 + threshold)
assert witness.is_positive and simplify(1-witness).is_positive
assert simplify((c**2*input_sq-output_sq).subs(r, witness)).is_positive
inverse_ratio = simplify(1/ratio)
assert simplify((input_sq-K**2*output_sq).subs(r, witness.subs(c, 1/K))).is_positive
# For h_r, scale the along-line coordinate t and the normal coordinate s.
length = (r*t).diff(t)
offset = (r*s).diff(s)
area = length*offset
data_factor = length**2*offset
assert length == r and area == r**2 and data_factor == r**3
assert limit(data_factor/area, r, 0, '+') == 0
# Half a derivative in s, transforms defined as on p. 26, for the Gaussian exp(-|x|^2/(2r^2)) of width r.
# Its line integral does not depend on the angle and is even in s, so the transform is a cosine integral.
sigma = symbols('sigma', positive=True)
gauss_line = integrate(exp(-(s**2+t**2)/(2*r**2)), (t, -oo, oo))
gauss_hat = simplify(integrate(gauss_line*cos(sigma*s), (s, -oo, oo)))
half_sq = 2*pi*2*integrate(sigma*gauss_hat**2, (sigma, 0, oo))
gauss_sq = 2*pi*integrate(u*exp(-u**2/r**2), (u, 0, oo))
half_ratio = simplify(half_sq/gauss_sq)
assert half_ratio == 8*pi**2
print('Smooth input and output squared norm factors:', area, data_factor)
print('Section 3.3 (8), p. 7; Appendix C.1.1, p. 28')
print('Input squared:', input_sq, 'line integral:', line, 'output squared:', output_sq)
print('Squared chord integral:', line**2)
print('Squared ratio:', ratio, 'radius threshold:', threshold)
print('Inverse bound squared:', input_sq, '<=', K**2*output_sq, 'requires K^2 >=', inverse_ratio)
print('Half-derivative norm, transforms of p. 26: squared ratio', half_ratio, 'for every r')
print('Weights computed from the input: Section 3.4')
print('OK')
