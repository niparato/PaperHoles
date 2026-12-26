import math

K = 10000
eta = K**(-0.25)
D = 0.5
LF, LH, MF, MH, sF, sH, mu = 0, 1, 1, 1, 1, 1, 1
v = MF**2 + 2*sF**2 + eta**2*(MH**2 + 2*sH**2)
gamma = D/(8*D*(LF+eta*LH)+math.sqrt(K*v))
a = gamma*eta
xprev = x = 1.0
weighted = x
for k in range(1,K):
    nxt = max(0.0, min(1.0, x-a*(x+1+k/(k+1)*(x-xprev))))
    xprev, x = x, nxt
    weighted += (k+1)*x
avg = weighted/(K*(K+1)/2)
rhs = D*(16*D*(LF/K**1.75+LH/K**2) + 2*math.sqrt(v)/K**1.25 + (5*v+sF**2+eta**2*sH**2)/(8*K**0.75*D*(LF+eta*LH)+K**1.25*math.sqrt(v)) + 5*v/(8*K**1.75*D*(LF+eta*LH)+K**2.25*math.sqrt(MF**2+2*sF**2+eta**2*(MH**2+sH**2))))
threshold = 1/(2*a*mu)
lhs52 = 2/(2*gamma*eta)
rhs52 = (1/eta)*(1/(2*gamma)+eta*mu)
assert D == (1-0)/2 and LF == 0 and LH >= 1 and MF >= 0 and MH >= 0
assert sF > 0 and sH > 0 and mu == 1 and K >= threshold
assert 0 <= avg <= 1 and avg > rhs and lhs52 > rhs52
print(f'K = {K}, eta = {eta}, D_X = {D}, gamma = {gamma:.12g}')
print(f'gap = {avg:.13f}, bound = {rhs:.13f}, ratio = {avg/rhs:.2f}')
print(f'threshold = {threshold:.4f}, (52a) sides = {lhs52:.6f}, {rhs52:.6f}')
print('OK')
