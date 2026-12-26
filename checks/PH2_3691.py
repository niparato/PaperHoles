from itertools import product

layers = sum((2, 2, 7, 2, 6, 4))
print(layers, 'layers')

n = 128
program = [(7, 7, 2), (5, 6, 1), (7, 7, 4), (7, 7, 4)]
m = len(program)
w = n.bit_length() - 1
assert 2**w == n and w == 7
printed_k = n - 2 - 4*w - 3*m*w
pc = 2

def address(i):
    assert 0 <= i < n
    return tuple(2*int(b)-1 for b in format(i, f'0{w}b'))

registers = (-1,)*(3+3*w) + address(pc)
code = tuple(bit for instr in program for i in instr for bit in address(i))
k = n - len(registers) - len(code)
assert len(registers) == 31 and len(code) == 3*m*w == 84
assert printed_k == k+1 == 14 and k == 13
print('n, m, address bits, registers, code:', n, m, w, len(registers), len(code))
print('printed cells, state length, corrected cells:', printed_k, len(registers)+printed_k+len(code), k)
mem = {i: 1 if i in (5, 6) else -1 for i in range(m+1, m+k+1)}
state = registers + tuple(mem.values()) + code
assert len(state) == n and set(state) == {-1, 1}
assert len({address(i) for i in range(1, m+k+1)}) == m+k
for a, b, c in program:
    assert a in mem and b in mem and 1 <= c <= m
assert a == b and c == m
print('program, memory:', program, mem)

# Definition 3.3 with no lower bits.
decode = {bit: -2**(1-1) if bit == 1 else 0 for bit in (-1, 1)}
encode = {value: bit for bit, value in decode.items()}
assert 1 <= pc < m
a, b, c = program[pc-1]
assert a != b and decode[mem[a]] == decode[mem[b]] == -1
diff = decode[mem[b]] - decode[mem[a]]
assert diff == 0 and diff in encode
mem[b] = encode[diff]
required = c if diff <= 0 else pc+1
minimum_gap = max(0, mem[b]) - mem[b]
assert mem[b] == -1 and minimum_gap == 1
flag = mem[b]
assert flag in (-1, 1) and diff not in (-1, 1)
step6 = c if flag == 1 else pc+1
assert required == 1 and step6 == 3 and address(required) != address(step6)
print('bit values, difference, flag, minimum gap:', decode, diff, flag, minimum_gap)
print('PC: initial, Algorithm 1, Step 6:', pc, required, step6)

# Repair: the steps of a network on bits 0, 1. Every relu() is one layer, the rest of each formula is affine.
def relu(t):
    return max(t, 0)

# Read or write in place: v is a stored bit, dist the distance of its address, r the bit to write.
for dist, v, r in product(range(2*w+1), (0, 1), (0, 1)):
    u = relu(v-1+dist) - dist + 1
    assert u == (v if dist else 1)
    assert dist+r - relu(dist+r-u) == (v if dist else r)
# Subtract one bit A of mem[a] from the same bit B of mem[b], with a borrow.
for A, B, borrow in product((0, 1), repeat=3):
    q = B - A - borrow + 2
    new_borrow = relu(2-q) - relu(1-q)
    assert new_borrow == (B-A-borrow < 0) and q - 2 + 2*new_borrow == (B-A-borrow) % 2
# Test at the last bit r: the result is positive if r = 0 and an earlier bit is 1.
for earlier, r, last in product((0, 1), repeat=3):
    nonzero = earlier + r - relu(earlier+r-1)
    assert relu(last+nonzero-r-1) == (last and nonzero and not r)
# Update of the bit index or of PC: add a bit with all carries in one layer, then sum, then choose.
for number, plus in product(range(n), (0, 1)):
    x = [number >> i & 1 for i in range(w)]
    carry = [relu(plus+sum(x[:i])-i) for i in range(w)]
    total = [s+t - 2*relu(s+t-1) for s, t in zip(x, carry)]
    assert sum(bit << i for i, bit in enumerate(total)) == (number+plus) % n
for old, new, jump in product((0, 1), repeat=3):
    assert relu(new+jump-1) + relu(old-jump) == (new if jump else old)
# Input, five reads or writes, subtraction, test, two updates, output.
used = 1 + 5*2 + 1 + 2 + 2*3 + 1
assert used <= layers
print('layers after the repair:', used)
print('OK')
