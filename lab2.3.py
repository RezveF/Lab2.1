from gf23 import gf_mul, gf_add, build_exp_log, q, n
import random

# Полиномиальные вспомогательные
def poly_trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def poly_mul(a,b):
    res = [0]*(len(a)+len(b)-1)
    for i,ai in enumerate(a):
        for j,bj in enumerate(b):
            # multiply and add
            res[i+j] ^= gf_mul(ai,bj)
    return poly_trim(res)

def poly_eval(poly, x):
    res = 0
    for coeff in reversed(poly):
        res = gf_mul(res, x) ^ coeff
    return res

# RS params
k = 3
m = 3
# build exp table
exp, log = build_exp_log(2)

# Build generator g(x) = prod_{i=1}^{n-k} (x - alpha^i)
def build_generator():
    g = [1]
    for i in range(1, n-k+1):
        term = [exp[i], 1]  # const = alpha^i (note: in char2 -a = a)
        g = poly_mul(g, term)
    return g

g = build_generator()

def poly_div(dividend, divisor):
    dv = dividend[:]
    while len(dv) > 1 and dv[-1] == 0:
        dv.pop()
    divisor = poly_trim(divisor)
    if len(dv) < len(divisor):
        return [0], dv
    quotient = [0]*(len(dv)-len(divisor)+1)
    inv_lead = gf_mul(1,0)  # placeholder
    # find inverse of leading coeff
    # leading coeff divisor[-1] nonzero
    # build log via exp/log from gf23
    from gf23 import build_exp_log as _be
    exp_tab, log_tab = _be(2)
    def inv(a):
        if a==0: raise ZeroDivisionError
        return exp_tab[(n - log_tab[a])%n]
    inv_lead = inv(divisor[-1])
    while len(dv) >= len(divisor):
        coef = gf_mul(dv[-1], inv_lead)
        pos = len(dv)-len(divisor)
        quotient[pos] = coef
        for i in range(len(divisor)):
            dv[pos+i] ^= gf_mul(coef, divisor[i])
        while len(dv) > 1 and dv[-1] == 0:
            dv.pop()
    return quotient, dv

def rs_encode_systematic(msg):
    if len(msg) != k: raise ValueError
    padding = [0]*(n-k)
    tx = msg[:] + padding
    _, rem = poly_div(tx, g)
    cw = tx[:]
    for i in range(len(rem)):
        cw[i] ^= rem[i]
    return cw

def rs_encode_eval(msg):
    if len(msg) != k: raise ValueError
    cw = []
    for i in range(n):
        x = exp[i]
        cw.append(poly_eval(msg, x))
    return cw

if __name__ == "__main__":
    random.seed(1)
    msg = [random.randrange(q) for _ in range(k)]
    print("msg:", msg)
    print("g(x):", g)
    print("systematic codeword:", rs_encode_systematic(msg))
    print("evaluation codeword:", rs_encode_eval(msg))

