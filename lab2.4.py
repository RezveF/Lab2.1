from gf23 import gf_add, gf_mul, build_exp_log, q, n
import random

exp, log = build_exp_log(2)
k = 3
t = 2

# polynomial helpers
def poly_trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def poly_mul(a,b):
    res = [0]*(len(a)+len(b)-1)
    for i,ai in enumerate(a):
        for j,bj in enumerate(b):
            res[i+j] ^= gf_mul(ai,bj)
    return poly_trim(res)

def poly_eval(poly, x):
    res = 0
    for coeff in reversed(poly):
        res = gf_mul(res, x) ^ coeff
    return res

# build generator (same as previous)
def build_generator():
    g = [1]
    for i in range(1, n-k+1):
        term = [exp[i], 1]
        g = poly_mul(g, term)
    return g

g = build_generator()

# encoding system
def rs_encode_systematic(msg):
    padding = [0]*(n-k)
    tx = msg[:] + padding
    # simple div: reuse small div implementation
    def poly_div(dividend, divisor):
        dv = dividend[:]
        while len(dv) > 1 and dv[-1] == 0:
            dv.pop()
        divisor = poly_trim(divisor)
        if len(dv) < len(divisor):
            return [0], dv
        quotient = [0]*(len(dv)-len(divisor)+1)
        inv_lead = exp[(n - log[divisor[-1]])%n]
        while len(dv) >= len(divisor):
            coef = gf_mul(dv[-1], inv_lead)
            pos = len(dv)-len(divisor)
            quotient[pos] = coef
            for i in range(len(divisor)):
                dv[pos+i] ^= gf_mul(coef, divisor[i])
            while len(dv) > 1 and dv[-1] == 0:
                dv.pop()
        return quotient, dv
    _, rem = poly_div(tx, g)
    cw = tx[:]
    for i in range(len(rem)):
        cw[i] ^= rem[i]
    return cw

# Syndromes
def compute_syndromes(r):
    S = []
    for i in range(1, 2*t+1):
        S.append(poly_eval(r, exp[i]))
    return S

# Berlekamp-Massey
def berlekamp_massey(S):
    C = [1]
    B = [1]
    L = 0
    m_b = 1
    b = 1
    for n_idx in range(len(S)):
        d = S[n_idx]
        for i in range(1, L+1):
            if i < len(C):
                d ^= gf_mul(C[i], S[n_idx-i])
        if d == 0:
            m_b += 1
        else:
            T = C[:]
            coef = gf_mul(d, exp[(n - log[b])%n])
            shift = [0]*m_b + [gf_mul(coef, bi) for bi in B]
            if len(shift) > len(C):
                C += [0]*(len(shift)-len(C))
            C = [ (C[i] ^ shift[i]) for i in range(len(C))]
            if 2*L <= n_idx:
                L_new = n_idx + 1 - L
                B = T
                b = d
                m_b = 1
                L = L_new
            else:
                m_b += 1
    return poly_trim(C)

# Chien search
def chien_search(sigma):
    errs = []
    for i in range(n):
        # check sigma(alpha^{-i}) == 0
        x_inv = exp[(n - i) % n]
        val = 0
        for j, coeff in enumerate(sigma):
            val ^= gf_mul(coeff, exp[(log[x_inv]*j) % n]) if x_inv != 0 else (coeff if j==0 else 0)
        if val == 0:
            errs.append(i)
    return errs

# Forney
def forney(S, sigma, err_pos):
    # build S_poly = [S1..S2t] as coefficients x^0..
    S_poly = S[:]
    omega = poly_mul(S_poly, sigma)[:2*t]
    sigma_prime = [sigma[i] for i in range(1,len(sigma)) if i%2==1]
    err_vals = {}
    for pos in err_pos:
        x = exp[pos]
        x_inv = exp[(n - log[x])%n]
        num = 0
        for j, coeff in enumerate(omega):
            num ^= gf_mul(coeff, exp[(log[x_inv]*j)%n]) if x_inv!=0 else (coeff if j==0 else 0)
        denom = 0
        for j, coeff in enumerate(sigma_prime):
            denom ^= gf_mul(coeff, exp[(log[x_inv]*j)%n]) if x_inv!=0 else (coeff if j==0 else 0)
        if denom == 0:
            return None
        err_vals[pos] = gf_mul(num, exp[(n - log[denom])%n])
    return err_vals

def rs_decode(r):
    S = compute_syndromes(r)
    if max(S) == 0:
        return r[:], True
    sigma = berlekamp_massey(S)
    err_pos = chien_search(sigma)
    if len(err_pos) > t:
        return None, False
    err_vals = forney(S, sigma, err_pos)
    if err_vals is None:
        return None, False
    r_corr = r[:]
    for pos, val in err_vals.items():
        r_corr[pos] ^= val
    S2 = compute_syndromes(r_corr)
    if max(S2) == 0:
        return r_corr, True
    return None, False

if __name__ == "__main__":
    random.seed(2)
    msg = [random.randrange(q) for _ in range(k)]
    cw = rs_encode_systematic(msg)
    print("msg:", msg)
    print("codeword:", cw)
    # introduce up to 2 errors
    positions = random.sample(range(n), 2)
    errs = {positions[0]: random.randrange(1,q)}
    # sometimes 1 or 2 errors
    if random.choice([True, False]):
        errs[positions[1]] = random.randrange(1,q)
    rx = cw[:]
    for p,v in errs.items():
        rx[p] ^= v
    print("introduced errors:", errs)
    print("rx:", rx)
    dec, ok = rs_decode(rx)
    print("decoded ok:", ok)
    print("decoded:", dec)
    print("original cw:", cw)

