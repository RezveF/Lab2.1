m = 3
PRIM_POLY = 0b1011
q = 1 << m  # 8
n = (1 << m) - 1  # 7

def gf_add(a, b):
    return a ^ b

def gf_mul(a, b):
    res = 0
    aa = a
    bb = b
    while bb:
        if bb & 1:
            res ^= aa
        bb >>= 1
        aa <<= 1
        if aa & (1 << m):
            aa ^= PRIM_POLY
    return res & (q - 1)

def build_exp_log(alpha=2):
    exp = [0] * (2 * n + 10)
    log = [-1] * q
    exp[0] = 1
    log[1] = 0
    for i in range(1, 2*n):
        exp[i] = gf_mul(exp[i-1], alpha)
    for i in range(n):
        log[exp[i]] = i
    return exp, log

def gf_pow(a, power, exp, log):
    if a == 0:
        return 0
    return exp[(log[a] * power) % n]

def gf_inv(a, exp, log):
    if a == 0:
        raise ZeroDivisionError
    return exp[(n - log[a]) % n]

if __name__ == "__main__":
    exp, log = build_exp_log(2)
    print("exp table (first n):", exp[:n])
    print("log table:", log)
    # quick ops
    print("Addition examples: 3 + 5 =", gf_add(3,5))
    print("Multiplication examples: 3 * 5 =", gf_mul(3,5))
    print("Power: alpha^3 (alpha=2) =", gf_pow(2,3,exp,log))
    print("Inverse of 3:", gf_inv(3, exp, log))

