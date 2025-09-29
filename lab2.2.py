from gf23 import gf_add, gf_mul, build_exp_log, q, n

def build_tables():
    add_table = [[gf_add(i,j) for j in range(q)] for i in range(q)]
    mul_table = [[gf_mul(i,j) for j in range(q)] for i in range(q)]
    return add_table, mul_table

def find_primitives():
    primitives = []
    for a in range(1, q):
        seen = set()
        val = 1
        for _ in range(n):
            val = gf_mul(val, a)
            seen.add(val)
        if len(seen) == n:
            primitives.append(a)
    return primitives

if __name__ == "__main__":
    exp, log = build_exp_log(2)
    add_table, mul_table = build_tables()
    print("Addition table:")
    for row in add_table:
        print(row)
    print("\nMultiplication table:")
    for row in mul_table:
        print(row)
    primes = find_primitives()
    print("\nPrimitive elements:", primes)

