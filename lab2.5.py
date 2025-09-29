from rs_encode_methods import rs_encode_systematic
from rs_decoder import rs_decode, introduce_errors as rs_introduce
import random

# Hamming simple functions (from earlier)
G = [
    [1,0,0,0,0,1,1],
    [0,1,0,0,1,0,1],
    [0,0,1,0,1,1,0],
    [0,0,0,1,1,1,1],
]
H = [
    [0,1,1,1,1,0,0],
    [1,0,1,1,0,1,0],
    [1,1,0,1,0,0,1],
]
synd_to_pos = {
    (0,0,0): None,
    (0,0,1): 6,
    (0,1,0): 5,
    (0,1,1): 2,
    (1,0,0): 4,
    (1,0,1): 0,
    (1,1,0): 1,
    (1,1,1): 3,
}

def hamming_encode(msg4):
    cw = [0]*7
    for i, bit in enumerate(msg4):
        if bit:
            for j in range(7):
                cw[j] ^= G[i][j]
    return cw

def hamming_syndrome(r):
    syn = []
    for row in H:
        s = 0
        for i,val in enumerate(r):
            s ^= (row[i] & val)
        syn.append(s)
    return tuple(syn)

def hamming_decode(r):
    syn = hamming_syndrome(r)
    pos = synd_to_pos.get(syn)
    r_corr = r[:]
    if pos is not None:
        r_corr[pos] ^= 1
    return r_corr

def compare(trials=500):
    stats = {"RS":{0:0,1:0,2:0},"Hamming":{0:0,1:0,2:0}}
    for _ in range(trials):
        # RS side
        msg = [random.randrange(8) for _ in range(3)]
        cw_rs = rs_encode_systematic(msg)
        e = random.choice([0,1,2])
        pos_rs = random.sample(range(7), e)
        errs_rs = {p: random.randrange(1,8) for p in pos_rs}
        rx_rs = rs_introduce(cw_rs, errs_rs)
        dec_rs, ok_rs = rs_decode(rx_rs)
        if ok_rs and dec_rs == cw_rs:
            stats["RS"][e] += 1
        # Hamming side
        msg4 = [random.randrange(2) for _ in range(4)]
        cw_h = hamming_encode(msg4)
        pos_h = random.sample(range(7), e)
        rx_h = cw_h[:]
        for p in pos_h:
            rx_h[p] ^= 1
        dec_h = hamming_decode(rx_h)
        if dec_h == cw_h:
            stats["Hamming"][e] += 1
    return stats

if __name__ == "__main__":
    random.seed(3)
    stats = compare(300)
    print("Comparison results (successful full recovery counts for exactly e errors):")
    print(stats)

