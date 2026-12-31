"""Arithmetic and finite examples for PC-91398. Python 3.9+, standard library."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

def check(label, ok):
    if not ok:
        raise ArithmeticError(label)
    print("PASS", label)

def exp_interval(x, n=80):
    """Bound exp(x) using a positive Taylor sum and a geometric majorant."""
    x = F(x)
    if not 0 <= x < n + 2:
        raise ValueError(x)
    s = sum(x**k / factorial(k) for k in range(n + 1))
    t = x**(n+1) / factorial(n+1)
    return s, s + t / (1-x/(n+2))

def constants():
    T, v, A = 30, 2**60, 2**36
    check("direct product weight and exponent", 4**2 == 16 and T*(8+2)==300)
    check("geometric sums over distance shells",
          F(3,4)**2 > F(1,2) and F(4,5)**3 > F(1,2)
          and 32**2*2 <= 64**2 and 64*4 == 256 and 64*5 == 320)
    check("degree and trace estimates", 1+6+4*32 <= 140
          and 64*(1+360) <= v and exp_interval(F(1,2))[1] < 2)
    check("site threshold and quadratic variation",
          F(1,12)-F(30*32,v**4)>F(1,16) and 2*256*4*32*T<=2**21
          and F(v,2**21)-32>=2**18)
    check("quadratic level", 6*T<=A//2 and 20*32*T==19200
          and F(A,8*19200)>=2**18)
    check("smoothed remainder", T*(1+16*A)<=v and F(v**2,2*960*A)>=2**18)
    check("union at exponent 2^17", 3 < 1+(2**18-2**17))
    check("local inverse and conjugation",
          F(4,3)*exp_interval(F(1,4))[1]<2 and 8+4*32*2<=512
          and 4*A<=4*v and 512*140*7<=2**19)
    check("propagation and insertions",
          14+T*(2**19+16*12)<=2**24 and T*(130+16*8)==7740)
    net = 7740+T*256-2**16
    check("exit contribution in the full Schmidt sum",
          net==-50116 and 2**24+90+net*v<0)
    check("leading groups, tail and final sum", T*64==1920
          and exp_interval(11)[0]>1921 and 12+F(3,4)*4<=15 and 15*5<=75
          and T*320==9600 and 2**24+90+75+9600+1<=2**25)
    check("fixed error constants", exp_interval(4)[0]>40
          and 4*2**25+4*(4+3)+2<=2**28
          and 4*300+4*(4+1)+2<=1226 and 1226*2*v<=2**72)
    check("isolated block recursion", 60**2>=8*20**2 and F(7,5)**2<2
          and F(447,100)**2<20 and F(1189,1000)**4<2
          and 2/F(447,100)/(1-1/F(1189,1000))<3
          and exp_interval(3)[1]/exp_interval(10)[0]/(1-1/exp_interval(4)[0])<F(2,1000))
    lam = F(1,4)
    check("pair constraint and pressure", 8*lam**2<=60**2
          and F(996,1000)**2/2-lam**2/4>F(48,100))
    check("event and rank", F(3,10)+F(1,8)-F(48,100)==-F(55,1000)
          and (F(6,10)-F(52,100))*lam**2==F(1,200)
          and exp_interval(512*lam**2*F(55,1000))[0]>5
          and exp_interval(F(512,400))[0]*F(6,10)>1
          and exp_interval(F(512,800))[1]<2)
    check("largest Schmidt coefficient and min-entropy",
          F(48,100)/2 - F(1,8) == F(115,1000)
          and 2*F(115,1000)*lam**2 == F(23,1600))
    # In the two-quarter example, ||S|| = sqrt(n)/4, with no tail.
    check("one leading mode can exceed the tail bound",
          2**180//4 > 320*2**120)

def matmul(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*b)) for row in a)

def lin(*terms):
    n = len(terms[0][1])
    return tuple(tuple(sum(c*m[i][j] for c,m in terms) for j in range(n)) for i in range(n))

def kron(a,b):
    return tuple(tuple(x*y for x in row for y in sub) for row in a for sub in b)

def examples():
    I=((1,0),(0,1))
    X=((0,1),(1,0))
    Z=((1,0),(0,-1))
    c1 = lin((1,kron(X,I)),(1,kron(I,Z)))
    c2 = lin((1,kron(Z,I)),(1,kron(I,X)))
    cross = lin((-1,kron(X,Z)),(-1,kron(Z,X)))
    S = lin((1,matmul(c1,c1)),(1,matmul(c2,c2)))
    check("signed cancellation for noncommuting modes",
          matmul(c1,c2)!=matmul(c2,c1) and
          lin((1,cross),(F(1,2),S))==lin((2,kron(I,I))))
    # A discrete analogue only. Stop the noise at the first positive increment.
    # Averaging every path must retain the entire deterministic drift.
    drift=lin((1,I),(-F(1,8),Z))
    for steps in (2,3,6):
        target=I
        for _ in range(steps):
            target=matmul(drift,target)
        avg=wrong=lin((0,I))
        for path in product((-1,1), repeat=steps):
            a=b=I
            live=True
            for sign in path:
                step=lin((1,drift),(F(sign,4) if live else 0,X))
                a=matmul(step,a)
                if live:
                    b=matmul(step,b)
                live=live and sign<0
            avg=lin((1,avg),(F(1,2**steps),a))
            wrong=lin((1,wrong),(F(1,2**steps),b))
        check("discrete mean with stopped noise and continuing drift, steps="+str(steps),
              avg==target and wrong!=target)


def trace(a):
    return sum(row[i] for i, row in enumerate(a))

def precision_examples():
    # Pauli entries are Gaussian integers. All components of the complex
    # arithmetic below are small integers, exactly representable in binary.
    I = ((1, 0), (0, 1))
    X = ((0, 1), (1, 0))
    Y = ((0, -1j), (1j, 0))
    Z = ((1, 0), (0, -1))
    II = kron(I, I)
    four_singlet = ((0, 0, 0, 0), (0, 2, -2, 0),
                    (0, -2, 2, 0), (0, 0, 0, 0))
    check("singlet projector and Pauli signs",
          lin((1, II), *((-1, kron(p, p)) for p in (X, Y, Z))) == four_singlet
          and matmul(four_singlet, four_singlet) == lin((4, four_singlet)))
    for alphabet, sign in [((I, Z), 1), ((I, X, Y, Z), -1)]:
        q = len(alphabet)
        # Test lambda = 1/5, multiplying the density matrix by 20.
        state = lin((5, II), *((sign, kron(p, p)) for p in alphabet[1:]))
        C = tuple(tuple(trace(matmul(kron(p, r), state)) for r in alphabet)
                  for p in alphabet)
        check(f"pair correlations and purity, q={q}",
              all(C[i][j] == (0 if i != j else (4*sign if i else 20))
                  for i in range(q) for j in range(q))
              and trace(matmul(state, state)) == 4*(25 + q - 1))
        words = kron(kron(C, C), C)
        weights = [sum(c != 0 for c in w) for w in product(range(q), repeat=3)]
        check(f"three-pair word test, q={q}",
              all(x == (0 if i != j else (4*sign)**weights[i]*20**(3-weights[i]))
                  for i, row in enumerate(words) for j, x in enumerate(row))
              and all(weights.count(k) == comb(3, k)*(q-1)**k for k in range(4)))
        # For square N, b is rational. Use lower and upper Taylor bounds on
        # the exponential before testing strict diagonal dominance.
        margins = []
        for root in (1, 2, 3, 4, 6, 8, 10):
            N, b = root**2, F(1, root**3)
            x = 60*b
            lo, hi = exp_interval((2 if q == 2 else 1)*x, n=260)
            offset = 1 if q == 2 else 3
            lower = (lo - 1) / (lo + offset)
            upper = (hi - 1) / (hi + offset)
            if not b/2 < lower <= upper <= x:
                raise ArithmeticError((q, N, "thermal coefficient"))
            if not all(comb(N, k)*(q-1)**k < (lower*6*root**5)**k
                       for k in range(1, N+1)):
                raise ArithmeticError((q, N, "weight band"))
            margins.append((lower*8*root**3)**N - q**N)
        check(f"thermal intervals and rank thresholds, seven square sizes, q={q}",
              len(margins) == 7 and min(margins) > 0)
    check("band sizes and binomial lower bound",
          all(sum(comb(N, j)*3**j for j in range(N+1)) == 4**N
              and all(comb(N, k)*k**k >= N**k for k in range(1, N+1))
              for N in range(1, 101)))
    check("pair truncation tail at N >= 2^32",
          180 <= 2**8 and F(1, 1-F(1, 2**8)) <= 2 and 2 <= 2**8)

if __name__ == "__main__":
    constants()
    examples()
    precision_examples()
