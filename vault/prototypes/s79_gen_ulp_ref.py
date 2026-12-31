import mpmath, struct, random
mpmath.mp.prec = 200
random.seed(79)
def d2h(x): return struct.pack('>d', x).hex().upper()
F = [('sin', mpmath.sin, lambda: random.uniform(-100,100)), ('cos', mpmath.cos, lambda: random.uniform(-100,100)),
 ('tan', mpmath.tan, lambda: random.uniform(-1.5,1.5)), ('exp', mpmath.exp, lambda: random.uniform(-30,30)),
 ('ln', mpmath.log, lambda: random.uniform(1e-6,1e3)), ('pow17', lambda x: mpmath.power(x, mpmath.mpf(1.7)), lambda: random.uniform(0.01,10)),
 ('arctan', mpmath.atan, lambda: random.uniform(-20,20)), ('arctan2', lambda x: mpmath.atan2(x, mpmath.mpf(1.3)), lambda: random.uniform(-20,20)),
 ('tanh', mpmath.tanh, lambda: random.uniform(-5,5)), ('sinh', mpmath.sinh, lambda: random.uniform(-5,5)), ('cosh', mpmath.cosh, lambda: random.uniform(-5,5)),
 ('arccos', mpmath.acos, lambda: random.uniform(-1,1)), ('arcsin', mpmath.asin, lambda: random.uniform(-1,1)), ('erf', mpmath.erf, lambda: random.uniform(-3,3)),
 ('cbrt', lambda x: mpmath.sign(x)*mpmath.cbrt(abs(x)), lambda: random.uniform(-50,50)), ('hypot', lambda x: mpmath.hypot(x, mpmath.mpf(3.7)), lambda: random.uniform(0,50)),
 ('log10', mpmath.log10, lambda: random.uniform(1e-6,1e3)), ('arcsinh', mpmath.asinh, lambda: random.uniform(-50,50))]
print("const ulpRef79* = [")
for name, f, g in F:
    for _ in range(24):
        x = g(); y = float(f(mpmath.mpf(x)))
        print(f'  ("{name}", 0x{d2h(x)}\'u64, 0x{d2h(y)}\'u64),')
print("]")
