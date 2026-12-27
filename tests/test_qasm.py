"""Section 22: the qasm2-flat profile, binary64 evaluation, and the source text in a certificate."""

import copy
import math
import random
import struct
from fractions import Fraction

import pytest

import qucert
from qucert import binary64, qasm
from qucert.errors import Invalid
from qucert.num import read_double
from helpers import circ, f64, g, load11, rat, seal, source, state11, v11, equiv11

HEAD = 'OPENQASM 2.0;\ninclude "qelib1.inc";\n'
EV = {"type": "stabilizer-tableau"}


def lower(body, max_k=10, max_gates=10**6, head=HEAD):
    return qasm.lower(head + body, max_k, max_gates)


def reason(body, **kw):
    try:
        lower(body, **kw)
    except Invalid as exc:
        return exc.code
    return None


def evaluate(text: str) -> str:
    """The bit pattern of a parameter expression (22.2)."""
    parser = qasm._Expression(qasm._tokens(text))
    value = parser.expr()
    assert parser.pos == len(parser.tokens)
    return binary64.to_hex(value)


def bits(x: float) -> tuple:
    return binary64.from_bits(int(f64(x), 16))


# -- binary64 --------------------------------------------------------------------


def test_binary64_round_trip_and_constants():
    for x in (0.0, -0.0, 1.0, -1.5, math.pi, 5e-324, 2.2250738585072014e-308, 1.7976931348623157e308, 0.1, 1e-310):
        assert binary64.to_hex(bits(x)) == f64(x)
    assert binary64.to_hex(binary64.PI) == "400921fb54442d18" == f64(math.pi)


def test_binary64_operations_match_the_hardware():
    rng = random.Random(1)
    special = [0.0, -0.0, 1.0, -1.0, 5e-324, -5e-324, 2.2250738585072014e-308, 1.7976931348623157e308, math.pi,
               0.1, 0.2, 0.3, 1e308, 1e-308, 3.0, 1 / 3, 2.0**-1074, 2.0**-1022, 2.0**1023, 1e16, 9007199254740993.0]  # fmt: skip
    values = special + [struct.unpack(">d", struct.pack(">Q", rng.getrandbits(64)))[0] for _ in range(300)]
    values = [v for v in values if math.isfinite(v)]
    values += [rng.uniform(-10, 10) for _ in range(100)] + [rng.uniform(-1, 1) * 2.0 ** rng.randrange(-1074, -1000) for _ in range(60)]
    ops = ((binary64.add, lambda a, b: a + b), (binary64.sub, lambda a, b: a - b), (binary64.mul, lambda a, b: a * b),
           (binary64.div, lambda a, b: a / b))  # fmt: skip
    checked = 0
    for _ in range(6000):
        a, b = rng.choice(values), rng.choice(values)
        for mine, theirs in ops:
            try:
                expected = theirs(a, b)
            except ZeroDivisionError:
                expected = math.inf
            if math.isfinite(expected):
                assert binary64.to_hex(mine(bits(a), bits(b))) == f64(expected), (a, b, mine.__name__)
                checked += 1
            else:
                with pytest.raises(binary64.NotFinite):
                    mine(bits(a), bits(b))
    assert checked > 15000
    assert binary64.to_hex(binary64.neg(bits(0.0))) == "8000000000000000"
    assert binary64.to_hex(binary64.add(bits(-0.0), bits(-0.0))) == "8000000000000000"
    assert binary64.to_hex(binary64.add(bits(-0.0), bits(0.0))) == "0000000000000000"
    assert binary64.to_hex(binary64.sub(bits(1.5), bits(1.5))) == "0000000000000000"
    assert binary64.to_hex(binary64.mul(bits(-1e-200), bits(1e-200))) == "8000000000000000"  # underflow keeps the sign
    with pytest.raises(binary64.NotFinite):
        binary64.div(bits(0.0), bits(0.0))


DECIMALS = ["0", "1", "0.1", "0.3", ".5", "5.", "1e0", "1E3", "1e+3", "1e-3", "3.14159265358979323846264338327950288",
            "0.1e1", "123456789012345678901234567890", "2.2250738585072011e-308", "4.9e-324", "2.4703282292062328e-324",
            "2.4703282292062327e-324", "1.7976931348623157e308", "1.7976931348623158e308", "9007199254740993",
            "9007199254740992.5", "9007199254740993.0000000000001", "0.000000000000000000000000000001", "00012.50",
            "1e-400", "0e999", "0.0e-999999999999", "1" + "0" * 50 + "e-40", "0." + "0" * 50 + "1e51", "1e00000000000000000002",
            "1e-99999999999999999999999999999999999999999999999999999999999", "9" * 64, "." + "9" * 63,
            "179769313486231580793728971405303415079934132710037826936173778", "4.9406564584124654e-324", "2.5e-324"]  # fmt: skip


@pytest.mark.parametrize("text", DECIMALS)
def test_numbers_are_correctly_rounded(text):
    assert evaluate(text) == f64(float(text)), text


def test_numbers_out_of_range():
    for text in ("1e309", "1.7976931348623159e308", "1e999999999999999999999", "2e308", "1/1e999", "0*1e999", "1e999-1e999"):
        assert reason(f"qreg q[1];\nrx({text}) q[0];\n") == "source_profile", text
    # a number token has at most 64 characters
    assert reason(f"qreg q[1];\nrx(0.{'1' * 62}) q[0];\n") is None
    assert reason(f"qreg q[1];\nrx(0.{'1' * 63}) q[0];\n") == "source_profile"
    assert reason(f"qreg q[1];\nrx({'0' * 65}) q[0];\n") == "source_profile"
    assert reason(f"qreg q[1];\nrx(1e{'0' * 62}) q[0];\n") is None and reason(f"qreg q[1];\nrx(1e{'0' * 63}) q[0];\n") == "source_profile"


EXPRESSIONS = [("pi", math.pi), ("pi/2", math.pi / 2), ("-pi/4", -math.pi / 4), ("2*pi", 2 * math.pi), ("pi*2/3", math.pi * 2 / 3),
               ("3*pi/8", 3 * math.pi / 8), ("0.1+0.2", 0.1 + 0.2), ("0.1+0.2-0.3", 0.1 + 0.2 - 0.3), ("1-2-3", 1 - 2 - 3),
               ("8/4/2", 8 / 4 / 2), ("2*(3+4)", 14.0), ("-(1+2)", -3.0), ("--1", 1.0), ("+-+1", -1.0), ("1 - -1", 2.0),
               ("2*-3", -6.0), ("1/3", 1 / 3), ("( ( pi ) )", math.pi), ("pi/(2*2)", math.pi / 4), ("1e-3*pi", 1e-3 * math.pi),
               ("0", 0.0), ("-0", -0.0), ("0*-1", -0.0), ("1-1", 0.0), ("-pi+pi", 0.0), ("pi\n /\t2", math.pi / 2),
               ("0.1*3", 0.1 * 3), ("1/3+1/3+1/3", 1 / 3 + 1 / 3 + 1 / 3), ("1e308*10/10", None), ("1/0", None), ("0/0", None),
               ("1/(1-1)", None), ("1e200*1e200", None), ("1/-0", None), ("1/(0*-1)", None), ("-pi/2", -math.pi / 2),
               ("- - -pi", -math.pi), ("-(-(pi))", math.pi), ("1e308+1e308-1e308", None), ("2 - - + - 3", -1.0),
               ("(" * 32 + "1" + ")" * 32, 1.0), ("(" * 33 + "1" + ")" * 33, None), ("-(" * 32 + "1" + ")" * 32, 1.0),
               ("(1)+" * 40 + "((1))", 41.0), ("1e-320/3", 1e-320 / 3), ("3*1e-320/7", 3 * 1e-320 / 7)]  # fmt: skip


@pytest.mark.parametrize("text,value", EXPRESSIONS, ids=[e[0][:20] for e in EXPRESSIONS])
def test_expressions_are_binary64(text, value):
    body = f"qreg q[1];\nrx({text}) q[0];\n"
    if value is None:
        assert reason(body) == "source_profile"
        return
    angle = lower(body)[1][0]["a"][0]
    f = angle["f"] if isinstance(angle, dict) else angle[2]
    assert f == f64(value)


@pytest.mark.parametrize("text", ["", "1+", "*2", "2^3", "sin(1)", "cos(pi)", "sqrt(2)", "1,2", "(1", "1)", "()", "1 2", "pi pi",
                                  "2pi", "1e", "1e+", "0x10", "1.2.3", "..5", "1_0", "PI", "Pi", "pi()", "exp(1)", "ln(2)", "1//2",
                                  "tau", "a", "1;2", "'1'", "\"1\"", "1e5.5", "-", "+", "1 +* 2", "[1]", "inf", "nan", "1**2"])  # fmt: skip
def test_expressions_outside_the_grammar(text):
    assert reason(f"qreg q[1];\nrx({text}) q[0];\n") == "source_profile", text


def test_deep_and_long_expressions():
    deep = "(" * 5000 + "1" + ")" * 5000
    assert reason(f"qreg q[1];\nrx({deep}) q[0];\n") == "source_profile"  # more than 32 deep
    assert reason(f"qreg q[1];\nrx({'-' * 50001}1) q[0];\n") is None  # signs are a loop, not a recursion
    assert lower(f"qreg q[1];\nrx({'-' * 50001}1) q[0];\n")[1][0]["a"][0]["f"] == f64(-1.0)
    assert reason(f"qreg q[1];\nrx({'1+' * 20000}1) q[0];\n") is None


# -- reading a double (16.3) ---------------------------------------------------------


def test_reading_a_double():
    assert read_double(f64(0.0), 10, False) == [0, 0, "0000000000000000"]
    assert read_double(f64(-0.0), 10, False) == [0, 0, "8000000000000000"]
    assert read_double(f64(math.pi), 10, False) == [1, 0, "400921fb54442d18"]
    assert read_double(f64(math.pi / 4), 10, False) == [1, 2, "3fe921fb54442d18"]
    assert read_double(f64(-3 * math.pi / 8), 10, False) == [-3, 3, f64(-3 * math.pi / 8)]
    assert read_double(f64(2 * math.pi), 10, False) == [2, 0, f64(2 * math.pi)]
    assert read_double(f64(math.pi / 1024), 10, False) == [1, 10, f64(math.pi / 1024)]
    assert read_double(f64(math.pi / 2048), 10, False) == {"rad": rat(Fraction(math.pi / 2048)), "f": f64(math.pi / 2048)}
    assert read_double(f64(math.pi / 2048), 11, False) == [1, 11, f64(math.pi / 2048)]
    assert read_double(f64(math.pi / 4), 1, False) == {"rad": rat(Fraction(math.pi / 4)), "f": f64(math.pi / 4)}
    assert read_double(f64(0.3), 10, False) == {"rad": [5404319552844595, "18014398509481984"], "f": "3fd3333333333333"}
    # 8 ulp from pi/4 is read as pi/4, 9 ulp is not
    base = int(f64(math.pi / 4), 16)
    assert read_double(f"{base + 7:016x}", 10, False)[:2] == [1, 2]
    assert isinstance(read_double(f"{base + 9:016x}", 10, False), dict)
    # a tiny angle: never read as 0 for a rotation, read as 0 for a global phase
    assert read_double(f64(4e-16), 10, False) == {"rad": rat(Fraction(4e-16)), "f": f64(4e-16)}
    assert read_double(f64(4e-16), 10, True) == [0, 0, f64(4e-16)]
    assert isinstance(read_double(f64(1e-14), 10, True), dict)
    # large angles: on the grid while the tolerance is negligible, else radians; 2^32 and above outside
    assert read_double(f64(1000 * math.pi), 10, False) == [1000, 0, f64(1000 * math.pi)]
    assert isinstance(read_double(f64(2.0**22), 10, False), dict)
    assert read_double(f64(2.0**32), 10, False) is None and read_double(f64(-(2.0**32)), 10, False) is None
    assert isinstance(read_double(f64(2.0**32 - 1), 10, False), dict)
    # whatever is read as [m, k, f] passes the angle rule of section 5 in a certificate
    rng = random.Random(2)
    for _ in range(300):
        m, k = rng.randrange(-4000, 4000), rng.randrange(0, 11)
        x = math.pi * m / 2**k * (1 + rng.choice([0, 0, 1e-16, -2e-16, 1e-13]))
        angle = read_double(f64(x), 10, False)
        c = circ(1, {"g": "rz", "q": [0], "a": [angle]})
        result = qucert.check(equiv11(c, copy.deepcopy(c), "pass", {"type": "phase-polynomial"}, scope="interpreted"))
        assert result.ok, (x, angle, result.message)


# -- programs (22.1, 22.3) ---------------------------------------------------------------


def test_lowering_table():
    n, gates = lower("""qreg q[3]; creg c[3];
        id q[0]; x q[0]; y q[1]; z q[2]; h q[0]; s q[0]; sdg q[0]; t q[0]; tdg q[0]; sx q[0]; sxdg q[0];
        swap q[2],q[0];
        cx q[2],q[0]; CX q[0],q[1]; cy q[0],q[1]; cz q[0],q[1]; ch q[0],q[1]; csx q[1],q[0];
        ccx q[2],q[0],q[1]; cswap q[1],q[2],q[0];
        p(pi) q[0]; u1(pi/2) q[1]; rz(pi/4) q[0]; rx(-pi) q[0]; ry(0.3) q[0]; rzz(pi) q[1],q[0];
        u3(pi,0,-pi/2) q[0]; u(0,0,0) q[1]; U(pi/2,pi/4,pi/8) q[2]; u2(0,pi) q[0];
        cp(pi) q[2],q[0]; cu1(pi) q[0],q[2]; crz(pi) q[1],q[0]; crx(pi) q[1],q[0]; cry(pi) q[1],q[0];
        cu3(pi,pi,pi) q[2],q[1]; cu(pi,pi,pi,pi/2) q[2],q[1]; cu(0,0,0,0) q[0],q[1];
        barrier q; barrier q[0],q[2]; measure q -> c;
    """)
    PI, Z = f64(math.pi), f64(0.0)
    P = [1, 0, PI]
    assert n == 3
    assert gates == [
        # (a note on the program above: every qreg precedes the first gate; creg may come anywhere)
        g("x", 0), g("y", 1), g("z", 2), g("h", 0), g("s", 0), g("sdg", 0), g("t", 0), g("tdg", 0), g("sx", 0), g("sxdg", 0),
        g("swap", 2, 0),
        g("x", 0, c=[(2, 1)]), g("x", 1, c=[(0, 1)]), g("y", 1, c=[(0, 1)]), g("z", 1, c=[(0, 1)]), g("h", 1, c=[(0, 1)]),
        g("sx", 0, c=[(1, 1)]),
        g("x", 1, c=[(0, 1), (2, 1)]), g("swap", 2, 0, c=[(1, 1)]),
        g("p", 0, a=[P]), g("p", 1, a=[[1, 1, f64(math.pi / 2)]]), g("rz", 0, a=[[1, 2, f64(math.pi / 4)]]),
        g("rx", 0, a=[[-1, 0, f64(-math.pi)]]), {"g": "ry", "q": [0], "a": [{"rad": [5404319552844595, "18014398509481984"], "f": f64(0.3)}]},
        g("rzz", 1, 0, a=[P]),
        g("u", 0, a=[P, [0, 0, Z], [-1, 1, f64(-math.pi / 2)]]), g("u", 1, a=[[0, 0, Z]] * 3),
        g("u", 2, a=[[1, 1, f64(math.pi / 2)], [1, 2, f64(math.pi / 4)], [1, 3, f64(math.pi / 8)]]),
        g("u", 0, a=[[1, 1], [0, 0, Z], P]),
        g("p", 0, a=[P], c=[(2, 1)]), g("p", 2, a=[P], c=[(0, 1)]), g("rz", 0, a=[P], c=[(1, 1)]), g("rx", 0, a=[P], c=[(1, 1)]),
        g("ry", 0, a=[P], c=[(1, 1)]),
        g("u", 1, a=[P, P, P], c=[(2, 1)]),
        g("u", 1, a=[P, P, P], c=[(2, 1)]), {"g": "gphase", "q": [], "c": [[2, 1]], "a": [[1, 1, f64(math.pi / 2)]]},
        g("u", 1, a=[[0, 0, Z]] * 3, c=[(0, 1)]), {"g": "gphase", "q": [], "c": [[0, 1]], "a": [[0, 0, Z]]},
    ]  # fmt: skip
    # c3x, c4x: controls sorted by qubit; the gphase tolerance applies to the fourth parameter of cu only
    n, gates = lower("qreg a[2]; qreg b[3]; c3x b[2],a[1],b[0],a[0]; c4x b[2],b[1],b[0],a[1],a[0]; cu(4e-16,0,0,4e-16) a[0],b[0];")
    assert n == 5 and gates[0] == g("x", 0, c=[(1, 1), (2, 1), (4, 1)]) and gates[1] == g("x", 0, c=[(1, 1), (2, 1), (3, 1), (4, 1)])
    assert isinstance(gates[2]["a"][0], dict) and gates[3]["a"] == [[0, 0, f64(4e-16)]]


def test_registers_and_broadcast():
    n, gates = lower("qreg a[2]; qreg b[2]; creg m[2]; h a; cx a,b; cx a[1],b; cx a,b[0]; rz(pi) b; swap a,b; measure a -> m; measure b[1] -> m[0];")
    assert n == 4
    assert gates == [g("h", 0), g("h", 1), g("x", 2, c=[(0, 1)]), g("x", 3, c=[(1, 1)]),
                     g("x", 2, c=[(1, 1)]), g("x", 3, c=[(1, 1)]), g("x", 2, c=[(0, 1)]), g("x", 2, c=[(1, 1)]),
                     g("rz", 2, a=[[1, 0, f64(math.pi)]]), g("rz", 3, a=[[1, 0, f64(math.pi)]]),
                     g("swap", 0, 2), g("swap", 1, 3)]  # fmt: skip
    assert lower("qreg q[16384];")[0] == 16384
    assert lower("qreg a[16383]; qreg b[1];")[0] == 16384


INSIDE = [
    "qreg q[1];", "qreg q[1];   ", "qreg q[1];\n// trailing comment", "qreg q[1]; // c ; h q[0]\nh q[0];", "qreg q[2]; barrier q;",
    "creg c[1]; qreg q[1];", "qreg q[1]; creg c[1]; qreg r[1];", "qreg q[1]; h q[0]; creg c[1]; measure q[0] -> c[0];",
    "qreg q[1]; creg c[1]; measure q -> c; measure q -> c; barrier q;", "qreg q1_A[1]; h q1_A [ 0 ] ;", "qreg q[1];h\tq\n[0]\r\n;",
    "qreg q[2]; creg c[2]; measure q[0] -> c[1]; h q[1];", "qreg q[1]; rx ( pi ) q[0];", "qreg q[1]; rx(pi)q[0];",
    "qreg q[2]; creg c[2]; h q; measure q->c;", "qreg q[1]; creg c[999999999];", "qreg q[1];h q[0];//x", "qreg q[1];//x\rh q[0];\n",
    # names are words that start with a lower-case letter and are not reserved (22.1); these are not
    "qreg pI[1]; rx(pi) pI[0];", "qreg hh[1]; h hh[0];", "qreg qreg1[1]; h qreg1;", "qreg cnot[1]; creg ccz[1]; measure cnot -> ccz;",
    "qreg openqasm[1];", "qreg oPENQASM[1];", "qreg iF[1];", "qreg u4[1];", "qreg q[1]; creg cX[1];",
    "qreg q[2]; barrier q, q[0];", "qreg q[1]; barrier q[0], q[0];", "qreg a[1]; qreg b[2]; barrier a, b;",
    "qreg q[1]; creg c[1]; measure q->c; barrier q;", "qreg q[1]; rx(-pi/2)q[0];", "qreg q [ 1 ] ; h q [ 0 ] ;",
    "qreg q[1]; creg c[1]; measure q[0]->c[0];", "qreg q[1]; rx(1.5e0+.5-2.*pi) q[0];",
]  # fmt: skip
RESERVED_WORDS = ("include qreg creg gate opaque barrier measure reset if pi sin cos tan exp ln sqrt "
                  "id x y z h s sdg t tdg sx sxdg swap cx cy cz ch csx ccx c3x c4x cswap p u1 rz rx ry rzz u3 u u2 "
                  "cp cu1 crz crx cry cu3 cu u0 rxx rccx rc3x c3sqrtx").split()  # fmt: skip
OUTSIDE = [
    # reserved words are not register names (22.1), neither for a qreg nor for a creg
    "qreg pi[1]; rx(pi) pi[0];", "qreg h[1]; h h[0];", "qreg qreg[1]; h qreg;", "qreg measure[1]; creg c[1]; measure measure -> c;",
    *[f"qreg {word}[1];" for word in RESERVED_WORDS], *[f"qreg q[1]; creg {word}[1];" for word in RESERVED_WORDS],
    "qreg U[1];", "qreg CX[1];", "qreg OPENQASM[1];",
    "", ";", "qreg q[1];;", "qreg q[1]; h q[0]", "qreg q[1]\n", "h q[0];", "creg c[1];", "qreg q[0];", "qreg q[16385];",
    "qreg a[16384]; qreg b[1];", "qreg q[1]; qreg q[1];", "qreg q[1]; creg q[1];", "creg q[1]; qreg q[1];", "qreg Q[1];", "qreg _q[1];",
    "qreg 1q[1];", "qreg q[01];", "qreg q[1.0];", "qreg q[1e0];", "qreg q[-1];", "qreg q[];", "qreg q;", "qreg q[1][1];", "qreg q[1] r[1];",
    "qreg q[1]; h q[0]; qreg r[1];", "qreg q[1]; creg c[1]; measure q -> c; qreg r[1];", "qreg q[1]; barrier q[0]; qreg r[1];",
    "qreg q[1]; id q[0]; qreg r[1];", "qreg q[1]; h q[1];", "qreg q[1]; h r[0];", "qreg q[1]; creg c[1000000000];", "qreg q[1]; creg c[0999];",
    "qreg q[1]; h q[00];", "qreg q[1]; h q[0.];", "qreg q[1]; h;", "qreg q[1]; h q[0] q[0];", "qreg q[1]; h q[0],;", "qreg q[1]; h ,q[0];",
    "qreg q[2]; h q[0],q[1];", "qreg q[2]; cx q[0];", "qreg q[2]; cx q[0],q[0];", "qreg q[2]; cx q,q;", "qreg q[2]; cx q,q[1];",
    "qreg q[2]; cx q[0],q;", "qreg a[2]; qreg b[3]; cx a,b;", "qreg q[3]; ccx q[0],q[1],q[0];", "qreg q[2]; swap q[1],q[1];",
    "qreg q[1]; H q[0];", "qreg q[1]; X q[0];", "qreg q[2]; Cx q[0],q[1];", "qreg q[1]; u0(1) q[0];", "qreg q[2]; rxx(pi) q[0],q[1];",
    "qreg q[2]; ccz q[0],q[1];", "qreg q[1]; sxdg() q[0];", "qreg q[1]; h() q[0];", "qreg q[1]; h(1) q[0];", "qreg q[1]; rx q[0];",
    "qreg q[1]; rx() q[0];", "qreg q[1]; rx( ) q[0];",
    "qreg q[1]; rx(1,2) q[0];", "qreg q[1]; u2(1) q[0];", "qreg q[2]; cu(1,2,3) q[0],q[1];", "qreg q[1]; rx(1,) q[0];",
    "qreg q[1]; rx(1 q[0];", "qreg q[1]; rx 1) q[0];", "qreg q[1]; rx(1)) q[0];", "qreg q[1]; rx(4294967296) q[0];",
    "qreg q[1]; reset q[0];", "qreg q[1]; gate g a { h a; }", "qreg q[1]; opaque g a;", "qreg q[1]; creg c[1]; if (c==1) x q[0];",
    'qreg q[1]; include "other.inc";', 'qreg q[1]; include "qelib1.inc";', "qreg q[1]; OPENQASM 2.0;", "qreg q[1]; barrier;",
    "qreg q[1]; creg c[1]; barrier c;", "qreg q[1]; barrier r;", "qreg q[1]; barrier q,;",
    "qreg q[1]; creg c[1]; measure q[0];", "qreg q[1]; creg c[1]; measure q[0] -> q[0];", "qreg q[1]; creg c[1]; measure c[0] -> c[0];",
    "qreg q[2]; creg c[1]; measure q -> c;", "qreg q[1]; creg c[1]; measure q -> c[0];", "qreg q[1]; creg c[1]; measure q[0] -> c;",
    "qreg q[1]; creg c[1]; measure q[0] -> c[1];", "qreg q[1]; creg c[1]; measure q[0] -> c[0] -> c[0];", "qreg q[1]; creg c[1]; measure q[0] - > c[0];",
    "qreg q[1]; creg c[1]; measure q[0] -> c[0]; h q[0];", "qreg q[2]; creg c[2]; measure q[1] -> c[1]; cx q[0],q[1];",
    "qreg q[2]; creg c[2]; measure q[1] -> c[1]; h q;", "qreg q[1]; creg c[1]; measure q -> c; id q[0];", "qreg q[1]; creg c[0];",
    "qreg q[1]; h q[0]; /* c */", "qreg q[1]; h q[0]; # c", "qreg q[1]; h q[0];\x0c", "qreg q[1]; h q[0];\x00", "qreg q[1]; h q\u00a0[0];",
    "qreg q[1]; h q[0]; é", "qreg q[1]; / / c\n", "qreg q[1]; h q[0] // no semicolon\n", "qreg q[1]; h q[9999999999999999999999];",
    "qreg q[1]; h q[0];\x7f", "qreg q[1]; h q[0]; // tab is fine, vertical tab is not\x0b\n", "qreg q[1]; // é\n", "qreg q[1]; h q[0];\x0b",
    "qreg q[1]; h q_[0];", "qreg q[1]; h q[0]; _", "qreg q[9999999999999999999999];", "qreg q[1]; creg c[9999999999999999999999];",
    'qreg q[1]; h "qelib1.inc";', 'qreg q[1]; h q[0]; "x";', "qreg q[1]; rx(pi)q [0] q;", "qregq[1];", "qreg q[1]; hq[0];",
]  # fmt: skip


@pytest.mark.parametrize("body", INSIDE)
def test_inside_the_profile(body):
    assert reason(body) is None


@pytest.mark.parametrize("body", OUTSIDE)
def test_outside_the_profile(body):
    assert reason(body) == "source_profile"


def test_reserved_words_are_the_documented_list():
    assert qasm.RESERVED == set(RESERVED_WORDS) | {"U", "CX"}  # upper case: never a name anyway
    assert set(qasm.GATES) <= qasm.RESERVED  # every statement name of 22.3 that could be a name


def test_header():
    for head in ("OPENQASM 2.0;", "OPENQASM 2.0;include \"qelib1.inc\";", "  OPENQASM\n2.0 ; include\"qelib1.inc\" ;",
                 "// first a comment\nOPENQASM 2.0;\n", "OPENQASM//x\n2.0;"):  # fmt: skip
        assert qasm.lower(head + "qreg q[1];", 10, 10)[0] == 1, head
    for head in ("", "OPENQASM 3.0;", "OPENQASM 2;", "OPENQASM 2.00;", "openqasm 2.0;", "OPENQASM2.0;", "OPENQASM 2.0", "OPENQASM 2 . 0;", "OPENQASM 2.0e0;",
                 'include "qelib1.inc"; OPENQASM 2.0;', 'OPENQASM 2.0; include "qelib2.inc";', "OPENQASM 2.0; include qelib1.inc;",
                 'OPENQASM 2.0; include "qelib1.inc" ; include "qelib1.inc";', "OPENQASM 2.0; OPENQASM 2.0;", "\ufeffOPENQASM 2.0;",
                 'OPENQASM 2.0; include "qelib1.inc" x;', "OPENQASM 2.0 2.0;", 'OPENQASM 2.0; include "qelib1.inc ";',
                 'OPENQASM 2.0; include "qelib1 .inc";', 'OPENQASM 2.0; include "QELIB1.INC";'):  # fmt: skip
        with pytest.raises(Invalid) as err:
            qasm.lower(head + "qreg q[1];", 10, 10)
        assert err.value.code == "source_profile", head


def test_bounded_work():
    # more gates than the circuit has: stopped at once, as a mismatch
    assert reason("qreg q[16384]; h q; h q;", max_gates=20000) == "source_mismatch"
    assert reason("qreg q[2]; h q;", max_gates=2) is None and reason("qreg q[2]; h q;", max_gates=1) == "source_mismatch"
    assert reason("qreg a[8192]; qreg b[8192];" + "cx a, b;" * 100000, max_gates=0) == "source_mismatch"
    # statements that make no gate cost no loop over the register
    import time

    start = time.perf_counter()
    assert reason("qreg q[16384]; creg c[16384];" + "id q;" * 20000 + "barrier q; measure q -> c;" * 20000) is None
    assert time.perf_counter() - start < 20


# -- in a certificate ---------------------------------------------------------------------


def bell_cert(text, gates, n=2, verdict="pass", **kw):
    circuit = circ(n, *gates)
    circuit["source"] = source(text)
    target = {"kind": "probabilities", "entries": [[0, [1, 2]], [3, [1, 2]]]}
    return state11(circuit, target, verdict, EV, qubits=[0, 1], **kw)


BELL = HEAD + "qreg q[2];\ncreg c[2];\nh q[0];\ncx q[0],q[1];\nmeasure q -> c;\n"
BELL_GATES = [g("h", 0), g("x", 1, c=[(0, 1)])]


def test_source_text_in_a_certificate():
    cert = bell_cert(BELL, BELL_GATES)
    result = qucert.check(cert)
    assert result.ok and result.report["requires"] == ["source-text"]
    assert result.report["circuits"]["circuit"]["source_text_checked"] is True
    assert "embedded program text" in result.report["note"]
    # the file passed as well: its bytes must be those of the text
    assert qucert.check(cert, sources={"circuit": BELL.encode()}).report["circuits"]["circuit"]["source_compared"] is True
    assert qucert.check(cert, sources={"circuit": BELL.encode() + b"\n"}).reason == "source_mismatch"
    # any other gate list is a mismatch, also an equivalent one
    for gates in ([g("h", 0)], BELL_GATES + [g("z", 0)], [g("x", 1, c=[(0, 1)]), g("h", 0)], [],
                  [g("u", 0, a=[(1, 1), (0, 0), (1, 0)]), g("x", 1, c=[(0, 1)])],
                  [g("h", 0), g("z", 1, c=[(0, 1)])], [g("h", 0), g("x", 1, c=[(0, 1)]), g("gphase", a=[(0, 0)])]):  # fmt: skip
        assert qucert.check(bell_cert(BELL, gates)).reason == "source_mismatch", gates
    assert qucert.check(bell_cert(BELL, BELL_GATES + [g("h", 2), g("h", 2)], n=3)).reason == "source_mismatch"  # num_qubits
    # hash and size are those of the text
    for edit in (lambda s: s.update(size=s["size"] + 1), lambda s: s.update(sha256="0" * 64), lambda s: s.update(text=s["text"] + " ")):
        bad = bell_cert(BELL, BELL_GATES)
        edit(bad["circuits"]["circuit"]["source"])
        assert qucert.check(seal(bad)).reason == "source_mismatch"
    # outside the profile
    assert qucert.check(bell_cert(BELL + "reset q[0];\n", BELL_GATES)).reason == "source_profile"
    assert qucert.check(bell_cert(BELL.replace("h q[0]", "h q[0]; measure q[0] -> c[0]; h q[0]"), BELL_GATES)).reason == "source_profile"
    assert qucert.check(bell_cert(BELL + "é", BELL_GATES)).reason == "source_profile"
    # format must be qasm2-flat; requires must list source-text; the member is unknown to a 1.0 file
    bad = bell_cert(BELL, BELL_GATES)
    bad["circuits"]["circuit"]["source"]["format"] = "openqasm2"
    assert qucert.check(seal(bad)).reason == "malformed"
    bad = bell_cert(BELL, BELL_GATES)
    bad["requires"] = []
    assert qucert.check(seal(bad)).reason == "malformed"
    bad = bell_cert(BELL, BELL_GATES)
    bad["circuits"]["circuit"]["source"]["text"] = 5
    assert qucert.check(seal(bad)).reason == "malformed"
    old = bell_cert(BELL, BELL_GATES)
    old["qucert_version"] = "1.0"
    del old["requires"]
    old["evidence"] = {"type": "recompute"}
    assert qucert.check(seal(old)).reason == "unknown_member"
    del old["circuits"]["circuit"]["source"]["text"]
    assert qucert.check(seal(old)).ok
    # the lone surrogate cannot be hashed
    bad = bell_cert(BELL, BELL_GATES)
    bad["circuits"]["circuit"]["source"]["text"] = "\ud800"
    assert qucert.check(bad).status == "invalid"


def test_the_text_is_lowered_with_the_certificates_max_k():
    text = HEAD + "qreg q[1];\nrz(pi/2048) q[0];\n"
    f = f64(math.pi / 2048)
    as_rad = {"g": "rz", "q": [0], "a": [{"rad": rat(Fraction(math.pi / 2048)), "f": f}]}
    as_grid = {"g": "rz", "q": [0], "a": [[1, 11, f]]}
    for max_k, right, wrong, why in ((10, as_rad, as_grid, "angle_rule"), (11, as_grid, as_rad, "source_mismatch")):
        for gate, expect in ((right, "valid"), (wrong, why)):
            a, b = circ(1, gate), circ(1, copy.deepcopy(gate))
            a["source"] = source(text)
            cert = equiv11(a, b, "pass", {"type": "phase-polynomial"}, phase=False, max_k=max_k)
            cert["angle_rule"]["max_k"] = max_k
            from helpers import derived_ring_order

            cert["ring_order"] = derived_ring_order(cert)
            result = qucert.check(seal(cert))
            assert (result.reason or "valid") == expect, (max_k, gate, result.message)


def test_source_text_with_1_0_evidence():
    cert = load11("emitted/bell-linked-exact-state-pass.json")
    assert cert["evidence"] == {"type": "recompute"} and cert["requires"] == ["source-text"]
    assert qucert.check(cert).ok
    cert["circuits"]["circuit"]["gates"].append({"g": "z", "q": [0]})
    assert qucert.check(seal(cert)).reason == "source_mismatch"


def test_emitted_sources_lower_to_the_emitted_gate_lists():
    from helpers import EXAMPLES11

    seen = 0
    for path in sorted((EXAMPLES11 / "emitted").glob("*.json")):
        cert = load11(f"emitted/{path.name}")
        for name, circuit in cert["circuits"].items():
            n, gates = qasm.lower(circuit["source"]["text"], cert["angle_rule"]["max_k"], 10**6)
            assert (n, gates) == (circuit["num_qubits"], circuit["gates"]), (path.name, name)
            seen += 1
    assert seen >= 20


def test_emitted_source_files_are_the_embedded_texts():
    """Section 22: a source file passed as well must have the bytes of the text."""
    from helpers import EXAMPLES11

    compared = 0
    for path in sorted((EXAMPLES11 / "emitted").glob("*.json")):
        cert = load11(f"emitted/{path.name}")
        sources = {}
        for name, circuit in cert["circuits"].items():
            file = EXAMPLES11 / "emitted" / "sources" / circuit["source"].get("name", "-")
            if file.is_file():
                sources[name] = file.read_bytes()
        if sources:
            result = qucert.check(cert, sources=sources)
            assert result.ok and all(result.report["circuits"][name]["source_compared"] for name in sources), path.name
            name = next(iter(sources))
            assert qucert.check(cert, sources={name: sources[name] + b" "}).reason == "source_mismatch"
            compared += len(sources)
    assert compared >= 10
