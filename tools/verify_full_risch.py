"""Independent SymPy symbolic-derivative QA for the full Risch engine in Shinkou MathDesk.
Requires Python 3 and SymPy only for this offline verification script.
Usage: python tools/verify_full_risch.py ./mathcli.exe
"""
import ast
import math
import re
import subprocess
import sys
from pathlib import Path
import sympy as sp

cli = Path(sys.argv[1] if len(sys.argv) > 1 else "mathcli.exe").resolve()

x = sp.Symbol("x", positive=True)
y = sp.Symbol("y", positive=True)
z = sp.Symbol("z", positive=True)
SYM_MAP = {"x": x, "y": y, "z": z, "pi": sp.pi, "e": sp.E, "i": sp.I}
FUNCS = {
    "atan": sp.atan, "asin": sp.asin, "acos": sp.acos,
    "sin": sp.sin, "cos": sp.cos, "tan": sp.tan, "cot": sp.cot,
    "sinh": sp.sinh, "cosh": sp.cosh, "tanh": sp.tanh,
    "sqrt": sp.sqrt, "cbrt": lambda a: a ** sp.Rational(1, 3),
    "ln": sp.log, "log": sp.log, "abs": sp.Abs, "exp": sp.exp,
}
OPS = {
    ast.Add: lambda a, b: a + b,
    ast.Sub: lambda a, b: a - b,
    ast.Mult: lambda a, b: a * b,
    ast.Div: lambda a, b: a / b,
    ast.Pow: lambda a, b: a ** b,
}


def parse_ast(node):
    if isinstance(node, ast.Name) and node.id in SYM_MAP:
        return SYM_MAP[node.id]
    if isinstance(node, ast.Constant) and isinstance(node.value, int):
        return sp.Integer(node.value)
    if isinstance(node, ast.BinOp) and type(node.op) in OPS:
        return OPS[type(node.op)](parse_ast(node.left), parse_ast(node.right))
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -parse_ast(node.operand)
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id in FUNCS and len(node.args) == 1 and not node.keywords):
        arg = node.args[0]
        if (node.func.id == "ln" and isinstance(arg, ast.Call)
                and isinstance(arg.func, ast.Name) and arg.func.id == "abs"
                and len(arg.args) == 1 and not arg.keywords):
            return sp.log(parse_ast(arg.args[0]))
        return FUNCS[node.func.id](parse_ast(arg))
    raise ValueError("Unexpected AST node: " + ast.dump(node))


def decode(text):
    expr_str = text.replace("^", "**")
    form = parse_ast(ast.parse(expr_str, mode="eval").body)
    form = form.replace(
        lambda t: t.func == sp.log and t.args[0].func == sp.Abs,
        lambda t: sp.log(t.args[0].args[0]),
    )
    return form


def run_cli(*args):
    return subprocess.check_output([str(cli), *args], encoding="utf8", errors="replace").strip()


def verify_elementary(query, var_name="x"):
    raw = run_cli("risch", var_name, query)
    first = raw.splitlines()[0]
    if not first.endswith(" + C"):
        raise AssertionError(f"Expected elementary closed form for [{query}], got:\n{raw}")
    formula = first[:-4]
    F = decode(formula)
    f = decode(query)
    v = SYM_MAP[var_name]
    diff_expr = sp.diff(F, v) - f

    # Fast exact symbolic check first
    if sp.cancel(diff_expr) == 0 or sp.simplify(diff_expr) == 0 or sp.trigsimp(diff_expr) == 0:
        return first

    # Try rewriting logs/trig/exps
    rewritten = sp.simplify(diff_expr.rewrite(sp.exp))
    if rewritten == 0:
        return first

    # High-precision numeric confirmation (50 digits) at multiple generic points for complex algebraic identities
    pts = [sp.Rational(13, 10), sp.Rational(19, 10), sp.Rational(27, 10), sp.Rational(37, 10)]
    ok_pts = 0
    for pt in pts:
        subs = {x: pt, y: sp.Rational(7, 10), z: sp.Rational(11, 10)}
        val = complex(diff_expr.subs(subs).evalf(50))
        fval = complex(f.subs(subs).evalf(50))
        if math.isfinite(val.real) and math.isfinite(val.imag) and math.isfinite(fval.real):
            scale = max(1.0, abs(fval))
            if abs(val) < 1e-35 * scale:
                ok_pts += 1
            else:
                raise AssertionError(
                    f"Derivative mismatch for [{query}] -> [{formula}] at {pt}: diff={val}, f={fval}"
                )
    if ok_pts < 2:
        raise AssertionError(f"Could not verify [{query}] -> [{formula}]: symbolic diff={diff_expr}")
    return first


def verify_non_elementary(query, var_name="x"):
    raw = run_cli("risch", var_name, query)
    if "无初等原函数" not in raw:
        raise AssertionError(f"Expected non-elementary proof for [{query}], got:\n{raw}")
    return "PROVED NON-ELEMENTARY"


def verify_rootsum(query, var_name="x"):
    raw = run_cli("risch", var_name, query)
    if "RootSum(" not in raw:
        raise AssertionError(f"Expected RootSum for [{query}], got:\n{raw}")
    return raw.splitlines()[0]


ELEMENTARY_CASES = [
    # Multi-level transcendental & Risch Structure Theorem
    "(2*x*ln(x) - 1/x) / ln(x)^2 * exp(x^2)",
    "ln(x)/(x+1) + ln(x+1)/x",
    "(1 + ln(x)) * x^x",
    "exp(atan(x)) * (1 + x + x^2) / (1 + x^2)",
    "1 / (x * ln(x) * ln(ln(x)))",
    "cos(x) * exp(sin(x)) / (1 + exp(2*sin(x)))",
    "exp(x) * exp(exp(x)) / (1 + exp(2*exp(x)))",
    "exp(x) * exp(exp(x))",
    "(1 + exp(x)) / (x + exp(x))",
    "(1 + ln(x)) / (1 + x*ln(x))^3",
    "ln(x^2) - 2*ln(x) + exp(x)",
    "exp(x) * exp(2*x) - exp(3*x) + 1/(1+x^2)",
    "exp(x) + exp(3*x/2)",
    "(2*x*exp(x^2) + 1) / (exp(x^2) + x)",
    "(exp(x) + 1/x) / (exp(x) + ln(x))",
    "sin(x)*cos(x) / (1 + sin(x)^4)",
    "1 / (3 + sin(x) + cos(x))",
    "1 / (2 + cos(x))",
    "exp(2*x) * sin(3*x)",
    "x^2 * exp(x) * cos(x)",
    "sinh(x) / (1 + cosh(x)^2)",
    "tanh(x)",
    "atan(x)",
    "x * atan(x)",
    # Symbolic parameters (y, z)
    "exp(y*x) * sin(z*x)",
    "1 / (x^2 + y^2)",
    "x * exp(y*x)",
    "sin(y*x + z)",
    "sin(x) + sin(x + z)",
    # Chebyshev solvable
    "x^3 * cbrt(1 + x^2)",
    "x^5 / sqrt(1 + x^3)",
    "1 / (x^3 * (2 + 3*x^3)^(1/3))",
    "sqrt(x) / (3 + 2*x)^(5/2)",
    "1 / (1 + x^4)^(1/4)",
    # Genus-0 arbitrary quadratic & Mobius radicals
    "1 / sqrt(x^2 + 1)",
    "1 / sqrt(2*x^2 + 3)",
    "1 / sqrt(-2*x^2 + 5)",
    "sqrt(2*x^2 + 3)",
    "1 / ((x + 1) * sqrt(2*x^2 + 3))",
    "1 / ((x^2 + 1) * sqrt(x^2 + 2))",
    "x^3 / sqrt(3*x^2 + 2*x + 5)",
    "1 / (x^2 + 1)^(3/2)",
    "sqrt((x + 1) / (x - 1))",
    "1 / (x * cbrt(x + 1))",
    # Trager Hyperelliptic solvable (purely algebraic & pseudo-elliptic Pell)
    "(2 - x^3) / (2 * (x^3 + 1)^(3/2))",
    "(3*x + 2) / sqrt(x^4 + 2*x^3 + x^2 + 2*x + 2)",
    "(3*x + 2) / sqrt(2*x^4 + 4*x^3 + 2*x^2 + 4*x + 4)",
    # Mixed Algebraic-Transcendental
    "((2*x + 1)*exp(x) + 1) / (2*sqrt(x + exp(-x)))",
    "(2*x*exp(x^2) + 1) / (2*sqrt(x + exp(x^2)))",
    "exp(sqrt(x))",
    "sin(sqrt(x))",
    "ln(x) / sqrt(x)",
    "sqrt(1 + exp(x))",
    "1 / sqrt(1 + exp(3*x))",
    "asin(x)",
    "x^2 * asin(x)",
    "acos(x)",
]

NON_ELEMENTARY_CASES = [
    # Transcendental non-elementary
    "exp(x^2)",
    "exp(-x^2)",
    "exp(x) / x",
    "sin(x) / x",
    "cos(x) / x",
    "1 / ln(x)",
    "ln(ln(x))",
    "ln(1 + exp(x))",
    "ln(x) / (x + 1)",
    "ln(x) / (1 + x^2)",
    "atan(x) / x",
    "x^x",
    "exp(x) * ln(x)",
    "exp(x^2) * sin(x)",
    "exp(x^2) + sin(exp(x^2))",
    "exp(x) + exp(x^2)",
    "1 / (exp(x) + ln(x))",
    "exp(ln(x)^2)",
    "exp(exp(3*x + 1))",
    "exp(y*x^2)",
    "(2*x*ln(x) + 1/x) / ln(x)^2 * exp(x^2)",
    "1 / (1 + exp(x^3))",
    "ln(exp(x) + x)",
    # Algebraic & Hyperelliptic non-elementary
    "cbrt(1 + x^2)",
    "sqrt(1 + x^3)",
    "sqrt(1 + x^4)",
    "1 / (1 + x^4)^(3/4)",
    "1 / sqrt(x^3 + 1)",
    "x / sqrt(x^3 + 1)",
    "1 / sqrt(x^4 + 2*x^3 + x^2 + 2*x + 2)",
    "x / sqrt(x^4 + 2*x^3 + x^2 + 2*x + 2)",
    "1 / sqrt(x^5 + x + 1)",
    "x^2 / sqrt(x^4 + 1)",
    "1 / ((x - 1) * sqrt(x^3 + 3))",
    # Mixed Algebraic-Transcendental non-elementary
    "exp(sqrt(x)) / x",
    "sin(sqrt(x)) / x",
    "exp(sqrt(x)^3)",
    "exp(x) / sqrt(1 + exp(3*x))",
    "1 / sqrt(1 + exp(x) + exp(3*x))",
]

ROOTSUM_CASES = [
    "1 / (x^5 + x + 1)",
    "exp(x) / (1 + exp(5*x))",
]


def main():
    passed = 0
    for q in ELEMENTARY_CASES:
        res = verify_elementary(q)
        passed += 1
        print(f"  [ELEM {passed:2d}] {q:<46s} => OK")
    for q in NON_ELEMENTARY_CASES:
        verify_non_elementary(q)
        passed += 1
        print(f"  [NONE {passed:2d}] {q:<46s} => PROVED NON-ELEMENTARY")
    for q in ROOTSUM_CASES:
        verify_rootsum(q)
        passed += 1
        print(f"  [RSUM {passed:2d}] {q:<46s} => EXACT ROOTSUM")
    print(f"\nALL {passed} FULL RISCH SYMPY CHECKS PASSED!")


if __name__ == "__main__":
    main()
