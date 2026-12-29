"""Independent derivative QA of generated rational, logarithmic and
exponential problems. Requires SymPy only for this offline test.
Usage: python3 tools/verify_risch.py ./out/mathcli
"""
from random import Random
import re
import ast
from pathlib import Path
import subprocess
import sys
import sympy as sp

x = sp.Symbol("x", positive=True)
cli = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mathcli").resolve()
functions = {"atan": sp.atan, "sqrt": sp.sqrt, "ln": sp.log, "abs": sp.Abs, "exp": sp.exp, "sin": sp.sin, "cos": sp.cos, "tan": sp.tan}
operators = {ast.Add: lambda a, b: a+b, ast.Sub: lambda a, b: a-b,
             ast.Mult: lambda a, b: a*b, ast.Div: lambda a, b: a/b,
             ast.Pow: lambda a, b: a**b}

def parse(node):
    if isinstance(node, ast.Name) and node.id == "x":
        return x
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return sp.Integer(node.value)
    if isinstance(node, ast.BinOp) and type(node.op) in operators:
        return operators[type(node.op)](parse(node.left),parse(node.right))
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -parse(node.operand)
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and
        node.func.id in functions and len(node.args) == 1 and not node.keywords):
        arg = node.args[0]
        if (node.func.id == "ln" and isinstance(arg, ast.Call) and isinstance(arg.func, ast.Name)
                and arg.func.id == "abs" and len(arg.args) == 1 and not arg.keywords):
            return sp.log(parse(arg.args[0]))
        return functions[node.func.id](parse(arg))
    raise ValueError("Unexpected formula node " + str(node))

def run(*args):
    return subprocess.check_output([str(cli), *args], encoding="utf8").strip()

def decode(text):
    form = parse(ast.parse(text.replace("^", "**").replace("α", "x"), mode="eval").body)
    # Real branch identity d log|v| = dv/v away from zeros.
    form = form.replace(lambda t: t.func == sp.log and t.args[0].func == sp.Abs,
                        lambda t: sp.log(t.args[0].args[0]))
    if form.has(sp.Abs):
        raise ValueError("Unexpected absolute value outside a logarithm")
    return form

def derivative(query):
    raw = run("risch", "x", query).splitlines()[0]
    if not raw.endswith(" + C"):
        raise ValueError((query,raw))
    formula = raw[:-4]
    extra = 0
    if "RootSum(" in formula:
        plain, tail = formula.split("RootSum(")
        formula = plain.rstrip("+") or "0"
        pattern = r"α \| (.+)=0, \(\((.+)\)/\((.+)\)\)\*Log\(x-α\)\)"
        parts = re.fullmatch(pattern,tail)
        if not parts:
            raise ValueError(tail)
        s, p, d = map(decode,parts.groups())
        # Lagrange interpolation at every root gives the derivative p/s.
        if sp.diff(s,x) != d or sp.gcd(s,d) != 1 or sp.degree(p,x) >= sp.degree(s,x):
            raise ArithmeticError(tail)
        extra = p/s
    delta = sp.diff(decode(formula),x) + extra - decode(query)
    if sp.cancel(delta) != 0 and sp.simplify(delta) != 0:
        raise ArithmeticError((query,raw,delta))
    return int(extra != 0)

rng = Random(714)
finite = 0
for i in range(80):
    a,b,c,d,e = [rng.randint(1,4) for j in range(5)]
    k,j = [rng.randint(1,3) for _ in range(2)]
    if i%2:
        s = f"({b}*x^4-{d}*x^2+{c}*x-{a})/(({e}*x+{a})^{k}*(x^2+{b}*x+{d})^{j})"
    else:
        s = f"(x^3+{a}*x-{b})/((x^{c+2}+{a}*x-{d})^{k})"
    finite += derivative(s)
print(f"80 rational identities verified, {finite} finite root sums")
count=0
for t,d in [("exp(x)","exp(x)"),("ln(x)","1/x")]:
    for a in range(1,5):
        for j in range(1,5):
            derivative(f"({a}+{d})/({a}*x+{t})^{j+1}")
            derivative(f"{a}*{t}^{j}+{a*j}*x*{t}^{j-1}*({d})")
            count+=2
print(f"{count} generated exponential and logarithmic identities verified")
for query in ["((2*x+1)*exp(x)+1)/(2*sqrt(x+exp(-x)))",
              "cos(x)*exp(sin(x))/(1+exp(2*sin(x)))",
              "1/(x*(1+ln(x)^2))", "1/sqrt(x^2+1)",
              "(1+exp(x))/(x+exp(x))", "(3*x^3+1)*exp(x^3)"]:
    derivative(query)
    print(query, "ok")
