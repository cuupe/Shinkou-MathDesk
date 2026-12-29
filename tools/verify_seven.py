"""Optional independent exact QA. Requires SymPy, not used by the calculator.
Run in project root after 'make': python3 tools/verify_seven.py ./out/mathcli
On Windows: py tools/verify_seven.py mathcli.exe
"""
import ast
from pathlib import Path
import subprocess
import sys
import sympy as sp

x = sp.Symbol("x", real=True)
cli = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mathcli").resolve()
functions = {"atan": sp.atan, "sqrt": sp.sqrt, "ln": sp.log, "abs": sp.Abs}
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
        return functions[node.func.id](parse(node.args[0]))
    raise ValueError("Unexpected formula node " + str(node))

def run(*args):
    return subprocess.check_output([str(cli), *args], encoding="utf8").strip()

batch = run("family", "x", "1/(1+x^t)", "1", "6")
for k in range(1,8):
    query = "1/(1+x^%s)" % k if k < 7 else "(1+x^2)/(1+x^4)"
    raw = run("anti", "x", query)
    if not raw.endswith(" + C") or (k < 7 and raw not in batch):
        raise ValueError("Unexpected or inconsistent result " + raw)
    F = parse(ast.parse(raw[:-4].replace("^","**"),mode="eval").body)
    f = 1/(1+x**k) if k < 7 else (1+x*x)/(1+x**4)
    # Remove the absolute value with its actual sign on each component.
    for branch in ((-1,1) if k in (1,3,5) else (1,)):
        G = F.subs(sp.Abs(x+1),branch*(x+1))
        if G.has(sp.Abs):
            raise ValueError("Unresolved absolute value")
        delta = sp.cancel(sp.together(sp.diff(G,x) - f), extension=True)
        if sp.simplify(delta) != 0:
            raise ArithmeticError((query,branch,delta))
    print(query, "F'(x)-f(x) = 0")
