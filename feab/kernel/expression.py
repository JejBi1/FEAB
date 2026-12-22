"""A safe evaluator of a field given as an expression of the node coordinates (numpy only, no `eval`).

The text is parsed with `ast` and only this grammar is accepted, then evaluated by walking the tree on numpy arrays:
- numbers, the variables of the caller (e.g. x y z r) and the constants pi, e;
- + - * / ** % and the unary + -; comparisons < <= > >= == != (one operator, give 1.0 / 0.0 in `where`);
- the functions sqrt exp log log10 sin cos tan asin acos atan atan2 sinh cosh tanh abs hypot min max floor ceil sign
  where (min / max of two values element by element, where(c, a, b) = a where c holds, else b).
Anything else (attributes, subscripts, names of other objects, lambdas, keyword arguments, strings) is an
ExpressionError at compile time, so a project cannot run code through it. The size is limited (MAX_LENGTH characters,
MAX_NODES tree nodes); the arithmetic is float64 (a huge power gives inf, which the caller refuses as a non-finite value).
"""
from __future__ import annotations

import ast
import operator
from typing import Callable

import numpy as np

MAX_LENGTH = 1000
MAX_NODES = 400

FUNCTIONS: dict[str, tuple[Callable, int]] = {
    "sqrt": (np.sqrt, 1), "exp": (np.exp, 1), "log": (np.log, 1), "log10": (np.log10, 1), "sin": (np.sin, 1),
    "cos": (np.cos, 1), "tan": (np.tan, 1), "asin": (np.arcsin, 1), "acos": (np.arccos, 1), "atan": (np.arctan, 1),
    "atan2": (np.arctan2, 2), "sinh": (np.sinh, 1), "cosh": (np.cosh, 1), "tanh": (np.tanh, 1), "abs": (np.abs, 1),
    "hypot": (np.hypot, 2), "min": (np.minimum, 2), "max": (np.maximum, 2), "floor": (np.floor, 1), "ceil": (np.ceil, 1),
    "sign": (np.sign, 1), "where": (lambda c, a, b: np.where(np.asarray(c) != 0, a, b), 3),
}
CONSTANTS = {"pi": float(np.pi), "e": float(np.e)}
BINARY = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: np.true_divide,
          ast.Pow: np.power, ast.Mod: np.mod}
UNARY = {ast.UAdd: operator.pos, ast.USub: operator.neg}
COMPARE = {ast.Lt: np.less, ast.LtE: np.less_equal, ast.Gt: np.greater, ast.GtE: np.greater_equal, ast.Eq: np.equal,
           ast.NotEq: np.not_equal}


class ExpressionError(ValueError):
    pass


class Expression:
    """A checked expression; `__call__(**variables)` evaluates it on arrays (one value per node) -> float64 array."""

    def __init__(self, text: str, variables: tuple[str, ...]):
        self.text, self.variables = text, tuple(variables)
        if not isinstance(text, str) or not text.strip():
            raise ExpressionError("the expression is empty")
        if len(text) > MAX_LENGTH:
            raise ExpressionError(f"the expression is longer than {MAX_LENGTH} characters")
        try:
            tree = ast.parse(text.strip(), mode="eval")
        except SyntaxError as e:
            raise ExpressionError(f"the expression {text!r} is not valid: {e.msg}") from None
        if sum(1 for _ in ast.walk(tree)) > MAX_NODES:
            raise ExpressionError(f"the expression has more than {MAX_NODES} parts")
        self._check(tree.body)
        self._tree = tree.body
        clash = set(self.variables) & (set(FUNCTIONS) | set(CONSTANTS))
        if clash:
            raise ExpressionError(f"variable names that are functions or constants: {sorted(clash)}")

    def _check(self, node: ast.AST) -> None:
        if isinstance(node, ast.Constant):
            if isinstance(node.value, bool) or not isinstance(node.value, (int, float)):
                raise ExpressionError(f"only numbers are allowed, not {node.value!r}")
            try:
                float(node.value)
            except OverflowError:                         # an integer of more than ~308 digits
                raise ExpressionError("a number in the expression is too large (more than about 1e308)") from None
        elif isinstance(node, ast.Name):
            if node.id not in self.variables and node.id not in CONSTANTS:
                raise ExpressionError(f"unknown name {node.id!r} (variables: {', '.join(self.variables)}; constants: "
                                      f"{', '.join(CONSTANTS)})")
        elif isinstance(node, ast.BinOp):
            if type(node.op) not in BINARY:
                raise ExpressionError(f"the operator {type(node.op).__name__} is not allowed")
            self._check(node.left)
            self._check(node.right)
        elif isinstance(node, ast.UnaryOp):
            if type(node.op) not in UNARY:
                raise ExpressionError(f"the operator {type(node.op).__name__} is not allowed")
            self._check(node.operand)
        elif isinstance(node, ast.Compare):
            if len(node.ops) != 1 or type(node.ops[0]) not in COMPARE:
                raise ExpressionError("a comparison takes one operator (<, <=, >, >=, ==, !=)")
            self._check(node.left)
            self._check(node.comparators[0])
        elif isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.func.id not in FUNCTIONS:
                name = node.func.id if isinstance(node.func, ast.Name) else ast.unparse(node.func)
                raise ExpressionError(f"unknown function {name!r} (functions: {', '.join(FUNCTIONS)})")
            if node.keywords or any(isinstance(a, ast.Starred) for a in node.args):
                raise ExpressionError(f"{node.func.id}: give the arguments by position")
            want = FUNCTIONS[node.func.id][1]
            if len(node.args) != want:
                raise ExpressionError(f"{node.func.id} takes {want} argument(s), not {len(node.args)}")
            for a in node.args:
                self._check(a)
        else:
            raise ExpressionError(f"{type(node).__name__} is not allowed in an expression (numbers, {', '.join(self.variables)}, "
                                  "+ - * / ** %, comparisons and the listed functions)")

    def __call__(self, **values) -> np.ndarray:
        missing = [v for v in self.variables if v not in values]
        if missing:
            raise ExpressionError(f"no value for {missing}")
        arrays = {k: np.asarray(v, float) for k, v in values.items()}
        shape = np.broadcast_shapes(*(a.shape for a in arrays.values())) if arrays else ()
        with np.errstate(all="ignore"):
            out = self._eval(self._tree, arrays)
        return np.broadcast_to(np.asarray(out, float), shape).copy()

    def _eval(self, node, v):
        if isinstance(node, ast.Constant):
            return float(node.value)
        if isinstance(node, ast.Name):
            return v[node.id] if node.id in v else CONSTANTS[node.id]
        if isinstance(node, ast.BinOp):
            return BINARY[type(node.op)](self._eval(node.left, v), self._eval(node.right, v))
        if isinstance(node, ast.UnaryOp):
            return UNARY[type(node.op)](self._eval(node.operand, v))
        if isinstance(node, ast.Compare):
            return COMPARE[type(node.ops[0])](self._eval(node.left, v), self._eval(node.comparators[0], v)).astype(float)
        fn = FUNCTIONS[node.func.id][0]
        return fn(*(self._eval(a, v) for a in node.args))


def compile_expression(text: str, variables: tuple[str, ...] = ("x", "y", "z", "r")) -> Expression:
    """The checked expression (ExpressionError on a syntax error, an unknown name or function, a disallowed construct)."""
    return Expression(text, variables)


def node_field(text: str, nodes: np.ndarray) -> np.ndarray:
    """The expression of x, y, z, r = sqrt(x^2 + y^2) at the nodes (n, 3) -> (n,); ExpressionError when a value is not
    finite (a division by zero, the log of a negative number, an overflow)."""
    X = np.asarray(nodes, float)
    out = compile_expression(text)(x=X[:, 0], y=X[:, 1], z=X[:, 2], r=np.hypot(X[:, 0], X[:, 1]))
    bad = ~np.isfinite(out)
    if bad.any():
        i = int(np.flatnonzero(bad)[0])
        raise ExpressionError(f"the expression {text!r} is not finite at {int(bad.sum())} node(s), e.g. at "
                              f"({X[i, 0]:g}, {X[i, 1]:g}, {X[i, 2]:g})")
    return out
