"""The numbers of a recipe: an expression with the names of the grid, of the
model and of what RADEX gave back. It has the arithmetic of Python -- numbers,
+ - * / **, and a few functions -- and nothing else: no names but those it is
given, no attributes, no indexing. What is given may be one number or an
array; an expression works on either.
"""

import ast
import math
import operator

import numpy as np


class RecipeError(ValueError):
    """What is wrong with a recipe."""


def significant(value, digits):
    """`value` to `digits` significant digits: the number it is once written with that many and read back. The
    SuperMongo recipes of make.libs rounded what they gave RADEX in this way, in steps of their own; a recipe says so
    where it matters for a library to come out the same to the last digit."""
    if isinstance(value, np.ndarray):
        return np.array([significant(each, digits) for each in value.tolist()], dtype=float)
    return float('%.*g' % (digits, value))


# name: (for numbers, for arrays)
FUNCTIONS = {
    'sqrt': (math.sqrt, np.sqrt),
    'exp': (math.exp, np.exp),
    'log': (math.log, np.log),
    'log10': (math.log10, np.log10),
    'abs': (abs, np.abs),
}
OPERATORS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv, ast.Pow: operator.pow}


def _function(name):
    if name == 'sig':
        return lambda value, digits: significant(value, int(digits))
    if name not in FUNCTIONS:
        raise RecipeError('%s is not a function a recipe has: %s' % (name, ', '.join(sorted(list(FUNCTIONS) + ['sig']))))
    for_number, for_array = FUNCTIONS[name]
    return lambda value: for_array(value) if isinstance(value, np.ndarray) else for_number(value)


def _check(node, text):
    """Whether `node` is of a kind a recipe may use; the error says where it is not."""
    if isinstance(node, ast.Constant):
        if isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
            return
    elif isinstance(node, ast.Name):
        if node.id.isidentifier():
            return
    elif isinstance(node, ast.BinOp):
        if type(node.op) in OPERATORS:
            _check(node.left, text)
            _check(node.right, text)
            return
    elif isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        _check(node.operand, text)
        return
    elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
        wanted = 2 if node.func.id == 'sig' else 1
        if len(node.args) != wanted:
            raise RecipeError('%s: %s takes %s' % (text, node.func.id, 'a value and the number of its significant digits' if wanted == 2 else 'one value'))
        _function(node.func.id)
        for argument in node.args:
            _check(argument, text)
        return
    raise RecipeError('%s: a recipe has numbers, the names it is given, + - * / **, and the functions %s and sig' % (
        text, ', '.join(sorted(FUNCTIONS))))


def _value(node, names, text):
    if isinstance(node, ast.Constant):
        return float(node.value)
    if isinstance(node, ast.Name):
        if node.id not in names:
            raise RecipeError('%s: %s is not known there; the names there are %s' % (text, node.id, ', '.join(sorted(names))))
        return names[node.id]
    if isinstance(node, ast.BinOp):
        return OPERATORS[type(node.op)](_value(node.left, names, text), _value(node.right, names, text))
    if isinstance(node, ast.UnaryOp):
        inner = _value(node.operand, names, text)
        return -inner if isinstance(node.op, ast.USub) else inner
    return _function(node.func.id)(*[_value(argument, names, text) for argument in node.args])


class Expression:
    """An expression of a recipe, checked once; `names` is what it may use when it is evaluated."""

    def __init__(self, given):
        self.given = given
        self.text = str(given)
        try:
            self.tree = ast.parse(self.text, mode='eval').body
        except SyntaxError as error:
            raise RecipeError('%s is not an expression: %s' % (self.text, error.msg)) from None
        _check(self.tree, self.text)

    def __call__(self, names):
        return _value(self.tree, names, self.text)

    def uses(self):
        """The names the expression may need, as they are written in it (those that are not given are an error when
        it is evaluated)."""
        return sorted({node.id for node in ast.walk(self.tree) if isinstance(node, ast.Name) and node.id not in FUNCTIONS and node.id != 'sig'})


def number_or_expression(given, what):
    """A value of a recipe that may be a number or an expression: a number as it is, a text as an Expression."""
    if isinstance(given, bool) or not isinstance(given, (int, float, str)):
        raise RecipeError('%s: a number or an expression, not %r' % (what, given))
    return float(given) if isinstance(given, (int, float)) else Expression(given)
