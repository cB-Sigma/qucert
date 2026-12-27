"""No closure in the checker reads a loop variable after the loop has moved on.

A generator expression or lambda evaluates its body when it is consumed or called.  Built inside a
loop or comprehension and kept (stored in a list, returned, passed on unevaluated), it then sees the
*last* value of the loop variable.  That was a soundness bug in phasepoly._equal_phases.  This test
walks the syntax trees of the package and allows such a closure only when it is a generator expression
passed straight to a call (`sum(... for ...)`, `all(...)`), which consumes it before the loop continues.
"""

import ast
from pathlib import Path

import qucert

SRC = Path(qucert.__file__).parent
LOOPS = (ast.For, ast.AsyncFor, ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)


def _bound(target) -> set:
    return {node.id for node in ast.walk(target) if isinstance(node, ast.Name)}


def _lazy_reads(node) -> set:
    """Names read in the part of a lambda, def or generator expression that runs later."""
    if isinstance(node, ast.GeneratorExp):
        own = set().union(*(_bound(g.target) for g in node.generators))
        # the first iterable is evaluated at once; everything else when the generator is consumed
        parts = [node.elt] + [g.iter for g in node.generators[1:]] + [c for g in node.generators for c in g.ifs]
    else:
        args = node.args
        own = {a.arg for a in args.posonlyargs + args.args + args.kwonlyargs}
        own |= {a.arg for a in (args.vararg, args.kwarg) if a is not None}
        parts = [node.body] if isinstance(node, ast.Lambda) else list(node.body)
        for part in parts:
            own |= {n.id for n in ast.walk(part) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)}
    return {n.id for part in parts for n in ast.walk(part) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load)} - own


def late_bindings(tree) -> list:
    found = []

    def visit(node, loop_vars: frozenset, parent) -> None:
        if isinstance(node, (ast.Lambda, ast.FunctionDef, ast.GeneratorExp)):
            consumed_now = isinstance(node, ast.GeneratorExp) and isinstance(parent, ast.Call) and node in parent.args
            captured = _lazy_reads(node) & loop_vars
            if captured and not consumed_now:
                found.append((node.lineno, type(node).__name__, sorted(captured)))
        inner = loop_vars
        if isinstance(node, (ast.FunctionDef, ast.Lambda)):
            inner = frozenset()  # its own loops start afresh; outer captures were judged above
        if isinstance(node, (ast.For, ast.AsyncFor)):
            inner = inner | _bound(node.target)
        if isinstance(node, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)):
            inner = inner | set().union(*(_bound(g.target) for g in node.generators))
        for child in ast.iter_child_nodes(node):
            visit(child, frozenset(inner), node)

    visit(tree, frozenset(), None)
    return found


def test_the_detector_finds_the_pattern():
    bad = "streams = [((M, d) for M in combos(support)) for support, d in residue]\n"
    assert late_bindings(ast.parse(bad)) == [(1, "GeneratorExp", ["d"])]
    assert late_bindings(ast.parse("fs = [lambda: i for i in range(3)]\n")) == [(1, "Lambda", ["i"])]
    assert late_bindings(ast.parse("for i in range(3):\n    fs.append(lambda x: x + i)\n")) == [(2, "Lambda", ["i"])]
    assert late_bindings(ast.parse("for i in range(3):\n    def f():\n        return i\n")) == [(2, "FunctionDef", ["i"])]
    # consumed on the spot, bound as a default, or built by a function: fine
    good = ("totals = [sum(d * x for x in xs) for d in ds]\n"
            "fs = [lambda i=i: i for i in range(3)]\n"
            "streams = [make(support, d) for support, d in residue]\n"
            "for i in range(3):\n    total = sum(x + i for x in xs)\n")  # fmt: skip
    assert late_bindings(ast.parse(good)) == []


def test_no_closure_in_the_package_binds_a_loop_variable_late():
    files = sorted(SRC.glob("*.py"))
    assert len(files) > 10
    for path in files:
        assert late_bindings(ast.parse(path.read_text(encoding="utf-8"))) == [], path.name
