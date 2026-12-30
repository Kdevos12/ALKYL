"""The kernel claims Python 3.9, so the claim is enforced here, not only in CI.

A GitHub runner that stops shipping an old interpreter must not quietly turn
this promise into an untested one, so the check lives in the suite as well.
"""

import ast
import pathlib

import pytest

SRC = pathlib.Path(__file__).parent.parent / "src"
MODULES = sorted(SRC.rglob("*.py"))

# Python 3.9 evaluates annotations, and rejects two things there: subscripted
# builtins (list[str]) and PEP 604 unions (str | None). Subscripted typing
# generics such as Dict[str, Any] are fine, so they are not flagged.
BUILTIN_GENERICS = {"list", "dict", "tuple", "set", "frozenset", "type"}


def is_modern_annotation(node: ast.AST) -> bool:
    if isinstance(node, ast.Subscript):
        target = node.value
        return isinstance(target, ast.Name) and target.id in BUILTIN_GENERICS
    if isinstance(node, ast.BinOp):
        return isinstance(node.op, ast.BitOr)
    return False


def has_future_annotations(tree: ast.Module) -> bool:
    for node in tree.body:
        if isinstance(node, ast.ImportFrom) and node.module == "__future__":
            if any(alias.name == "annotations" for alias in node.names):
                return True
    return False


@pytest.mark.parametrize("path", MODULES, ids=lambda p: p.name)
def test_parses_as_python_39(path):
    source = path.read_text(encoding="utf-8")
    try:
        ast.parse(source, feature_version=(3, 9))
    except SyntaxError as exc:
        pytest.fail(f"{path.name}:{exc.lineno} is not valid Python 3.9: {exc.msg}")


@pytest.mark.parametrize("path", MODULES, ids=lambda p: p.name)
def test_modern_annotations_are_postponed(path):
    """Any module using list[str] or str | None must postpone its annotations."""
    tree = ast.parse(path.read_text(encoding="utf-8"), feature_version=(3, 9))
    if has_future_annotations(tree):
        return
    offenders = []
    for node in ast.walk(tree):
        annotations = []
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            annotations = [a.annotation for a in node.args.args if a.annotation]
            annotations += [a.annotation for a in node.args.kwonlyargs if a.annotation]
            if node.returns:
                annotations.append(node.returns)
        elif isinstance(node, ast.AnnAssign) and node.annotation:
            annotations = [node.annotation]
        for annotation in annotations:
            if is_modern_annotation(annotation):
                offenders.append(ast.unparse(annotation)
                                 if hasattr(ast, "unparse") else "annotation")
    assert not offenders, (
        f"{path.name} evaluates {offenders[:3]} at definition time, which fails "
        f"on Python 3.9. Add 'from __future__ import annotations'."
    )
