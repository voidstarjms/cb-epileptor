"""Add computed columns to a CSV using simple arithmetic.

    python csv_ops.py results.csv "total = r_exc + r_inh"
    python csv_ops.py results.csv "diff = r_exc - r_inh" "ratio = r_exc / r_inh" -o out.csv

Each operation is "<new_column> = <expression>". Expressions can use column
names, numbers, parentheses and + - * / // % ** (and unary minus). Operations
run in order, so later ones can use columns made by earlier ones. Column names
that aren't valid Python identifiers go in backticks, and then the whole
operation needs single quotes so the shell leaves it alone: 'x = `rate (Hz)` * 2'.

Output goes to --output, or <input>_ops.csv if not given. Use --in-place to
overwrite the input file instead.
"""
import argparse
import ast
import operator
import os
import re
import sys

import pandas as pd

BINARY_OPS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.FloorDiv: operator.floordiv,
    ast.Mod: operator.mod,
    ast.Pow: operator.pow,
}
UNARY_OPS = {
    ast.USub: operator.neg,
    ast.UAdd: operator.pos,
}


def _replace_backticks(expr: str):
    """Swap `quoted names` for placeholder identifiers so ast can parse them."""
    aliases = {}

    def sub(match):
        placeholder = f"__col{len(aliases)}__"
        aliases[placeholder] = match.group(1)
        return placeholder

    return re.sub(r"`([^`]+)`", sub, expr), aliases


def evaluate(expr: str, df: pd.DataFrame):
    """Evaluate an arithmetic expression over df's columns.

    Only arithmetic is allowed; function calls, attribute access etc. raise ValueError.
    """
    parsed_expr, aliases = _replace_backticks(expr)
    try:
        tree = ast.parse(parsed_expr, mode="eval")
    except SyntaxError as e:
        raise ValueError(f"can't parse expression {expr!r}: {e.msg}") from None

    def walk(node):
        if isinstance(node, ast.Expression):
            return walk(node.body)
        if isinstance(node, ast.BinOp) and type(node.op) in BINARY_OPS:
            return BINARY_OPS[type(node.op)](walk(node.left), walk(node.right))
        if isinstance(node, ast.UnaryOp) and type(node.op) in UNARY_OPS:
            return UNARY_OPS[type(node.op)](walk(node.operand))
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return node.value
        if isinstance(node, ast.Name):
            name = aliases.get(node.id, node.id)
            if name not in df.columns:
                raise ValueError(f"no column named {name!r} (have: {', '.join(map(str, df.columns))})")
            return df[name]
        raise ValueError(f"unsupported syntax in {expr!r}: {ast.dump(node)[:60]}")

    return walk(tree)


def parse_operation(op: str):
    """Split "new = expr" into (new, expr)."""
    if "=" not in op:
        raise ValueError(f"operation {op!r} should look like 'new_col = expression'")
    target, expr = op.split("=", 1)
    target = target.strip().strip("`")
    if not target:
        raise ValueError(f"operation {op!r} has no column name before '='")
    return target, expr.strip()


def apply_operations(df: pd.DataFrame, operations):
    """Return a copy of df with each operation's column added (or replaced)."""
    df = df.copy()
    for op in operations:
        target, expr = parse_operation(op)
        result = evaluate(expr, df)
        if target in df.columns:
            print(f"  overwriting existing column {target!r}")
        df[target] = result  # a bare number broadcasts to every row
        print(f"  {target} = {expr}")
    return df


def main(argv=None):
    parser = argparse.ArgumentParser(description="Add arithmetic columns to a CSV.")
    parser.add_argument("csv", help="input CSV file")
    parser.add_argument("operations", nargs="+",
                        help='one or more "new_col = expression" strings')
    out = parser.add_mutually_exclusive_group()
    out.add_argument("-o", "--output", help="output CSV (default: <input>_ops.csv)")
    out.add_argument("--in-place", action="store_true", help="overwrite the input CSV")
    args = parser.parse_args(argv)

    df = pd.read_csv(args.csv)
    try:
        df = apply_operations(df, args.operations)
    except ValueError as e:
        sys.exit(f"error: {e}")

    if args.in_place:
        out_path = args.csv
    else:
        root, ext = os.path.splitext(args.csv)
        out_path = args.output or f"{root}_ops{ext or '.csv'}"
    df.to_csv(out_path, index=False)
    print(f"Saved to {out_path}")


if __name__ == "__main__":
    main()
