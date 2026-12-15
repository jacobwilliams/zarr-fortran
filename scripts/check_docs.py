"""Check that the Fortran sources are documented for FORD.

Usage: python -I scripts/check_docs.py src [more directories or files]

Every procedure (subroutine or function, including interface bodies and
internal procedures) must have a `!>` comment just above it, and every dummy
argument must be declared on a line of its own that ends with a `!!`
comment. Prints what is missing and exits with status 1 if anything is.
"""
import re
import sys
from pathlib import Path

PREFIXES = r"(?:(?:pure|elemental|recursive|impure|module|non_recursive)\s+)*"
TYPE = r"(?:(?:integer|real|logical|complex|character|type|class)\s*(?:\([^)]*\))?\s+)?"
START = re.compile(rf"^\s*{PREFIXES}{TYPE}{PREFIXES}(subroutine|function)\s+(\w+)\s*(\(.*)?$", re.I)
END = re.compile(r"^\s*end\s*(subroutine|function)\b", re.I)
CONTAINS = re.compile(r"^\s*contains\b", re.I)


def logical_lines(lines, i):
    """The statement starting at line i joined over `&` continuations, the
    trailing comments of its lines, and the index after it."""
    code, comments = [], []
    while i < len(lines):
        text = lines[i]
        body, comment = split_comment(text)
        comments.append(comment)
        body = body.rstrip()
        i += 1
        if body.endswith("&"):
            code.append(body[:-1])
            continue
        code.append(body)
        break
    joined = " ".join(c.strip().lstrip("&") for c in code)
    return joined, comments, i


def split_comment(text):
    """Code and comment of one line (a `!` outside quotes starts a comment)."""
    quote = None
    for k, ch in enumerate(text):
        if quote:
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch == "!":
            return text[:k], text[k:]
    return text, ""


def dummy_names(header):
    m = re.search(r"\(([^)]*)\)", header)
    if not m:
        return []
    return [a.strip().lower() for a in m.group(1).split(",") if a.strip()]


def declared_names(decl):
    """Names declared after `::`, without dimensions or initial values."""
    rest = decl.split("::", 1)[1]
    names, depth, cur = [], 0, ""
    for ch in rest:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch == "," and depth == 0:
            names.append(cur)
            cur = ""
        else:
            cur += ch
    names.append(cur)
    out = []
    for n in names:
        n = re.split(r"[=(\[*]", n.strip(), maxsplit=1)[0].strip().lower()
        if n:
            out.append(n)
    return out


def check_file(path):
    problems = []
    lines = path.read_text().splitlines()
    i = 0
    while i < len(lines):
        stmt, _, nxt = logical_lines(lines, i)
        m = START.match(stmt)
        if not m or stmt.strip().lower().startswith("end"):
            i = nxt
            continue
        kind, name = m.group(1).lower(), m.group(2)
        where = f"{path}:{i + 1}"
        # a `!>` comment just above (blank lines not allowed in between)
        k = i - 1
        if k < 0 or not lines[k].strip().startswith("!>"):
            problems.append(f"{where}: {kind} {name} has no !> comment above it")
        args = set(dummy_names(stmt[m.start(2):]))
        result = re.search(r"\bresult\s*\(\s*(\w+)\s*\)", stmt, re.I)
        documented = set()
        j = nxt
        while j < len(lines):
            line_stmt, comments, after = logical_lines(lines, j)
            if END.match(line_stmt) or CONTAINS.match(line_stmt) or START.match(line_stmt):
                break
            if "::" in line_stmt and not line_stmt.strip().lower().startswith(("procedure", "generic", "use", "allocate")):
                decl = [n for n in declared_names(line_stmt) if n in args]
                if decl:
                    if len(decl) > 1:
                        problems.append(f"{path}:{j + 1}: {name}: declare {', '.join(decl)} on separate lines")
                    if not any(c.strip().startswith("!!") for c in comments):
                        problems.append(f"{path}:{j + 1}: {name}: argument {decl[0]} has no !! comment")
                    documented.update(decl)
            j = after
        for a in sorted(args - documented):
            if result and a == result.group(1).lower():
                continue
            problems.append(f"{where}: {name}: argument {a} is not declared with a !! comment")
        i = nxt
    return problems


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    files = []
    for arg in sys.argv[1:]:
        p = Path(arg)
        files += sorted(p.rglob("*.[fF]90")) if p.is_dir() else [p]
    problems = [msg for f in files for msg in check_file(f)]
    for msg in problems:
        print(msg)
    print(f"{len(problems)} problem(s) in {len(files)} file(s)")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
