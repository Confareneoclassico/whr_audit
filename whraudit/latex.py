"""The LaTeX sources of a build of the paper (a folder written by
scripts/50_results.py) as single files: the preamble, tables and text parts
inlined and every fact replaced by its value. Used by the track-changes
versions (scripts/51_track_changes.py) and by the self-contained sources for a
journal or a preprint server (scripts/52_sources.py)."""
import re


def braced(s, i):
    """Content of the brace group that opens at s[i], and the index after it."""
    if s[i] != "{":
        raise ValueError(f"no brace group at {i}: {s[i:i + 30]!r}")
    depth, j = 0, i
    while j < len(s):
        c = s[j]
        if c == "\\":
            j += 2
            continue
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return s[i + 1:j], j + 1
        j += 1
    raise ValueError("unbalanced braces")


def parse_facts(text):
    """{key: value} of \\factdef{key}{value} and {name: value} of
    \\newcommand{\\factName}{value}."""
    keys, macros = {}, {}
    for m in re.finditer(r"\\factdef(?=\{)", text):
        k, i = braced(text, m.end())
        keys[k], _ = braced(text, i)
    for m in re.finditer(r"\\newcommand\{\\(fact[A-Za-z]+)\}(?=\{)", text):
        macros[m.group(1)], _ = braced(text, m.end())
    return keys, macros


def expand(text, keys, macros, rounds=3):
    for _ in range(rounds):
        out, i = [], 0
        for m in re.finditer(r"\\fact(?=\{)", text):
            if m.start() < i:
                continue
            k, j = braced(text, m.end())
            if k not in keys:
                raise KeyError(f"unknown fact {k}")
            out += [text[i:m.start()], keys[k]]
            i = j
        text = "".join(out) + text[i:]
        text = re.sub(r"\\(fact[A-Za-z]+)(?![A-Za-z])",
                      lambda m: macros[m.group(1)] if m.group(1) in macros else m.group(0), text)
    return text


def flatten(build, text):
    """Inline \\input{...} (but facts) and \\textpart{name}{placeholder}. The
    line end of an inlined file goes, since that of the \\input stays: two of
    them would end the paragraph."""
    def inline(m):
        name = m.group(1)
        if name == "facts":
            return m.group(0)
        f = build / (name if name.endswith(".tex") else name + ".tex")
        return flatten(build, f.read_text()).rstrip("\n") if f.exists() else m.group(0)
    lines = []
    for line in text.split("\n"):                            # \input in a comment stays as it is
        k = next((i for i, c in enumerate(line) if c == "%" and (i == 0 or line[i - 1] != "\\")), len(line))
        lines.append(re.sub(r"\\input\{([^}]*)\}", inline, line[:k]) + line[k:])
    text = "\n".join(lines)
    out, i = [], 0
    for m in re.finditer(r"\\textpart(?=\{)", text):
        if m.start() < i:
            continue
        name, j = braced(text, m.end())
        todo, j = braced(text, j)
        f = build / "text" / f"{name}.tex"
        out += [text[i:m.start()], " " + flatten(build, f.read_text()).rstrip("\n") if f.exists() else r"\todo{" + todo + "}"]
        i = j
    return "".join(out) + text[i:]


def strip_comments(text):
    """Without its comments: a line that holds nothing else goes, and a comment
    after some text leaves its %, which joins the line to the next."""
    out = []
    for line in text.split("\n"):
        k = next((i for i, c in enumerate(line) if c == "%" and (i == 0 or line[i - 1] != "\\")), None)
        if k is None:
            out.append(line)
        elif line[:k].strip():
            out.append(line[:k] + "%")
    return "\n".join(out)


def labels(aux):
    """{label: number} of the text of an .aux file."""
    found = {}
    for m in re.finditer(r"\\newlabel(?=\{)", aux):
        key, i = braced(aux, m.end())
        found[key], _ = braced(braced(aux, i)[0], 0)
    return found


def single(build, document):
    """A document of a build as one source: every \\input inlined, every fact
    replaced by its value, no comments, and no labels read from the other
    document (single_references writes those numbers out)."""
    facts = (build / "facts.tex").read_text()
    text = strip_comments(expand(flatten(build, (build / f"{document}.tex").read_text()), *parse_facts(facts)))
    text = text.replace("\\input{facts}", "\\newif\\ifbeyond" + ("\\beyondtrue" if "\\beyondtrue" in facts else ""))
    text = re.sub(r"^\\(?:usepackage\{xr-hyper\}|externaldocument\b.*|newcommand\{\\textpart\}.*)\n", "", text, flags=re.M)
    left = sorted(set(re.findall(r"\\(?:input|fact[A-Za-z]*|textpart)\{[^}]*\}", text)))
    if left:
        raise ValueError(f"not inlined in {document}.tex: {left}")
    return text


def single_references(text, own, other):
    """Write out the numbers of the references to the other document (own and
    other: {label: number} of the two)."""
    return re.sub(r"\\ref\{([^}]*)\}", lambda m: m.group(0) if m.group(1) in own else other[m.group(1)], text)


def rename_figures(text):
    """The text with its figure files renamed Fig1, Fig2, ... in the order in
    which it first shows them, and {old path: new name}."""
    names = {}
    def new(m):
        path = m.group(2)
        names.setdefault(path, f"Fig{len(names) + 1}{path[path.rindex('.'):]}")
        return f"{m.group(1)}{names[path]}}}"
    return re.sub(r"(\\includegraphics(?:\[[^\]]*\])?\{)([^}]*)\}", new, text), names
