"""Annexe de code du deck : sources épurées (sans commentaires ni docstrings), colorées, découpées en pages.

Le code lui-même n'est pas modifié : on retire seulement les commentaires et les docstrings, et on garde
le numéro de ligne d'origine de chaque ligne (pour retrouver la ligne dans le vrai fichier à l'oral).
"""
import ast
import io
import tokenize

from pygments.lexers import PythonLexer
from pygments.token import Comment, Keyword, Name, Number, Operator, String

# couleurs (palette du deck) par famille de jeton pygments
STYLE = [
    (Keyword, ("63003C", True)),
    (Name.Function, ("B51127", True)),
    (Name.Class, ("B51127", True)),
    (Name.Decorator, ("967DAB", True)),
    (Name.Builtin, ("00807E", False)),
    (String, ("1F6FB4", False)),
    (Number, ("C25E00", False)),
    (Operator, ("595959", False)),
    (Comment, ("8C8C8C", False)),
]
DEFAULT = ("262626", False)


def strip_source(path):
    """Lignes de code sans commentaires ni docstrings : liste de (numéro de ligne d'origine, texte)."""
    src = open(path, encoding="utf-8").read()
    lines = src.splitlines()
    drop = set()
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.ClassDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) \
                    and isinstance(first.value.value, str):
                drop.update(range(first.lineno, first.end_lineno + 1))
    cut = {}                                           # ligne -> colonne où commence le commentaire
    for tok in tokenize.generate_tokens(io.StringIO(src).readline):
        if tok.type == tokenize.COMMENT:
            cut[tok.start[0]] = tok.start[1]
    out = []
    for k, ln in enumerate(lines, start=1):
        if k in drop:
            continue
        if k in cut:
            ln = ln[:cut[k]].rstrip()
            if not ln:
                continue                               # ligne qui n'était qu'un commentaire
        if not ln.strip():
            if out and out[-1][1]:
                out.append((k, ""))                    # au plus une ligne vide de suite
            continue
        out.append((k, ln.rstrip()))
    while out and not out[-1][1]:
        out.pop()
    return out


def _style(ttype):
    for family, st in STYLE:
        if ttype in family:
            return st
    return DEFAULT


def highlight(lines):
    """Coloration : pour chaque ligne, liste de (texte, couleur, gras)."""
    text = "\n".join(t for _, t in lines) + "\n"
    rows, cur = [], []
    for ttype, val in PythonLexer().get_tokens(text):
        for i, part in enumerate(val.split("\n")):
            if i > 0:
                rows.append(cur)
                cur = []
            if part:
                color, bold = _style(ttype)
                cur.append((part, color, bold))
    return rows[:len(lines)]


def _blocks(lines):
    """Découpe en blocs de premier niveau (une fonction avec ses décorateurs, un groupe d'imports…)."""
    blocks, cur = [], []
    for k, t in lines:
        top = bool(t) and not t[0].isspace()
        after_decorator = bool(cur) and cur[-1][1].startswith("@")
        if top and t.startswith(("def ", "@", "class ")) and not after_decorator and cur:
            while cur and not cur[-1][1]:
                cur.pop()
            blocks.append(cur)
            cur = []
        if t or cur:
            cur.append((k, t))
    if cur:
        blocks.append(cur)
    return blocks


def _cut_index(block, max_lines):
    """Où couper un bloc trop long : dernière ligne vide ou peu indentée avant max_lines."""
    for j in range(max_lines - 1, max_lines // 2, -1):
        t = block[j][1]
        if not t or len(t) - len(t.lstrip()) <= 4:
            return j
    return max_lines


def pages(lines, max_lines):
    """Regroupe les blocs en pages d'au plus max_lines lignes (un bloc trop long est coupé)."""
    out, cur = [], []
    for b in _blocks(lines):
        while len(b) > max_lines:
            k = _cut_index(b, max_lines)
            if cur:
                out.append(cur)
                cur = []
            out.append(b[:k])
            b = b[k:]
            while b and not b[0][1]:
                b = b[1:]
        if cur and len(cur) + 1 + len(b) > max_lines:
            out.append(cur)
            cur = []
        cur = cur + ([(None, "")] if cur else []) + b
    if cur:
        out.append(cur)
    return out


def names(page):
    """Noms des fonctions définies sur une page (pour le titre)."""
    return [t.split("def ", 1)[1].split("(")[0] for _, t in page if t.lstrip().startswith("def ")]
