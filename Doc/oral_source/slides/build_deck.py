"""Construit la présentation de soutenance (Parties A, B et C) sur le template CentraleSupélec.

Usage : python build_deck.py <template.pptx> <dossier figures> <sortie.pptx>
Pré-requis (même dossier) : layers/ (extract_layers.py), img/ (thom_schema.py, corner_schema.py).

Plan, d'après les consignes de soutenance (10 min) : méthodes et usage de l'IA (≈ 2–3 min), puis
résultats A, B, C et bilan (≈ 7–8 min). Après « Merci » : annexes (diapositives de réserve pour les
questions, marquées RESERVE, puis les codes épurés de cavity/).
"""
import json
import re as _re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from pptx import Presentation
from pptx.chart.data import CategoryChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import XL_CHART_TYPE, XL_LABEL_POSITION, XL_MARKER_STYLE, XL_LEGEND_POSITION
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Emu, Inches, Pt

import anim
import code_annex
from lxml import etree

TEMPLATE, FIGS, OUT = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
HERE = Path(__file__).parent
IMG, LAYERS = HERE / "img", HERE / "layers"
IMG_C = HERE.resolve().parent.parent / "img_partie_C"  # figures de la Partie C extraites du notebook C
CAVITY = HERE.resolve().parent.parent.parent / "cavity"  # sources des solveurs, pour l'annexe de code
RESERVE = []  # diapositives déplacées en annexe (réserve pour les questions)

# --- palette du template + couleurs des figures (M1 bleu, M2 orange, comme matplotlib) -------------
RED, BORD, LILAC, TEAL, PINK = "B51127", "63003C", "967DAB", "00ACA9", "F5B5D2"
TINT, GREY, DARK, WHITE = "F3EFF6", "595959", "262626", "FFFFFF"
M1C, M2C = "1F77B4", "FF7F0E"
FONT = "Arial"


def rgb(h):
    return RGBColor.from_string(h)


SUP, SUB = {"base": 30000}, {"base": -25000}


def sup(t, **kw):
    return (t, {**SUP, **kw})


def sub(t, **kw):
    return (t, {**SUB, **kw})


# --- découpe des figures multi-panneaux --------------------------------------------------------
def crops():
    def crop(name, boxes, tag):
        im = Image.open(FIGS / f"{name}.png")
        for k, b in enumerate(boxes):
            im.crop(b).save(IMG / f"{tag}_{k}.png")
    crop("A_flow_K_P", [(40, 0, 600, 600), (680, 0, 1240, 600), (1262, 0, 1905, 600), (1905, 0, 2550, 600)], "flowA")
    crop("A_profiles_Ghia", [(0, 0, 825, 690), (828, 0, 1650, 690)], "profA")
    crop("A_poisson_convergence", [(0, 0, 825, 630)], "poisson")
    crop("A_grid_convergence", [(52, 0, 825, 630)], "gridA")
    crop("A_M1_P_lnN", [(0, 0, 825, 600)], "PlnN")
    crop("B_P_Re", [(0, 0, 975, 720), (975, 0, 1950, 720)], "PRe")
    cols = [0, 451, 896, 1342, 1787, 2233, 2700]
    crop("B_streamlines", [(cols[i], 56, cols[i + 1], 500) for i in range(6)], "strM1")
    crop("B_streamlines", [(cols[i], 502, cols[i + 1], 960) for i in range(6)], "strM2")
    pc = [0, 606, 1206, 1800, 2394, 3000]
    crop("B_profiles_Ghia", [(pc[i], 62, pc[i + 1], 1200) for i in range(5)], "profB")


# --- primitives de dessin ----------------------------------------------------------------------
def text(slide, x, y, w, h, paras, size=16, color=DARK, bold=False, align="l", anchor="t",
         italic=False, name=None, spacing=4):
    """paras : liste de paragraphes ; un paragraphe = str ou liste de (texte, {options de run})."""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        tb.name = name
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.04)
    tf.margin_top = tf.margin_bottom = Inches(0.02)
    tf.vertical_anchor = {"t": MSO_ANCHOR.TOP, "m": MSO_ANCHOR.MIDDLE, "b": MSO_ANCHOR.BOTTOM}[anchor]
    _fill_tf(tf, paras, size, color, bold, align, italic, spacing)
    return tb


NBSP = " "


def nb(t):
    """Typographie française : espaces insécables pour qu'aucun petit élément (« : », « ; », « » »,
    « = 128 », « 10 000 »…) ne parte seul en début de ligne."""
    for c in ":;!?»":
        t = t.replace(" " + c, NBSP + c)
    t = t.replace("« ", "«" + NBSP)
    for op in ("=", "≈", "≤", "≥", "<", ">", "∝", "~", "÷", "×", "→", "≳"):
        t = t.replace(" " + op + " ", NBSP + op + NBSP)
    t = _re.sub(r"(\d) (\d{3})\b", r"\1" + NBSP + r"\2", t)
    return t


def _fill_tf(tf, paras, size, color, bold, align, italic=False, spacing=4, remap=None):
    """remap : couleur qui remplace le blanc (texte prévu sur fond plein, posé ici sur fond blanc)."""
    if isinstance(paras, str):
        paras = [paras]
    for i, p in enumerate(paras):
        para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        para.alignment = {"l": PP_ALIGN.LEFT, "c": PP_ALIGN.CENTER, "r": PP_ALIGN.RIGHT}[align]
        para.space_after = Pt(spacing)
        runs = [(p, {})] if isinstance(p, str) else p
        for t, o in runs:
            r = para.add_run()
            r.text = nb(t)
            f = r.font
            f.name = FONT
            f.size = Pt(o.get("size", size))
            f.bold = o.get("bold", bold)
            f.italic = o.get("italic", italic)
            c = o.get("color", color)
            f.color.rgb = rgb(remap if (remap and c == WHITE) else c)
            if "base" in o:
                f._rPr.set("baseline", str(o["base"]))


# --- style « éditorial » : pas de bulles. Filets fins et typographie à la place des fonds arrondis ----
HAIR = "CFC6D8"          # filet de séparation
ACCENTS = {BORD, RED, TEAL}


def _rule(shapes, x1, y, x2, color, w):
    c = shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y), Inches(x2), Inches(y))
    c.line.color.rgb = rgb(color)
    c.line.width = Pt(w)
    return c


def _group_text(g, x, y, w, h, paras, size, color, bold, align, anchor, margin, remap=None):
    tb = g.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(margin)
    tf.margin_top = tf.margin_bottom = Inches(0.04)
    tf.vertical_anchor = {"t": MSO_ANCHOR.TOP, "m": MSO_ANCHOR.MIDDLE, "b": MSO_ANCHOR.BOTTOM}[anchor]
    _fill_tf(tf, paras, size, color, bold, align, remap=remap)


def panel(slide, x, y, w, h, top=HAIR, paras=None, size=14, color=DARK, bold=False, align="l", anchor="m",
          margin=0.1):
    """Encadré ouvert : un filet en haut (couleur d'accent si donnée), un filet fin en bas, pas de fond.
    Renvoie un groupe, animé d'un bloc."""
    g = slide.shapes.add_group_shape()
    _rule(g.shapes, x, y, x + w, top, 0.75 if top == HAIR else 1.75)
    _rule(g.shapes, x, y + h, x + w, HAIR, 0.75)
    if paras:
        _group_text(g, x, y + 0.04, w, h - 0.08, paras, size, color, bold, align, anchor, margin)
    return g


def takeaway(slide, x, y, w, h, accent, paras, size=16, bold=False, align="c", anchor="m"):
    """Message à retenir : texte de la couleur d'accent sous un filet de la même couleur (au lieu d'un
    bandeau plein). Le blanc prévu pour un fond plein devient la couleur d'accent."""
    g = slide.shapes.add_group_shape()
    _rule(g.shapes, x, y, x + w, accent, 2)
    _group_text(g, x, y + 0.05, w, h - 0.05, paras, size, accent, bold, align, anchor, 0.05, remap=accent)
    return g


def box(slide, x, y, w, h, fill=TINT, line=None, lw=1.5, shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        radius=0.12, paras=None, size=14, color=DARK, bold=False, align="c", anchor="m", name=None,
        dash=False, margin=0.1):
    """Forme générique. Les anciens encadrés arrondis sont redirigés vers le style éditorial :
    fond teinté ou blanc cerclé ⇒ panel() ; fond d'accent plein avec texte ⇒ takeaway()."""
    if shape == MSO_SHAPE.ROUNDED_RECTANGLE and radius > 0.05:
        if fill == TINT or (fill == WHITE and line):
            return panel(slide, x, y, w, h, top=line or HAIR, paras=paras, size=size, color=color, bold=bold,
                         align=align, anchor=anchor, margin=margin)
        if fill in ACCENTS and paras:
            return takeaway(slide, x, y, w, h, fill, paras, size=size, bold=True, align=align, anchor=anchor)
    sh = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        sh.name = name
    if shape == MSO_SHAPE.ROUNDED_RECTANGLE:
        sh.adjustments[0] = radius
    if fill:
        sh.fill.solid()
        sh.fill.fore_color.rgb = rgb(fill)
    else:
        sh.fill.background()
    if line:
        sh.line.color.rgb = rgb(line)
        sh.line.width = Pt(lw)
        if dash:
            sh.line.dash_style = 4  # tiret
    else:
        sh.line.fill.background()
    sh.shadow.inherit = False
    tf = sh.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(margin)
    tf.margin_top = tf.margin_bottom = Inches(0.04)
    tf.vertical_anchor = {"t": MSO_ANCHOR.TOP, "m": MSO_ANCHOR.MIDDLE, "b": MSO_ANCHOR.BOTTOM}[anchor]
    if paras:
        _fill_tf(tf, paras, size, color, bold, align)
    return sh


def badge(slide, x, y, d, label, fill=RED, color=WHITE, size=16):
    """Pastille ronde : le motif visuel du deck (écho aux cercles du logo)."""
    return box(slide, x, y, d, d, fill=fill, shape=MSO_SHAPE.OVAL, paras=[label], size=size,
               color=color, bold=True, margin=0)


def pic(slide, path, x, y, w=None, h=None, name=None):
    p = slide.shapes.add_picture(str(path), Inches(x), Inches(y),
                                 Inches(w) if w else None, Inches(h) if h else None)
    if name:
        p.name = name
    return p


def arrow(slide, x, y, w, h, color=LILAC):
    sh = slide.shapes.add_shape(MSO_SHAPE.CHEVRON, Inches(x), Inches(y), Inches(w), Inches(h))
    sh.fill.solid()
    sh.fill.fore_color.rgb = rgb(color)
    sh.line.fill.background()
    sh.shadow.inherit = False
    return sh


def line(slide, x1, y1, x2, y2, color=BORD, w=2):
    c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2), Inches(y2))
    c.line.color.rgb = rgb(color)
    c.line.width = Pt(w)
    return c


def card(slide, x, y, w, h, head, body, badge_label=None, badge_fill=RED, head_color=BORD,
         fill=None, size=14, head_size=16):
    """Entrée : filet fin au-dessus, pastille optionnelle, titre gras, corps ; pas de fond.
    Renvoie les formes à animer."""
    shapes = [_rule(slide.shapes, x, y, x + w, HAIR, 1)]
    tx = x
    if badge_label:
        shapes.append(badge(slide, x, y + 0.2, 0.46, badge_label, fill=badge_fill, size=12))
        tx = x + 0.62
    paras = [[(head, {"bold": True, "color": head_color, "size": head_size})]]
    paras += [p for p in ([body] if isinstance(body, str) else body)]
    shapes.append(text(slide, tx, y + 0.14, x + w - tx, h - 0.16, paras, size=size, color=DARK))
    return shapes


# --- équations en écriture scientifique (mathtext de matplotlib, police Computer Modern) -------------
plt.rcParams["mathtext.fontset"] = "cm"
EQ_DPI, EMU_IN = 300, 914400
_EQ = [0]


def eq(slide, tex, x, y, size=18, color=BORD, w=None, align="l"):
    """Insère l'équation LaTeX `tex` à sa taille naturelle (size en points) ; w + align la placent
    dans une largeur donnée (l, c, r)."""
    _EQ[0] += 1
    path = IMG / f"eq_{_EQ[0]:03d}.png"
    fig = plt.figure(figsize=(0.1, 0.1))
    tex = tex.replace(r"\frac", r"\dfrac")          # fractions en style « display » (pleine taille)
    fig.text(0, 0, f"${tex}$", fontsize=size, color="#" + color)
    fig.savefig(path, dpi=EQ_DPI, transparent=True, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    with Image.open(path) as im:
        wi, hi = im.width / EQ_DPI, im.height / EQ_DPI
    if w is not None:
        x += {"l": 0, "c": (w - wi) / 2, "r": w - wi}[align]
    return pic(slide, path, x, y, w=wi, h=hi)


def tall(shape):
    return shape.height / EMU_IN


def stack(slide, x, y, w, items, gap=0.07):
    """Empile verticalement des lignes courtes : ("t", paras, taille[, couleur]) pour du texte (une ligne
    par paragraphe), ("e", tex, taille[, couleur[, retrait]]) pour une équation. Renvoie (formes, y final)."""
    shapes = []
    for it in items:
        if it[0] == "t":
            paras, size = it[1], it[2]
            n = len(paras) if isinstance(paras, list) else 1
            hh = n * size * 1.3 / 72 + 0.05
            shapes.append(text(slide, x, y, w, hh, paras, size=size, color=it[3] if len(it) > 3 else DARK,
                               spacing=0))
            y += hh + gap
        else:
            p = eq(slide, it[1], x + (it[4] if len(it) > 4 else 0), y, size=it[2],
                   color=it[3] if len(it) > 3 else BORD)
            shapes.append(p)
            y += tall(p) + gap
    return shapes, y


def card_eq(slide, x, y, w, head, items, badge_label=None, badge_fill=RED, head_size=16, head_color=BORD):
    """Entrée comme card(), mais le corps est une pile (stack) mêlant texte court et équations."""
    shapes = [_rule(slide.shapes, x, y, x + w, HAIR, 1)]
    tx = x
    if badge_label:
        shapes.append(badge(slide, x, y + 0.2, 0.46, badge_label, fill=badge_fill, size=12))
        tx = x + 0.62
    shapes.append(text(slide, tx, y + 0.12, x + w - tx, head_size * 1.3 / 72 + 0.06,
                       [[(head, {"bold": True, "color": head_color, "size": head_size})]]))
    st, _ = stack(slide, tx + 0.04, y + 0.2 + head_size * 1.3 / 72, x + w - tx, items)
    return shapes + st


def ids(*shapes):
    return [s.shape_id for s in shapes]


def notes(slide, txt):
    slide.notes_slide.notes_text_frame.text = txt


def chart_style(chart, title):
    chart.has_title = True
    tf = chart.chart_title.text_frame
    tf.text = ""
    _fill_tf(tf, [title] if isinstance(title, str) else [title], 14, BORD, True, "c", spacing=0)
    chart.font.name = FONT
    chart.font.size = Pt(12)
    chart.font.color.rgb = rgb(GREY)


def quiet_axes(chart, fmt=None, gridlines=True):
    va = chart.value_axis
    va.has_major_gridlines = gridlines
    if gridlines:
        va.major_gridlines.format.line.color.rgb = rgb("D9D9D9")
        va.major_gridlines.format.line.width = Pt(0.75)
    va.format.line.fill.background()
    va.tick_labels.font.size = Pt(12)
    if fmt:
        va.tick_labels.number_format = fmt
        va.tick_labels.number_format_is_linked = False
    ca = chart.category_axis
    ca.format.line.color.rgb = rgb("A6A6A6")
    ca.tick_labels.font.size = Pt(12)
    ca.has_major_gridlines = False


# --- construction ------------------------------------------------------------------------------
crops()
prs = Presentation(TEMPLATE)
# on vide le template (6 diapositives d'exemple)
sldIdLst = prs.slides._sldIdLst
for sldId in list(sldIdLst):
    prs.part.drop_rel(sldId.rId)
    sldIdLst.remove(sldId)
L = {l.name: l for l in prs.slide_layouts}
LAY_TITLE, LAY_SECTION, LAY_CONTENT = L["Diapositive de titre 2"], L["Titre de section"], L["Titre seul"]
meta = json.load(open(LAYERS / "meta.json"))
# image des anneaux telle que placée dans la disposition « Diapositive de titre 2 »
K = 5007429 / (meta["W"] * (1 - 0.28279))  # EMU par pixel de l'image source
OX, OY = 7184571, 67081


def content_slide(title):
    s = prs.slides.add_slide(LAY_CONTENT)
    tf = s.shapes.title.text_frame
    tf.text = ""
    runs = [(title, {})] if isinstance(title, str) else title
    para = tf.paragraphs[0]
    for t, o in runs:
        r = para.add_run()
        r.text = t
        r.font.name = FONT
        r.font.bold = True
        if "base" in o:
            r.font._rPr.set("baseline", str(o["base"]))
    return s


def ring_slide(title, subtitle, note):
    """Diapositive rouge du template, anneaux reconstitués en calques qui tournent à l'arrivée."""
    s = prs.slides.add_slide(LAY_TITLE)
    s._element.set("showMasterSp", "0")  # masque l'image fixe de la disposition
    bg = box(s, 0, 0, 13.333, 7.5, fill=RED, shape=MSO_SHAPE.RECTANGLE, name="Fond rouge")
    layer = {}
    for name in ("dark", "pink", "teal", "disk", "lilacA", "lilacB", "embA", "embB"):
        m = meta["layers"][name]
        size = Emu(int(m["size"] * K))
        p = s.shapes.add_picture(str(LAYERS / f"{name}.png"), Emu(int(OX + m["x0"] * K)),
                                 Emu(int(OY + m["y0"] * K)), size, size)
        p.name = f"Anneau {name}"
        layer[name] = p
    # placeholders du titre au premier plan
    tree = s.shapes._spTree
    for ph in list(s.placeholders):
        tree.remove(ph._element)
        tree.append(ph._element)
    tree.remove(bg._element)
    tree.insert(2, bg._element)
    t = s.shapes.title
    t.text_frame.text = ""
    _fill_tf(t.text_frame, title, 48, WHITE, True, "l")
    sub = [ph for ph in s.placeholders if ph.placeholder_format.idx == 1][0]
    sub.text_frame.text = ""
    _fill_tf(sub.text_frame, subtitle, 20, WHITE, False, "l", spacing=6)
    g = [
        (layer["dark"].shape_id, "spin_in", 0, 1700, {"angle": -150, "bld": "pic"}),
        (layer["lilacA"].shape_id, "spin_in", 150, 1600, {"angle": 200, "bld": "pic"}),
        (layer["lilacB"].shape_id, "spin_in", 300, 1700, {"angle": -260, "bld": "pic"}),
        (layer["teal"].shape_id, "spin_in", 250, 1900, {"angle": 130, "bld": "pic"}),
        (layer["pink"].shape_id, "spin_in", 400, 1800, {"angle": -170, "bld": "pic"}),
        (layer["disk"].shape_id, "zoom", 600, 800, {"bld": "pic"}),
        (layer["embA"].shape_id, "spin_in", 1250, 1100, {"angle": -360, "bld": "pic"}),
        (layer["embB"].shape_id, "spin_in", 1250, 1100, {"angle": 360, "bld": "pic"}),
        (t.shape_id, "fly_l", 1500, 800),
        (sub.shape_id, "rise", 2100, 700),
    ]
    anim.apply(s, [{"trigger": "auto", "items": g}], transition="fade")
    notes(s, note)
    return s


def section_slide(title, subtitle, steps, note):
    s = prs.slides.add_slide(LAY_SECTION)
    s.shapes.title.text = ""
    _fill_tf(s.shapes.title.text_frame, title, 54, RED, True, "l")
    body = [ph for ph in s.placeholders if ph.placeholder_format.idx == 1][0]
    body.text_frame.text = ""
    _fill_tf(body.text_frame, subtitle, 22, BORD, False, "l")
    items = [(s.shapes.title.shape_id, "fly_l", 0, 700), (body.shape_id, "rise", 500, 600)]
    n = len(steps)
    w = 11.6 / max(n, 1)
    if not subtitle:          # intercalaire réduit au titre : pas de zone de sous-titre
        body._element.getparent().remove(body._element)
        items = items[:1]
    for i, st in enumerate(steps):
        x = 0.9 + i * w
        b = badge(s, x, 4.95, 0.62, str(i + 1), fill=[RED, LILAC, BORD, TEAL, PINK][i % 5])
        t = text(s, x + 0.75, 4.92, w - 0.85, 0.75, st, size=15, color=DARK, anchor="m")
        items += [(b.shape_id, "zoom", 900 + 200 * i, 450), (t.shape_id, "fade", 1000 + 200 * i, 450)]
    anim.apply(s, [{"trigger": "auto", "items": items}], transition="push_u")
    notes(s, note)
    return s


# =============================================================================================
# 1. Titre
ring_slide(["Cavité entraînée", "à haut Reynolds"],
           ["Projet 4 de CFD · Parties A, B et C",
            [("Projection (M1) et ψ–ω (M2), de Re = 100 à 10 000", {"size": 16})]],
           "Exposé de 10 minutes : méthodes et usage de l'IA (≈ 2–3 min), puis résultats A, B, C et bilan (≈ 7–8 min). "
           "Deux solveurs du cours, M1 (projection) et M2 (fonction de courant–vorticité). "
           "À Re = 100 ils convergent vers la même solution, celle de Ghia, ce qui valide les deux. "
           "Jusqu'à Re = 5000, ils décrivent l'évolution de l'écoulement et donnent la loi P ∝ Re^-1/2 ; "
           "M2 se dégrade plus vite que M1 quand Re augmente, et on sait expliquer pourquoi. À Re = 10 000 (Partie C), "
           "M1 atteint un cycle limite, M2 reste stationnaire : on discute si cette instationnarité est physique.")

# =============================================================================================
# 2. Méthodes : base commune (fond : presentation_probleme_methodes, diapositives 6 et 11)
s = content_slide("Méthodes · Une base commune aux deux solveurs")
GX, GY, SP, ND = 0.75, 1.75, 0.42, 0.15          # grille N = 8 : origine (haut gauche), pas, diamètre
frame = box(s, GX, GY, 8 * SP, 8 * SP, fill=WHITE, line=BORD, lw=2.5, shape=MSO_SHAPE.RECTANGLE)
lid_bar = box(s, GX, GY - 0.05, 8 * SP, 0.1, fill=RED, shape=MSO_SHAPE.RECTANGLE)
lid_lbl = text(s, GX, GY - 0.45, 8 * SP, 0.35, "couvercle", size=13, color=RED, bold=True, align="c")
nodes = []
for i in range(9):
    for j in range(9):
        col = RED if (j == 8 and 0 < i < 8) else (BORD if i in (0, 8) or j in (0, 8) else LILAC)
        nodes.append(box(s, GX + i * SP - ND / 2, GY + (8 - j) * SP - ND / 2, ND, ND, fill=col, shape=MSO_SHAPE.OVAL))
h_lbl = text(s, GX, GY + 8 * SP + 0.08, SP, 0.3, "h", size=13, color=BORD, bold=True, align="c")
gcap = text(s, 0.5, GY + 8 * SP + 0.45, 4.0, 1.4,
            ["(N+1)² nœuds, h = 1/N", "u, v, p (ou ψ, ω) aux mêmes nœuds",
             "nœuds de bord sur les parois : conditions aux limites imposées directement"],
            size=12, color=GREY, spacing=3)
bricks = [("t", LILAC, "Temps : Euler explicite",
           [("e", r"f^{\,n+1} = f^{\,n} + \Delta t\; F(f^{\,n})", 17), ("t", "le plus simple ; il borne Δt", 12)]),
          ("Δ", BORD, "Diffusion : 5 points, ordre 2",
           [("e", r"\Delta_h f_P = \frac{f_E + f_W + f_N + f_S - 4\, f_P}{h^2}", 17),
            ("t", "E, W, N, S : les 4 voisins du nœud P", 12)]),
          ("∇", TEAL, "Advection : deux options",
           [("t", [[("centré ordre 2", {"bold": True, "color": BORD}), ("  ou  ", {}),
                    ("upwind ordre 1", {"bold": True, "color": BORD})]], 14),
            ("t", "le choix « sage ou malheureux »", 12)]),
          ("CG", RED, "Poisson : gradient conjugué",
           [("t", "sans matrice : seul le produit A·d est codé", 12),
            ("e", r"A = -\Delta_h \quad \mathrm{sym\acute{e}trique\ d\acute{e}finie\ positive}", 14),
            ("t", "départ = solution du pas précédent", 12)]),
          ("P", LILAC, "∂u/∂y au couvercle (pour P)",
           [("e", r"\left.\frac{\partial u}{\partial y}\right|_N \approx \frac{3\,u_N - 4\,u_{N-1} + u_{N-2}}{2h}", 15),
            ("t", "décentré d'ordre 2", 12)]),
          ("R", BORD, "Arrêt : résidu stationnaire",
           [("e", r"\left\Vert \frac{f^{\,n+1} - f^{\,n}}{\Delta t} \right\Vert < 10^{-3}\; \Vert R(30) \Vert", 15),
            ("t", "seuil calibré au cas le plus dur (Re = 5000)", 12)])]
brick_sh = [card_eq(s, 4.6 + (k % 2) * 4.15, 1.3 + (k // 2) * 1.72, 4.0, h_, it, badge_label=bl, badge_fill=bf,
                    head_size=14) for k, (bl, bf, h_, it) in enumerate(bricks)]
anim.apply(s, [
    {"trigger": "auto", "items": [(frame.shape_id, "fade", 0, 500), (lid_bar.shape_id, "wipe_l", 200, 500),
                                  (lid_lbl.shape_id, "fade", 400, 400)] +
        [(n.shape_id, "fade", 500, 500) for n in nodes] + [(h_lbl.shape_id, "fade", 800, 400),
                                                          (gcap.shape_id, "fade", 900, 500)]},
    {"trigger": "click", "items": [(x, "rise", 180 * k + 60 * j, 450) for k, cd_ in enumerate(brick_sh)
                                   for j, x in enumerate(ids(*cd_))]},
])
notes(s, "M1 et M2 partagent la même grille et les mêmes briques, toutes tirées du poly. Grille colocalisée comme aux "
         "workshops : les nœuds de bord sont sur les parois, les conditions aux limites s'y imposent directement. "
         "Euler explicite (§3.1), laplacien 5 points d'ordre 2 (§2.3), advection centrée ou upwind (§2.2, §5.6.2 : le "
         "choix « sage ou malheureux »). Le Poisson, pour p (M1) ou ψ (M2), est résolu par gradient conjugué sans "
         "matrice (§4.7.3, workshop 11.3) : on ne code que le produit A·d, A = −Δ_h symétrique définie positive ; départ "
         "à chaud depuis la solution du pas précédent, tolérance 1e-8 ; noyaux compilés avec Numba. P demande ∂u/∂y au "
         "couvercle : décentré d'ordre 2 (workshop 11.2). On arrête quand le résidu stationnaire est divisé par mille "
         "depuis t = 30. Comme tout est commun, les écarts entre M1 et M2 viennent de la méthode elle-même.")

# =============================================================================================
# 3. M1 et M2 côte à côte : version courte pour l'exposé (le détail de chaque méthode est en annexe)
s = content_slide("M1 et M2 · Deux façons de traiter la pression")


def method_col(x, w, lab, colr, head, sub_, rows):
    """Colonne d'une méthode : pastille + titre, puis une ligne par étape (pastille, nom, équation centrée)."""
    hd = [badge(s, x, 1.3, 0.55, lab, fill=colr, size=14),
          text(s, x + 0.7, 1.25, w - 0.7, 0.4, [[(head, {"bold": True, "color": BORD, "size": 17})]]),
          text(s, x + 0.7, 1.62, w - 0.7, 0.35, sub_, size=13, color=GREY)]
    rws = []
    for k, (lb, tex, sz, col) in enumerate(rows):
        y, rh = 2.2 + k * 0.85, 0.85
        r_ = _rule(s.shapes, x, y, x + w, HAIR, 1)
        bd = badge(s, x + 0.05, y + rh / 2 - 0.2, 0.4, str(k + 1), fill=colr, size=12)
        lt = text(s, x + 0.6, y + 0.05, 1.45, rh - 0.1, lb, size=14, color=BORD, bold=True, anchor="m")
        e_ = eq(s, tex, x + 2.05, y, size=sz, color=col)
        e_.top = Inches(y + rh / 2) - e_.height // 2
        rws.append((r_, bd, lt, e_))
    return hd, rws


m1_hd, m1_rows = method_col(0.45, 5.95, "M1", M1C, "Projection : prédire, puis corriger",
                            "calcule p pour rendre u à divergence nulle", [
    ("Prédiction", r"u^* = u^n + \Delta t\; F(u^n)", 17, BORD),
    ("Poisson", r"\Delta p = \frac{\nabla \cdot u^*}{\Delta t}", 16, BORD),
    ("Correction", r"u^{n+1} = u^* - \Delta t\, \nabla p", 17, BORD),
    ("Paroi", r"\frac{\partial p}{\partial n} = 0 \quad \Rightarrow \quad p_{-1} = p_{1}", 15, BORD)])
m2_hd, m2_rows = method_col(6.85, 5.95, "M2", M2C, "ψ–ω : faire disparaître la pression",
                            "rotationnel de Navier–Stokes : transport de ω", [
    ("Transport", r"\omega^{n+1} = \omega^n + \Delta t\, [ -u \cdot \nabla \omega^n + \nu\, \Delta \omega^n ]", 13, BORD),
    ("Poisson", r"\Delta \psi = -\omega^{n+1}, \quad \psi = 0 \ \ \mathrm{aux\ parois}", 15, BORD),
    ("Vitesses", r"u = \frac{\partial \psi}{\partial y}, \quad v = -\frac{\partial \psi}{\partial x}", 15, BORD),
    ("Paroi (Thom)", r"\omega_N = -\frac{2\, \psi_{N-1}}{h^2} - \frac{2\, U_t}{h}", 15, RED)])
why1 = box(s, 0.45, 5.75, 5.95, 0.7, fill=BORD, anchor="m",
           paras=[[("Pourquoi M1 : ", {"bold": True}), ("générale (3D) ; délicate aux parois pour p", {})]],
           size=14, color=WHITE)
why2 = box(s, 6.85, 5.75, 5.95, 0.7, fill=BORD, anchor="m",
           paras=[[("Pourquoi M2 : ", {"bold": True}), ("∇·u = 0 exact, sans pression ; limitée au 2D", {})]],
           size=14, color=WHITE)
anim.apply(s, [
    {"trigger": "auto", "items": [(x.shape_id, "fade", 0, 400) for x in m1_hd] +
        [(x, "rise", 300 + 200 * k + 60 * j, 450) for k, rw in enumerate(m1_rows) for j, x in enumerate(ids(*rw))]},
    {"trigger": "click", "items": [(x.shape_id, "fade", 0, 400) for x in m2_hd] +
        [(x, "rise", 300 + 200 * k + 60 * j, 450) for k, rw in enumerate(m2_rows) for j, x in enumerate(ids(*rw))]},
    {"trigger": "click", "items": [(why1.shape_id, "fade", 0, 500), (why2.shape_id, "fade", 200, 500)]},
])
notes(s, "Deux méthodes du cours, qui diffèrent par le traitement de la pression. M1, projection (§7.3.2, workshop 15) : "
         "on avance la vitesse sans la pression, puis on résout un Poisson pour p qui rend la vitesse corrigée à "
         "divergence nulle ; à la paroi, ∂p/∂n = 0 écrit à l'ordre 2 par des nœuds fantômes miroirs. M2, fonction de "
         "courant–vorticité (§7.3.4) : en prenant le rotationnel de Navier–Stokes, la pression disparaît ; on transporte "
         "ω, on résout Δψ = −ω, et u, v dérivent de ψ, donc ∇·u = 0 par construction. On ne connaît pas ω à la paroi : "
         "on le reconstruit par un Taylor de ψ, la formule de Thom, d'ordre 1 localement ; c'est elle qui fera décrocher "
         "M2 à haut Re. Deux constructions très différentes : une validation croisée solide. Détails en annexe.")

# =============================================================================================
# 3 bis. M1 projection en détail (annexe)
s = content_slide("M1 · Projection : prédire, puis corriger")
RESERVE.append(s)
m1_steps = [("1", "Prédiction", r"u^* = u^n + \Delta t\; F(u^n)", 20,
             "F(u) = −(u·∇)u + νΔu : sans la pression"),
            ("2", "Poisson pour p", r"\Delta p = \frac{\nabla \cdot u^*}{\Delta t}", 20, "impose ∇·uⁿ⁺¹ = 0"),
            ("3", "Correction", r"u^{n+1} = u^* - \Delta t\, \nabla p", 20, "retire à u* sa partie divergente")]
m1_sh = [card_eq(s, 0.45 + k * 4.18, 1.3, 3.98, h_, [("e", tex, sz), ("t", ex, 13, GREY)], badge_label=bl,
                 badge_fill=M1C) for k, (bl, h_, tex, sz, ex) in enumerate(m1_steps)]
cl_rule = _rule(s.shapes, 0.45, 3.5, 8.4, HAIR, 1)
cl_bd = badge(s, 0.45, 3.7, 0.46, "CL", fill=BORD, size=12)
cl_hd = text(s, 1.07, 3.62, 7.3, 0.4, [[("Conditions aux limites", {"bold": True, "color": BORD, "size": 16})]])
cl_rows = [("Vitesse", r"u = U_t(t),\ v = 0 \ \ \mathrm{(couvercle)} \qquad u = v = 0 \ \ \mathrm{(parois\ fixes)}",
            "coins du couvercle : u = 0"),
           ("Pression", r"\frac{\partial p}{\partial n} = 0 \quad \Rightarrow \quad p_{-1} = p_{1}",
            "nœuds fantômes miroirs : ordre 2 ; lignes pondérées (trapèzes) : matrice symétrique"),
           ("Unicité", r"\int_{\Omega} \frac{\nabla \cdot u^*}{\Delta t}\; dS = 0 \qquad \bar{p} = 0",
            "compatibilité imposée, puis moyenne nulle à chaque itération")]
cl_sh = []
for k, (lab, tex, note) in enumerate(cl_rows):
    y = 4.1 + k * 0.8
    lb = text(s, 1.07, y + 0.05, 1.3, 0.4, lab, size=14, color=BORD, bold=True)
    e_ = eq(s, tex, 2.4, y, size=15)
    nt = text(s, 2.4, y + tall(e_), 6.0, 0.3, note, size=11, color=GREY)
    cl_sh.append((lb, e_, nt))
trap = card(s, 8.85, 3.5, 3.95, 1.75, "Piège rencontré",
            [[("« bord = voisin » p", {}), sub("0"), (" = p", {}), sub("1"), (" : ordre 1", {})],
             [("fantômes : ordre 2, erreur ÷ 200", {"bold": True, "color": RED})]],
            badge_label="!", badge_fill=RED, size=13, head_size=15)
why1 = box(s, 8.85, 5.45, 3.95, 1.0, fill=BORD, anchor="m",
           paras=[[("Pourquoi M1 : ", {"bold": True}), ("générale, valable en 3D ; délicate aux parois pour p", {})]], size=14, color=WHITE)
anim.apply(s, [
    {"trigger": "auto", "items": [(x, "rise", 250 * k + 60 * j, 500) for k, cd_ in enumerate(m1_sh)
                                  for j, x in enumerate(ids(*cd_))]},
    {"trigger": "click", "items": [(x.shape_id, "fade", 0, 400) for x in (cl_rule, cl_bd, cl_hd)] +
        [(x.shape_id, "rise", 250 + 200 * k, 450) for k, row in enumerate(cl_sh) for x in row]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*trap))] +
        [(why1.shape_id, "fade", 500, 500)]},
])
notes(s, "Projection (§7.3.2, workshop 15). On avance d'abord la vitesse sans la pression (advection + diffusion, Euler "
         "explicite) : u* ne respecte pas l'incompressibilité. On cherche p pour que la vitesse corrigée soit à "
         "divergence nulle : en prenant la divergence de la correction, on obtient un Poisson pour p. Puis on corrige "
         "avec un gradient centré. Pression : Neumann homogène, écrite à l'ordre 2 par des nœuds fantômes miroirs ; "
         "pour garder une matrice symétrique, exigée par le gradient conjugué, on pondère les lignes de paroi par les "
         "poids des trapèzes. Avec Neumann partout, p n'est défini qu'à une constante près : on retire la moyenne du "
         "second membre (condition de compatibilité) et on impose une moyenne nulle à chaque itération, comme dans les "
         "slides du prof. La première version, bord = voisin, n'était que d'ordre 1 ; on l'a vu en comparant M1 et M2.")

# =============================================================================================
# 4. M2 ψ–ω et formule de Thom (fond : presentation_probleme_methodes, diapositives 8 et 9)
s = content_slide("M2 · ψ–ω : faire disparaître la pression")
RESERVE.append(s)
chg = card_eq(s, 0.45, 1.3, 6.15, "Changement d'inconnues",
              [("e", r"u = \frac{\partial \psi}{\partial y}, \quad v = -\frac{\partial \psi}{\partial x}"
                     r" \quad \Rightarrow \quad \nabla \cdot u = 0", 17),
               ("e", r"\omega = \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y} = -\Delta \psi", 17),
               ("e", r"\frac{\partial \omega}{\partial t} + u \cdot \nabla \omega = \nu\, \Delta \omega", 17),
               ("t", "rotationnel de Navier–Stokes : la pression disparaît", 12, GREY)],
              badge_label="ψ", badge_fill=M2C)
m2_steps = [("Transport", ("e", r"\omega^{n+1} = \omega^n + \Delta t\, \left[ -u \cdot \nabla \omega^n + \nu\, \Delta \omega^n \right]", 14)),
            ("Poisson", ("e", r"\Delta \psi = -\omega^{n+1}, \qquad \psi = 0 \ \ \mathrm{aux\ parois}", 14)),
            ("Vitesses", ("t", "différences centrées de ψ", 14)),
            ("ω de paroi", ("t", "formule de Thom  →", 14))]
m2_sh = []
for k, (lab, item) in enumerate(m2_steps):
    y = 4.25 + k * 0.56
    bd = badge(s, 0.55, y + 0.02, 0.4, str(k + 1), fill=M2C, size=12)
    lb = text(s, 1.1, y + 0.04, 1.45, 0.4, lab, size=14, color=BORD, bold=True)
    if item[0] == "e":
        body = eq(s, item[1], 2.55, y, size=item[2])
    else:
        body = text(s, 2.55, y + 0.04, 4.0, 0.4, item[1], size=item[2])
    m2_sh.append((bd, lb, body))
th_rule = _rule(s.shapes, 6.95, 1.3, 12.8, HAIR, 1)
th_bd = badge(s, 6.95, 1.5, 0.46, "ω", fill=RED, size=12)
th_hd = text(s, 7.57, 1.42, 5.2, 0.4, [[("Vorticité de paroi : formule de Thom", {"bold": True, "color": BORD, "size": 16})]])
th_items, _ = stack(s, 7.6, 1.95, 5.2, [
    ("t", "Taylor de ψ depuis le couvercle (j = N) :", 13, GREY),
    ("e", r"\psi_{N-1} = \psi_N - h \left.\frac{\partial \psi}{\partial y}\right|_N"
          r" + \frac{h^2}{2} \left.\frac{\partial^2 \psi}{\partial y^2}\right|_N + O(h^3)", 15),
    ("t", "avec", 13, GREY),
    ("e", r"\psi_N = 0, \quad \left.\frac{\partial \psi}{\partial y}\right|_N = U_t,"
          r" \quad \left.\frac{\partial^2 \psi}{\partial y^2}\right|_N = -\omega_N", 14, DARK),
    ("e", r"\omega_N = -\frac{2\, \psi_{N-1}}{h^2} - \frac{2\, U_t}{h}", 22, RED, 0.3),
    ("e", r"\mathrm{parois\ fixes} : \ \ \omega_w = -\frac{2\, \psi_1}{h^2}", 15, DARK),
], gap=0.06)
th_sh = [th_rule, th_bd, th_hd] + th_items
why2 = box(s, 6.95, 5.6, 5.85, 0.85, fill=BORD, anchor="m",
           paras=[[("Pourquoi M2 : ", {"bold": True}), ("sans pression, ∇·u = 0 exact ; limitée au 2D", {})]],
           size=14, color=WHITE)
anim.apply(s, [
    {"trigger": "auto", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*chg))]},
    {"trigger": "click", "items": [(x, "zoom" if j == 0 else "fade", 200 * k + 80 * j, 400)
                                   for k, pr in enumerate(m2_sh) for j, x in enumerate(ids(*pr))]},
    {"trigger": "click", "items": [(x, "rise", 90 * j, 500) for j, x in enumerate(ids(*th_sh))]},
    {"trigger": "click", "items": [(why2.shape_id, "fade", 0, 500)]},
])
notes(s, "Fonction de courant–vorticité (§7.3.4). En 2D on change d'inconnues. Avec la fonction de courant, la "
         "divergence est nulle par construction. En prenant le rotationnel de Navier–Stokes, la pression disparaît : il "
         "reste une équation de transport pour la vorticité, et un Poisson Δψ = −ω avec ψ = 0 sur les parois. Un pas : "
         "on avance ω, on résout ψ, on en déduit u et v par différences centrées, puis on recalcule ω sur les parois. On "
         "ne connaît pas ω à la paroi : on le reconstruit par un Taylor de ψ (§2.1) depuis la paroi vers le premier nœud "
         "intérieur, avec ψ = 0 et ∂ψ/∂y = U_t : c'est la formule de Thom. Elle n'est que d'ordre 1 localement ; c'est "
         "elle qui fera décrocher M2 à haut Re. M1 calcule la pression, M2 l'élimine : deux constructions très "
         "différentes, donc une validation croisée solide.")

# =============================================================================================
# 5. Pas de temps et advection (fond : presentation_probleme_methodes, diapositives 12 et 13)
s = content_slide("Méthodes · Pas de temps et advection : le choix sage ou malheureux")
defs = eq(s, r"C = \frac{U\, \Delta t}{h} \qquad \mathrm{Fo} = \frac{\nu\, \Delta t}{h^2}", 0.5, 1.22, size=18)
rows = [("Cas", "Stabilité", "Conséquence"),
        ("Diffusion (Euler, 2D)", "Fo ≤ 1/4", "Δt ≤ h² / 4ν"),
        ("Upwind (Euler)", [("C", {}), sub("x"), (" + C", {}), sub("y"), (" ≤ 1", {})], "Δt ≤ h / 2"),
        ("Centré seul (Euler)", "toujours instable", "—"),
        ("Centré + diffusion", "C² ≤ 2 Fo ≤ 1", "Δt ≤ 2ν = 2 / Re")]
tg = s.shapes.add_table(len(rows), 3, Inches(0.45), Inches(1.95), Inches(6.7), Inches(2.3))
tbl = tg.table
for c_, w_ in enumerate((2.6, 2.2, 1.9)):
    tbl.columns[c_].width = Inches(w_)
for r_, row in enumerate(rows):
    last = r_ == len(rows) - 1
    for c_, val in enumerate(row):
        cell = tbl.cell(r_, c_)
        cell.text = ""
        cell.fill.solid()
        cell.fill.fore_color.rgb = rgb(BORD if r_ == 0 else (TINT if r_ % 2 else WHITE))
        cell.margin_left = cell.margin_right = Inches(0.08)
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        _fill_tf(cell.text_frame, [val], 14, WHITE if r_ == 0 else (RED if last and c_ > 0 else DARK),
                 r_ == 0 or (last and c_ > 0), "l", spacing=0)
dtbox = box(s, 0.45, 4.45, 6.7, 2.0, fill=TINT, align="l", anchor="m", margin=0.1,
            paras=[[("Δt retenu = 0,8 × la plus petite limite", {"bold": True, "color": BORD})],
                   "Centré : stable grâce à la diffusion seule, Δt ≤ 2/Re pour toute grille",
                   [("Re = 10 000 : ", {"bold": True}), ("1,9·10⁶ pas pour t = 300", {})]],
            size=14)
sage = card(s, 7.45, 1.3, 5.35, 2.2, "Centré ordre 2 : choix « sage »",
            ["précis : pas de diffusion parasite", "mais Δt ≤ 2/Re : c'est le coût qui bornera Re",
             "zigzags si U h / ν > 2"],
            badge_label="✓", badge_fill=TEAL, size=14)
malh = card_eq(s, 7.45, 3.7, 5.35, "Upwind ordre 1 : choix « malheureux »",
               [("t", "l'équation modifiée révèle une diffusion numérique :", 13),
                ("e", r"D = \frac{U\, h}{2}\, (1 - C)", 20),
                ("t", "Re = 10 000, N = 128 : D ≈ 23 ν, donc", 13),
                ("e", r"\mathrm{Re}_{\mathrm{eff}} = \frac{1}{\nu + D} \approx 410", 18, RED)],
               badge_label="✗", badge_fill=RED)
anim.apply(s, [
    {"trigger": "auto", "items": [(defs.shape_id, "fade", 0, 400), (tg.shape_id, "fade", 200, 600)]},
    {"trigger": "click", "items": [(dtbox.shape_id, "rise", 0, 500)]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*sage))]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*malh))]},
])
notes(s, "Stabilité (§5.3). Deux nombres sans dimension : Courant pour l'advection, Fourier pour la diffusion. "
         "Diffusion et upwind : §5.3.3 ; centré + diffusion : §5.3.1.4. Le point surprenant : le schéma centré avec "
         "Euler est instable seul ; il n'est stabilisé que par la diffusion, ce qui donne Δt ≤ 2ν = 2/Re, "
         "indépendamment de la grille. On prend 0,8 fois la plus petite limite. Le centré est précis mais coûteux à "
         "haut Re : 1,9 million de pas à Re = 10 000 pour t = 300. L'upwind est robuste, mais l'équation modifiée "
         "(§5.4.2) montre qu'il ajoute une diffusion D = ½ U h (1 − C) : à Re = 10 000 et N = 128, 23 fois ν ; le "
         "schéma voit un Reynolds effectif d'environ 410 et efface l'instabilité cherchée en Partie C.")

# =============================================================================================
# 6. Usage de l'IA (consigne de soutenance)
s = content_slide("Usage de l'IA : un assistant de code, encadré et vérifié")
ia_cols = [("1", LILAC, "Pour quoi", ["écrire et relire le code",
                                      "documenter les décisions (5 ADR)", "préparer les supports"]),
           ("2", BORD, "Avec quelles règles", ["méthodes du cours uniquement",
                                                "le strict minimum de l'énoncé", "aucune valeur de référence inventée",
                                                "chaque ligne réexplicable à l'oral"]),
           ("3", TEAL, "Comment on vérifie", ["solutions connues (Poisson)", "M1 et M2 : deux méthodes",
                                              "littérature : Ghia, Erturk",
                                              "écart imprévu : signalé, pas ajusté"])]
ia_sh = []
for i, (sym, colr, head, items) in enumerate(ia_cols):
    x = 0.5 + i * 4.18
    bg_ = box(s, x, 1.75, 3.95, 4.35, fill=TINT)
    bd = badge(s, x + 1.53, 2.0, 0.9, sym, fill=colr, size=26)
    hd = text(s, x + 0.2, 3.05, 3.55, 0.5, head, size=18, color=BORD, bold=True, align="c")
    bl = text(s, x + 0.25, 3.65, 3.6, 2.3, [[("• " + it, {})] for it in items], size=15, color=DARK, spacing=6)
    ia_sh.append((bg_, bd, hd, bl))
# logo Claude (fichier officiel de l'extension Claude Code), à droite du titre
logo = pic(s, HERE / "claude_logo.png", 12.0, 0.3, w=0.8, h=0.8)
anim.apply(s, [
    {"trigger": "auto", "items": [(logo.shape_id, "zoom", 0, 500, {"bld": "pic"})] +
        [(x, ["fade", "zoom", "fade", "fade"][j], 300 + 350 * i + 120 * j, 500)
         for i, c in enumerate(ia_sh) for j, x in enumerate(ids(*c))]},
])
notes(s, "À ADAPTER par l'équipe selon votre usage réel. Nous avons utilisé un assistant de code (Claude) pour écrire et "
         "relire le code, les notebooks et la documentation. Il travaille sous des règles écrites (CLAUDE.md) : "
         "uniquement les méthodes du poly, avec la section citée dans un commentaire ; le strict minimum demandé ; ne "
         "jamais inventer une valeur de référence ; chaque ligne doit pouvoir être réexpliquée à l'oral. Les décisions "
         "(choix des méthodes, condition de Neumann, pas de temps et critère d'arrêt, optimisation, advection) sont "
         "argumentées dans 5 ADR. Rien n'est accepté sans vérification indépendante : solutions connues, comparaison "
         "M1 / M2, littérature. Exemple : le défaut d'ordre de la Neumann a été trouvé par la comparaison M1 / M2.")


# =============================================================================================
# 5. Poisson
s = content_slide("A · Le solveur de Poisson est vérifié avant tout")
RESERVE.append(s)
fig = pic(s, IMG / "poisson_0.png", 0.45, 1.3, h=4.85)
cap = text(s, 0.45, 6.2, 6.3, 0.4, "Δφ = −2π²φ, solutions connues sin·sin (Dirichlet) et cos·cos (Neumann)",
           size=12, color=GREY)
st1 = text(s, 7.1, 1.3, 5.6, 0.9, [[("ordre 2", {"size": 44, "bold": True, "color": RED})]], anchor="b")
st2 = text(s, 7.1, 2.2, 5.6, 1.0, ["erreur ∝ h² en Dirichlet et en Neumann",
                                   "itérations du gradient conjugué ∝ N : 33 → 68 → 134"], size=15, color=DARK)
pb = card(s, 7.1, 3.35, 5.65, 2.95, "Problème rencontré : Neumann d'ordre 1",
          ["« bord = voisin » φ₀ = φ₁ : paroi en h/2, ordre 1",
           [("Correction : nœuds fantômes miroirs φ₋₁ = φ₁ → ", {}),
            ("ordre 2, erreur ÷ 200 à N = 64", {"bold": True, "color": RED})]],
          badge_label="!", badge_fill=RED, size=14)
# mini-schéma du nœud fantôme
wall = line(s, 9.6, 5.3, 9.6, 5.82, color=BORD, w=3)
gh = box(s, 8.5, 5.47, 0.3, 0.3, fill=WHITE, line=LILAC, lw=2, shape=MSO_SHAPE.OVAL, dash=True)
n0 = box(s, 9.45, 5.47, 0.3, 0.3, fill=BORD, shape=MSO_SHAPE.OVAL)
n1 = box(s, 10.4, 5.47, 0.3, 0.3, fill=BORD, shape=MSO_SHAPE.OVAL)
lb_ = [text(s, xc - 0.5, 5.8, 1.0, 0.3, t_, size=11, color=GREY, align="c")
       for xc, t_ in ((8.65, "fantôme"), (9.6, "paroi"), (10.55, "intérieur"))]
mirror = text(s, 10.95, 5.42, 1.7, 0.4, [[("φ", {}), sub("−1"), (" = φ", {}), sub("1")]], size=16, color=LILAC,
              bold=True)
anim.apply(s, [
    {"trigger": "auto", "items": [(fig.shape_id, "fade", 0, 700, {"bld": "pic"}), (cap.shape_id, "fade", 300, 500)]},
    {"trigger": "click", "items": [(st1.shape_id, "zoom", 0, 500), (st2.shape_id, "rise", 300, 500)]},
    {"trigger": "click", "items": [(x, "rise", 80 * i, 500) for i, x in enumerate(ids(*pb))] +
        [(wall.shape_id, "fade", 600, 300), (n0.shape_id, "zoom", 700, 300), (n1.shape_id, "zoom", 800, 300),
         (gh.shape_id, "zoom", 1100, 400), (mirror.shape_id, "wipe_l", 1400, 500)] +
        [(x.shape_id, "fade", 900, 400) for x in lb_]},
])
notes(s, "Avant Navier–Stokes, on vérifie le Poisson sur des solutions connues, avec les deux conditions utilisées : "
         "Dirichlet pour ψ, Neumann pour la pression. Ordre 2 exactement, et un nombre d'itérations qui double quand N "
         "double, comme le prévoit le cours. Neumann : compatibilité (on retire la moyenne du second membre), unicité "
         "(moyenne nulle). Problème : la première version « bord = voisin » n'était que d'ordre 1 car elle place la paroi "
         "en h/2. Nœuds fantômes miroirs, pondérés par les poids des trapèzes pour garder la symétrie (exigée par le "
         "gradient conjugué) : ordre 2, erreur 200 fois plus petite à N = 64. On l'a trouvé en comparant M1 et M2.")

# =============================================================================================
# 6. Écoulement Re = 100
s = content_slide("A · L'écoulement stationnaire à Re = 100")
RESERVE.append(s)
hh = 2.95
xs = 0.45
panels = []
for k in range(4):
    im = Image.open(IMG / f"flowA_{k}.png")
    w = hh * im.width / im.height
    panels.append(pic(s, IMG / f"flowA_{k}.png", xs, 1.3, h=hh))
    xs += w + 0.12
cds = [card(s, 0.45 + i * 4.18, 4.6, 3.98, 1.6, h_, b_, badge_label=bl, badge_fill=bf)
       for i, (h_, b_, bl, bf) in enumerate([
           ("Un tourbillon principal", "décalé vers le coin haut droit, plus deux petits tourbillons de coin",
            "1", BORD),
           ("Stationnaire vers t ≈ 8", "K et P suivent la rampe du couvercle : simple amortissement visqueux",
            "2", LILAC),
           ("Arrêt du calcul", "résidu stationnaire R divisé par 1000", "3", TEAL)])]
cds[2].append(eq(s, r"R = \frac{f^{\,n+1} - f^{\,n}}{\Delta t}", 9.45, 5.42, size=18))
anim.apply(s, [
    {"trigger": "auto", "items": [(panels[0].shape_id, "fade", 0, 600, {"bld": "pic"}),
                                  (panels[1].shape_id, "fade", 250, 600, {"bld": "pic"}),
                                  (panels[2].shape_id, "wipe_l", 700, 1300, {"bld": "pic"}),
                                  (panels[3].shape_id, "wipe_l", 1100, 1300, {"bld": "pic"})]},
    {"trigger": "click", "items": [(x, "rise", 250 * i + 60 * j, 500) for i, cd in enumerate(cds)
                                   for j, x in enumerate(ids(*cd))]},
])
notes(s, "À Re = 100 : tourbillon principal décalé vers le haut à droite, dans le sens de l'entraînement, et deux "
         "petits tourbillons de coin en bas. K et P suivent la rampe du couvercle puis se stabilisent vers t ≈ 8 : "
         "le transitoire est un simple amortissement visqueux. On arrête quand le résidu stationnaire (de combien le "
         "champ viole les équations stationnaires) est divisé par mille.")

# =============================================================================================
# 7. Validation
s = content_slide("A · Validation : M1, M2 et Ghia se superposent")
pa = pic(s, IMG / "profA_0.png", 0.4, 1.3, h=3.45)
pb_ = pic(s, IMG / "profA_1.png", 4.6, 1.3, h=3.45)
cd = CategoryChartData()
cd.categories = ["N = 32", "N = 64", "N = 128"]
cd.add_series("max|Δu| M1 − M2", (0.020, 0.009, 0.004))
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(8.95), Inches(1.3), Inches(3.85), Inches(3.45), cd)
ch = gf.chart
chart_style(ch, "Écart max M1 − M2 (u)")
ch.has_legend = False
pl = ch.plots[0]
pl.gap_width = 70
pl.has_data_labels = True
pl.data_labels.number_format = "0.000"
pl.data_labels.number_format_is_linked = False
pl.data_labels.position = XL_LABEL_POSITION.OUTSIDE_END
pl.data_labels.font.size = Pt(13)
pl.data_labels.font.bold = True
pl.data_labels.font.color.rgb = rgb(BORD)
pl.series[0].format.fill.solid()
pl.series[0].format.fill.fore_color.rgb = rgb(LILAC)
pl.series[0].points[2].format.fill.solid()
pl.series[0].points[2].format.fill.fore_color.rgb = rgb(RED)
quiet_axes(ch, "0.000")
ch.value_axis.maximum_scale = 0.024
ch.value_axis.visible = False
ch.value_axis.has_major_gridlines = False
cA = card(s, 0.4, 5.0, 6.05, 1.45, "Validation croisée",
          "Deux méthodes différentes convergent vers la même solution : celle de Ghia (écart ≈ 10⁻²)",
          badge_label="✓", badge_fill=TEAL)
cB = card(s, 6.75, 5.0, 6.05, 1.45, "Ghia a sa propre erreur",
          "M2 − Ghia cesse de baisser à N = 128 (0,004) alors que M2 converge encore",
          badge_label="!", badge_fill=BORD)
anim.apply(s, [
    {"trigger": "auto", "items": [(pa.shape_id, "wipe_l", 0, 900, {"bld": "pic"}),
                                  (pb_.shape_id, "wipe_l", 400, 900, {"bld": "pic"})]},
    {"trigger": "click", "items": [(gf.shape_id, "wipe_u", 0, 800, {"bld": "chart"})]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*cA))]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*cB))]},
])
notes(s, "L'énoncé demande de valider par la littérature ou par un autre solveur : on fait les deux. Nos deux méthodes "
         "et Ghia se superposent, écart max ≈ 1e-2. Surtout, l'écart M1 − M2 diminue quand on raffine, jusqu'à 0.004 : "
         "deux méthodes différentes convergent vers la même solution, celle de Ghia. L'écart de M2 à Ghia cesse de "
         "diminuer à N = 128 alors que M2 converge : on atteint l'erreur propre de Ghia (129², ordre 2).")

# =============================================================================================
# 8. Convergence en maillage
s = content_slide("A · Convergence en maillage : N = 128 suffit")
gfig = pic(s, IMG / "gridA_0.png", 0.45, 1.3, h=4.6)
gcap = text(s, 0.45, 5.95, 5.9, 0.5, "Écart max entre grilles N et 2N : sans référence extérieure",
            size=12, color=GREY)
k2 = card(s, 6.75, 1.3, 6.0, 1.15, "M2 : ordre 2", "à ≈ 10⁻³ de sa limite à N = 128",
          badge_label="M2", badge_fill=M2C)
k1 = card(s, 6.75, 2.6, 6.0, 1.15, "M1 : ordre ≈ 1 seulement ?", "à Δt fixé : ordre 1,91 en espace",
          badge_label="M1", badge_fill=M1C)
expl = [panel(s, 6.75, 3.9, 6.0, 1.45, top=BORD)]
expl += stack(s, 6.85, 3.98, 5.8, [
    ("t", "Au stationnaire, M1 vérifie", 14, GREY),
    ("e", r"\nabla_h \cdot u = \Delta t\, \left( \Delta_h - D\, \tilde{G} \right) p", 20),
    ("t", "⇒ sa solution dépend de Δt, qui change avec N", 14)], gap=0.04)[0]
concl = box(s, 6.75, 5.55, 6.0, 0.8, fill=RED, paras=[[("N = 128 : M1 et M2 à 0,004 l'un de l'autre", {})]],
            size=17, color=WHITE, bold=True)
anim.apply(s, [
    {"trigger": "auto", "items": [(gfig.shape_id, "fade", 0, 700, {"bld": "pic"}), (gcap.shape_id, "fade", 300, 500)]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*k2))]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*k1))] +
        [(x.shape_id, "fade", 500 + 100 * j, 500) for j, x in enumerate(expl)]},
    {"trigger": "click", "items": [(concl.shape_id, "zoom", 0, 500)]},
])
notes(s, "Pour justifier la grille sans dépendre de Ghia, on mesure l'écart entre deux grilles successives. M2 converge "
         "à l'ordre 2 : à N = 128 il est à ~1e-3 de sa limite. M1 ne montre que l'ordre 1 ici. Ce n'est pas un défaut en "
         "espace : à Δt fixé, M1 est d'ordre 1.91. Au stationnaire, D(u) = Δt (Δ_h − D G̃) p : le laplacien résolu par "
         "le Poisson et celui qu'applique la correction diffèrent sur grille colocalisée, donc la solution de M1 dépend "
         "de Δt, qui change avec N (CFL puis Fourier). M2, sans projection, n'en dépend pas. N = 128 suffit.")

# =============================================================================================
# 9. K et P à Re = 100 : convergence en temps (palier) et en maillage (K oui, P non)
s = content_slide("A · K et P : le calcul converge vers un état stationnaire")
kp_pics, xs = [], 0.45
for k in (2, 3):                                     # panneaux K(t) et P(t) de A_flow_K_P
    im = Image.open(IMG / f"flowA_{k}.png")
    kp_pics.append(pic(s, IMG / f"flowA_{k}.png", xs, 1.25, h=3.25))
    xs += 3.25 * im.width / im.height + 0.15
vlbl = text(s, 8.0, 1.25, 4.8, 0.35, "Valeurs stationnaires, N = 128", size=14, color=GREY)
v1 = card(s, 8.0, 1.65, 4.8, 0.95, "K = 0,0349    P = 0,212", [], badge_label="M1", badge_fill=M1C, head_size=18)
v2 = card(s, 8.0, 2.75, 4.8, 0.95, "K = 0,0344    P = 0,198", [], badge_label="M2", badge_fill=M2C, head_size=18)
vgap = panel(s, 8.0, 3.85, 4.8, 0.6, paras=["écart M1 − M2 : 1,5 % sur K, 7 % sur P"], size=14)
kp_cds = [card(s, 0.45 + i * 4.18, 4.75, 3.98, 1.65, h_, b_, badge_label=bl, badge_fill=bf)
          for i, (h_, b_, bl, bf) in enumerate([
              ("Stationnaire vers t ≈ 8", "K et P suivent la rampe du couvercle puis atteignent un palier", "1", BORD),
              ("K converge en maillage", "écart M1 − M2 : 8 % à N = 32, 1,5 % à N = 128", "2", LILAC),
              ("P dépend du maillage", [[("coins du couvercle : P croît en ln N ⇒ ", {}),
                                         ("on ne compare M1 et M2 qu'à N fixé", {"bold": True, "color": BORD}),
                                         (" (annexe)", {"color": GREY})]], "3", TEAL)])]
anim.apply(s, [
    {"trigger": "auto", "items": [(kp_pics[0].shape_id, "wipe_l", 0, 1200, {"bld": "pic"}),
                                  (kp_pics[1].shape_id, "wipe_l", 400, 1200, {"bld": "pic"})]},
    {"trigger": "click", "items": [(vlbl.shape_id, "fade", 0, 400)] +
        [(x, "rise", 200 + 250 * i + 60 * j, 450) for i, cd_ in enumerate((v1, v2)) for j, x in enumerate(ids(*cd_))] +
        [(vgap.shape_id, "fade", 800, 400)]},
    {"trigger": "click", "items": [(x, "rise", 250 * i + 60 * j, 500) for i, cd_ in enumerate(kp_cds)
                                   for j, x in enumerate(ids(*cd_))]},
])
notes(s, "Avant de comparer les méthodes, on vérifie que le calcul converge. En temps : K et P suivent la rampe du "
         "couvercle 1 − e^(−t) puis atteignent un palier vers t ≈ 8, simple amortissement visqueux à Re = 100 ; on "
         "arrête quand le résidu stationnaire est divisé par 1000. En maillage : K converge, l'écart M1 − M2 passe de "
         "8 % à N = 32 à 1,5 % à N = 128. P, lui, ne converge pas : aux coins du couvercle la vitesse saute de 1 à 0, ce "
         "qui fait croître P comme ln N (détail en annexe). On ne compare donc les P de M1 et M2 qu'à maillage fixé, "
         "N = 128 : 0,212 et 0,198.")

# =============================================================================================
# 9 bis. P et coins (annexe)
s = content_slide("A · Problème : P ne converge pas en maillage")
RESERVE.append(s)
csch = pic(s, IMG / "corner_schema.png", 0.4, 1.25, h=4.0)
plot = pic(s, IMG / "PlnN_0.png", 6.6, 1.3, h=3.9)
ban = [panel(s, 0.45, 5.3, 12.4, 1.2)]
ban.append(text(s, 0.6, 5.42, 7.4, 1.0,
                ["Coins du couvercle : u saute de U à 0, ∂u/∂y ~ 1/r : l'intégrale diverge en ln",
                 [("⇒ on ne compare les P qu'à N fixé ; K, lui, converge", {"bold": True, "color": BORD})]],
                size=15, anchor="m", spacing=6))
ban.append(eq(s, r"P \approx P_{\mathrm{reg}} + c\; \nu\; \ln N \qquad (c \approx 4{,}2)", 8.3, 5.62, size=20,
              color=RED, w=4.5, align="c"))
anim.apply(s, [
    {"trigger": "auto", "items": [(csch.shape_id, "zoom", 0, 800, {"bld": "pic"})]},
    {"trigger": "click", "items": [(plot.shape_id, "wipe_l", 0, 900, {"bld": "pic"})]},
    {"trigger": "click", "items": [(x.shape_id, "rise", 150 * j, 600) for j, x in enumerate(ban)]},
])
notes(s, "Point important pour la suite : K converge avec la grille, P non. Aux deux coins du couvercle la vitesse "
         "saute de 1 à 0 : ∂u/∂y ~ 1/r et l'intégrale diverge comme ln en continu. La grille coupe à r ≈ h, d'où "
         "P ≈ P_régulier + c ν ln N. Mesuré (M1) : P = 0.154, 0.182, 0.212 pour N = 32, 64, 128. On ne compare donc les P "
         "qu'à grille et méthode fixées.")

# =============================================================================================
# 11. Balayage
s = content_slide("B · Un balayage en Reynolds sur le calculateur Ruche")
RESERVE.append(s)
stats = [("11", "valeurs de Re,\nde 100 à 5000"), ("48", "calculs : M1 et M2,\nN = 64, 128 (et 256)"),
         ("≈ 10⁶", "pas de temps à Re = 5000\n(Δt ≤ 2ν, schéma centré)"), ("22 h", "pour le cas le plus long\n(M2, N = 256)")]
st_shapes = []
for i, (num, lab) in enumerate(stats):
    x = 0.5 + i * 3.1
    a_ = text(s, x, 1.4, 2.9, 1.0, [[(num, {"size": 48, "bold": True, "color": RED})]], align="c", anchor="b")
    b_ = text(s, x, 2.45, 2.9, 0.9, lab.split("\n"), size=15, color=DARK, align="c", spacing=0)
    st_shapes.append((a_, b_))
import math
RES = [100, 200, 400, 700, 1000, 1500, 2000, 2500, 3200, 4000, 5000]
GHIA = {100, 400, 1000, 3200, 5000}
x0, x1 = 1.0, 12.2


def xpos(re):
    return x0 + (math.log10(re) - 2) / (math.log10(5000) - 2) * (x1 - x0)


axis = line(s, x0 - 0.3, 4.75, x1 + 0.3, 4.75, color=BORD, w=2.5)
dots = []
for re in RES:
    xc = xpos(re)
    d = box(s, xc - 0.16, 4.59, 0.32, 0.32, fill=RED if re in GHIA else LILAC, shape=MSO_SHAPE.OVAL)
    lbl = text(s, xc - 0.45, 5.0, 0.9, 0.35, str(re), size=13, color=DARK, align="c")
    dots.append((d, lbl))
br = box(s, xpos(3200) - 0.3, 3.9, xpos(5000) - xpos(3200) + 0.6, 0.45, fill=TINT,
         paras=["+ N = 256"], size=13, color=BORD, bold=True)
leg = text(s, 1.0, 5.55, 11.2, 0.45,
           [[("●", {"color": RED}), (" valeurs publiées par Ghia et al. (1982)     ", {}),
             ("●", {"color": LILAC}), (" valeurs intermédiaires     échelle logarithmique", {})]],
           size=13, color=GREY, align="c")
anim.apply(s, [
    {"trigger": "auto", "items": [(x, k, 250 * i + 150 * j, 500) for i, pr in enumerate(st_shapes)
                                  for j, (x, k) in enumerate(zip(ids(*pr), ("zoom", "fade")))]},
    {"trigger": "click", "items": [(axis.shape_id, "wipe_l", 0, 800)] +
        [(x, "zoom" if j == 0 else "fade", 300 + 110 * i, 350) for i, pr in enumerate(dots)
         for j, x in enumerate(ids(*pr))] + [(br.shape_id, "rise", 1700, 500), (leg.shape_id, "fade", 1700, 500)]},
])
notes(s, "11 valeurs de Re de 100 à 5000 (celles de Ghia plus des valeurs intermédiaires), M1 et M2, N = 64 et 128, "
         "plus N = 256 à Re = 3200 et 5000 : 48 calculs sur Ruche. À haut Re, Δt ≤ 2ν (schéma centré + Euler, "
         "C² ≤ 2 Fo) ne dépend pas de N : environ 1e6 pas à Re = 5000, jusqu'à 22 h de calcul pour un cas.")

# =============================================================================================
# 12. Critère d'arrêt
s = content_slide("B · Problème : le critère d'arrêt de la Partie A s'arrête trop tôt")
RESERVE.append(s)
cd = CategoryChartData()
cd.categories = ["Partie A\n‖R(10)‖ ÷ 10²", "‖R(10)‖ ÷ 10³", "retenu\n‖R(30)‖ ÷ 10³", "‖R(10)‖ ÷ 10⁴"]
cd.add_series("erreur d'arrêt", (245, 40, 4.6, 4.0))
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(0.4), Inches(1.3), Inches(6.9), Inches(4.7), cd)
ch = gf.chart
chart_style(ch, "Erreur d'arrêt, en % de l'écart à Ghia")
ccap = text(s, 0.4, 6.05, 6.9, 0.4, "M1, N = 128, Re = 5000 · arrêt quand ‖R‖ est divisé par 10², 10³ ou 10⁴ "
            "depuis t = 10 ou 30", size=12, color=GREY, align="c")
ch.has_legend = False
pl = ch.plots[0]
pl.gap_width = 60
pl.has_data_labels = True
pl.data_labels.number_format = '0.0" %"'
pl.data_labels.number_format_is_linked = False
pl.data_labels.position = XL_LABEL_POSITION.OUTSIDE_END
pl.data_labels.font.size = Pt(14)
pl.data_labels.font.bold = True
pl.data_labels.font.color.rgb = rgb(BORD)
ser = pl.series[0]
ser.format.fill.solid()
ser.format.fill.fore_color.rgb = rgb(LILAC)
for i, col in ((0, RED), (2, TEAL)):
    ser.points[i].format.fill.solid()
    ser.points[i].format.fill.fore_color.rgb = rgb(col)
quiet_axes(ch, '0" %"')
ch.value_axis.maximum_scale = 280
ch.value_axis.minimum_scale = 0
ch.value_axis.major_unit = 50
p1 = card(s, 7.65, 1.3, 5.1, 1.3, "Constat", "à Re = 5000, M1 s'arrêtait à t = 98 au lieu de ≈ 430",
          badge_label="!", badge_fill=RED)
p2 = card(s, 7.65, 2.75, 5.1, 1.55, "Calibration",
          "calcul long jusqu'à t = 1000 comme référence ; règle : erreur d'arrêt ≤ 10 % de l'écart à Ghia",
          badge_label="?", badge_fill=LILAC)
dec = box(s, 7.65, 4.45, 5.1, 0.75, fill=TEAL, paras=[[("Retenu partout : ‖R‖ < 10", {}), sup("−3"), (" ‖R(t = 30)‖", {})]],
          size=16, color=WHITE, bold=True)
p3 = card(s, 7.65, 5.35, 5.1, 1.05, "Résidu de M2 mesuré sur ω",
          "sur u, v : 0 itération de CG ⇒ 13 arrêts à tort sur 23", badge_label="M2", badge_fill=M2C,
          size=13, head_size=14)
anim.apply(s, [
    {"trigger": "auto", "items": [(gf.shape_id, "wipe_u", 0, 1000, {"bld": "chart"}),
                                  (ccap.shape_id, "fade", 600, 400)]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*p1))]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*p2))] +
        [(dec.shape_id, "zoom", 600, 500)]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*p3))]},
])
notes(s, "À haut Re, l'approche du stationnaire est beaucoup plus lente : le critère de la Partie A arrêtait le calcul "
         "quatre fois trop tôt à Re = 5000 (t = 98 au lieu de ≈ 430, erreur 245 % de l'écart à Ghia). Recalibré au cas "
         "le plus défavorable, par un calcul long jusqu'à t = 1000 qui sert de référence : résidu divisé par mille depuis "
         "t = 30, erreur d'arrêt < 5 % de l'écart à Ghia. Même critère pour tout le projet. Pour M2, le résidu est mesuré "
         "sur ω, la variable qu'il fait évoluer : sur u, v, le CG parti du ψ précédent faisait parfois 0 itération.")

# =============================================================================================
# 13. Évolution de l'écoulement
s = content_slide("B · Quand Re augmente, l'écoulement se réorganise")
row_lbl1 = text(s, 0.3, 2.0, 0.5, 0.6, "M1", size=15, color=M1C, bold=True)
row_lbl2 = text(s, 0.3, 4.0, 0.5, 0.6, "M2", size=15, color=M2C, bold=True)
cols_ = []
for k in range(6):
    x = 0.85 + k * 2.05
    a_ = pic(s, IMG / f"strM1_{k}.png", x, 1.3, w=1.95)
    b_ = pic(s, IMG / f"strM2_{k}.png", x, 3.28, w=1.95)
    cols_.append((a_, b_))
chips = [("Le centre descend", "(0,62 ; 0,73) → (0,52 ; 0,54)"),
         ("Tourbillon haut-gauche", "apparaît entre Re = 1000 et 1500"),
         ("M1 et M2 : même topologie", "centres à 1–2 mailles de Ghia")]
chip_sh = [card(s, 0.45 + i * 4.18, 5.45, 3.98, 1.0, h_, b_, size=13, head_size=15) for i, (h_, b_) in enumerate(chips)]
anim.apply(s, [
    {"trigger": "auto", "items": [(row_lbl1.shape_id, "fade", 0, 300), (row_lbl2.shape_id, "fade", 0, 300)] +
        [(x, "fade", 350 * k, 500, {"bld": "pic"}) for k, pr in enumerate(cols_) for x in ids(*pr)]},
    {"trigger": "click", "items": [(x, "rise", 250 * i + 60 * j, 500) for i, cd_ in enumerate(chip_sh)
                                   for j, x in enumerate(ids(*cd_))]},
])
notes(s, "N = 128 ; en noir le tourbillon principal, en rouge les secondaires. Le tourbillon principal descend vers le "
         "centre, de (0.62, 0.73) à Re = 100 à (0.52, 0.54) à Re = 5000, et s'arrondit. Les deux tourbillons de coin du "
         "bas grossissent, un troisième apparaît en haut à gauche entre Re = 1000 et 1500, ce qui précise la fourchette "
         "de Ghia (entre 1000 et 3200). Même topologie pour les deux méthodes ; centres à 1–2 mailles de ceux de Ghia.")

# =============================================================================================
# 14. Comparaison à la littérature
s = content_slide("B · Comparaison à la littérature : Ghia et Erturk")
pp = []
for i, k in enumerate((2, 3, 4)):
    pp.append(pic(s, IMG / f"profB_{k}.png", 0.35 + i * 2.72, 1.25, h=4.95))
pcap = text(s, 0.35, 6.25, 8.2, 0.4, "Profils médians u(0,5 ; y) et v(x ; 0,5), N = 128 (N = 256 à Re = 5000) · "
            "○ Ghia (1982) · △ Erturk (2005)", size=11, color=GREY)
q1 = card(s, 8.75, 1.3, 4.05, 2.45, "M2 se dégrade plus vite",
          [[("3×", {"size": 36, "bold": True, "color": RED}), ("  plus loin de Ghia", {"size": 15})],
           "que M1 à Re = 3200 (0,060 contre 0,020)"], badge_label="M2", badge_fill=M2C)
q2 = card(s, 8.75, 3.95, 4.05, 2.45, "Ghia n'est pas exact",
          [[("2,7 %", {"size": 36, "bold": True, "color": RED}), ("  sur ψ", {"size": 15}), sub("min", size=15)],
           "à Re = 5000 (Erturk, 601² + Richardson) ; M1 − Erturk : 0,005"], badge_label="!", badge_fill=BORD)
anim.apply(s, [
    {"trigger": "auto", "items": [(p.shape_id, "wipe_d", 300 * i, 800, {"bld": "pic"}) for i, p in enumerate(pp)] +
        [(pcap.shape_id, "fade", 900, 400)]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*q1))]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*q2))]},
])
notes(s, "On compare sur la grille de Ghia : 129² jusqu'à Re = 3200, 257² à Re = 5000. Les deux méthodes reproduisent "
         "Ghia à 1e-2 près. Deux messages. M2 se dégrade plus vite que M1 : à Re = 3200 il est trois fois plus loin "
         "(0.060 contre 0.020) et il lui faut la grille fine pour le rejoindre. Ensuite, Ghia n'est pas exact : Erturk "
         "et al. (601², Richardson) montrent que Ghia sous-estime le tourbillon de 2.7 % à Re = 5000 ; par rapport à "
         "Erturk, M1 est à 0.005 près.")

# =============================================================================================
# 15. Thom
s = content_slide("B · Pourquoi M2 décroche : la formule de Thom")
sch = pic(s, IMG / "thom_schema.png", 0.35, 1.2, h=3.95)
form = [panel(s, 0.45, 5.2, 5.6, 1.3)]
form.append(eq(s, r"\omega_{\mathrm{Thom}} = \omega_w + \frac{h}{3} \left.\frac{\partial \omega}{\partial n}\right|_w"
                  r" + O(h^2)", 0.45, 5.28, size=20, w=5.6, align="c"))
form.append(text(s, 0.45, 6.05, 5.6, 0.35, "erreur d'ordre 1 : |ω| de paroi toujours sous-estimé", size=13,
                 color=GREY, align="c"))
cd = CategoryChartData()
cd.categories = ["Re = 100", "Re = 1000", "Re = 3200", "Re = 5000"]
cd.add_series("erreur", (2.3, 7.3, 16.6, 22.1))
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(6.5), Inches(1.3), Inches(6.3), Inches(3.3), cd)
ch = gf.chart
chart_style(ch, [("Sous-estimation de |ω", {}), sub("w"), ("| par Thom", {})])
tcap = text(s, 6.5, 4.62, 6.3, 0.3, "formule appliquée aux profils de M1 (qui n'utilise pas Thom), h = 1/64",
            size=11, color=GREY, align="c")
ch.has_legend = False
pl = ch.plots[0]
pl.gap_width = 60
pl.has_data_labels = True
pl.data_labels.number_format = '"−"0.0" %"'
pl.data_labels.number_format_is_linked = False
pl.data_labels.position = XL_LABEL_POSITION.OUTSIDE_END
pl.data_labels.font.size = Pt(14)
pl.data_labels.font.bold = True
pl.data_labels.font.color.rgb = rgb(BORD)
pl.series[0].format.fill.solid()
pl.series[0].format.fill.fore_color.rgb = rgb(M2C)
quiet_axes(ch, '0" %"')
ch.value_axis.maximum_scale = 26
ch.value_axis.visible = False
ch.value_axis.has_major_gridlines = False
why = card(s, 6.5, 5.0, 6.3, 1.45, "Couche limite δ ∝ 1/√Re ⇒ erreur ∝ h √Re",
           "sous le couvercle, M2 impose une vitesse trop faible : u = 0,41 contre 0,45 (M1) et 0,46 (Ghia) "
           "à Re = 3200, N = 128", badge_label="√", badge_fill=RED, size=13)
anim.apply(s, [
    {"trigger": "auto", "items": [(sch.shape_id, "fade", 0, 800, {"bld": "pic"})]},
    {"trigger": "click", "items": [(x.shape_id, "rise", 120 * j, 600) for j, x in enumerate(form)]},
    {"trigger": "click", "items": [(gf.shape_id, "wipe_u", 0, 900, {"bld": "chart"}),
                                   (tcap.shape_id, "fade", 500, 400)]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*why))]},
])
notes(s, "La seule différence de fond est au couvercle : M1 impose u = U, M2 reconstruit ω de paroi par Thom. Taylor : "
         "ω_Thom = ω_w + h/3 ∂nω + O(h²). Erreur d'ordre 1 qui sous-estime toujours |ω_w| (|ω| décroît en s'éloignant de "
         "la paroi), d'une fraction h/(3δ) avec δ ~ Re^-1/2 : proportionnelle à h√Re. Mesurée sur les profils de M1 : "
         "−2 % à Re = 100, −22 % à Re = 5000. Thom s'écrit ū1 = U − h/2 |ω_w| : la moyenne d'un profil linéaire ; le vrai "
         "profil est convexe (ν ∂²u/∂y² = ∂p/∂x > 0), donc Thom impose une vitesse trop faible. L'ordre 2 global de "
         "Thom suppose h ≪ δ ; ici h/δ ≈ 0.3.")

# =============================================================================================
# 16. Fausse solution
s = content_slide("B · Cas extrême : une fausse solution stationnaire (M2, N = 64)")
RESERVE.append(s)
cd =CategoryChartData()
cd.categories = ["1000", "2500", "3200", "5000"]
cd.add_series("M2, N = 128", (0.1155, 0.1121, 0.1097, 0.1026))
cd.add_series("M2, N = 64", (0.1052, 0.0879, 0.0306, 0.0212))
gf = s.shapes.add_chart(XL_CHART_TYPE.LINE_MARKERS, Inches(0.4), Inches(1.3), Inches(6.6), Inches(5.1), cd)
ch = gf.chart
chart_style(ch, [("Intensité du tourbillon principal |ψ", {}), sub("min"), ("|", {})])
ch.has_legend = True
ch.legend.position = XL_LEGEND_POSITION.BOTTOM
ch.legend.include_in_layout = False
ch.legend.font.size = Pt(13)
for sr, col, mk in zip(ch.plots[0].series, (M2C, RED), (XL_MARKER_STYLE.CIRCLE, XL_MARKER_STYLE.SQUARE)):
    sr.format.line.color.rgb = rgb(col)
    sr.format.line.width = Pt(3)
    sr.smooth = False
    sr.marker.style = mk
    sr.marker.size = 10
    sr.marker.format.fill.solid()
    sr.marker.format.fill.fore_color.rgb = rgb(col)
    sr.marker.format.line.color.rgb = rgb(col)
quiet_axes(ch, "0.00")
ch.value_axis.minimum_scale = 0
ch.value_axis.maximum_scale = 0.14
ch.category_axis.has_title = True
ch.category_axis.axis_title.text_frame.text = "Re"
ch.category_axis.axis_title.text_frame.paragraphs[0].runs[0].font.size = Pt(12)
top = card(s, 7.35, 1.3, 5.45, 1.5, "Le tourbillon perd 75 % pour Re ≥ 3200",
           "pourtant le calcul est bien stationnaire (résidu ÷ 10⁷) ; ni M1 ni N = 128 ne la donnent",
           badge_label="M2", badge_fill=M2C, size=13)
rows = [("✗", BORD, "Diffusion numérique ?", "non : l'upwind échoue aussi"),
        ("✗", BORD, "Oscillations du centré ?", "non : M1 en a autant et reste juste"),
        ("✓", TEAL, "Condition de paroi (Thom)", [("oui : avec Woods, ψ", {}), sub("min"),
                                            (" passe de −0,031 à −0,099", {})])]
row_sh = []
for i, (sym, col, h_, b_) in enumerate(rows):
    y = 3.0 + i * 0.92
    bd = badge(s, 7.45, y + 0.12, 0.55, sym, fill=col, size=18)
    tx = text(s, 8.15, y, 4.65, 0.85, [[(h_, {"bold": True, "color": BORD})], b_], size=13, color=DARK, spacing=1)
    row_sh.append((bd, tx))
lim = text(s, 7.35, 5.85, 5.45, 0.6, "Woods ne corrige que ~½ du défaut et diverge à Re = 5000 : on garde Thom, "
           "qui exige N ≳ 2√Re", size=12, color=GREY, italic=True)
anim.apply(s, [
    {"trigger": "auto", "items": [(gf.shape_id, "wipe_l", 0, 1300, {"bld": "chart"})]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*top))]},
    {"trigger": "click", "items": [(x, "zoom" if j == 0 else "fade", 250 * i + 100 * j, 450)
                                   for i, pr in enumerate(row_sh[:2]) for j, x in enumerate(ids(*pr))]},
    {"trigger": "click", "items": [(row_sh[2][0].shape_id, "zoom", 0, 500), (row_sh[2][1].shape_id, "fade", 100, 450),
                                   (lim.shape_id, "fade", 700, 500)]},
])
notes(s, "Pour Re ≥ 3200, M2 à N = 64 converge vers un état stationnaire où le tourbillon a perdu 75 % de son intensité "
         "(ψ_min = −0.03 au lieu de −0.12), fluide presque à l'arrêt sous le couvercle. Vraiment stationnaire (résidu "
         "divisé par 1e7). Fausse : pas convergée en maillage, absente chez M1 sur la même grille, contredit Ghia et "
         "Erturk. Ce n'est pas de la diffusion numérique (l'upwind échoue aussi ; une solution trop diffusée aurait un "
         "tourbillon intense). Test de Woods (ω_w = 3/2 ω_Thom − 1/2 ω_1, ordre 2 local, hors méthode retenue) : supprime "
         "la fausse solution, donc Thom est en cause. Mais Woods n'explique qu'environ la moitié du défaut et diverge "
         "à Re = 5000, N = 64 : on garde Thom. M2 + Thom demande N ≳ 2√Re.")

# =============================================================================================
# 17. P(Re)
s = content_slide([("B · P(Re) : la loi d'échelle en Re", {}), sup("−1/2")])
pr0 = pic(s, IMG / "PRe_0.png", 0.45, 1.25, h=3.95)
pr1 = pic(s, IMG / "PRe_1.png", 6.95, 1.25, h=3.95)
steps = [("Couche limite", r"\delta \sim \mathrm{Re}^{-1/2}", BORD),
         ("Puissance", r"P \sim \nu\, \frac{\partial u}{\partial y} \sim \frac{\nu}{\delta} \sim \mathrm{Re}^{-1/2}", BORD),
         ("Pente ≈ −0,7 : les coins", r"P \approx a\, \mathrm{Re}^{-1/2} + c\, \mathrm{Re}^{-1}", RED)]
st_sh = []
for i, (h_, tex, col) in enumerate(steps):
    w = [3.2, 4.0, 4.4][i]
    x = [0.45, 4.1, 8.55][i]
    st_sh.append(panel(s, x, 5.3, w, 1.2, top=col if col == RED else HAIR))
    st_sh.append(text(s, x, 5.36, w, 0.35, h_, size=15, color=col, bold=True, align="c"))
    st_sh.append(eq(s, tex, x, 5.74, size=17, color=col, w=w, align="c"))
    if i < 2:
        st_sh.append(arrow(s, x + w + 0.09, 5.75, 0.22, 0.35, color=LILAC))
anim.apply(s, [
    {"trigger": "auto", "items": [(pr0.shape_id, "fade", 0, 700, {"bld": "pic"})]},
    {"trigger": "click", "items": [(pr1.shape_id, "wipe_l", 0, 900, {"bld": "pic"})]},
    {"trigger": "click", "items": [(x.shape_id, "wipe_l", 250 * i, 450) for i, x in enumerate(st_sh)]},
])
notes(s, "Le couvercle entraîne le fluide à travers une couche limite d'épaisseur δ ~ Re^-1/2, donc ∂u/∂y ~ 1/δ et "
         "P ~ ν/δ ~ Re^-1/2. La pente globale mesurée est plus forte (≈ −0.7) parce que les coins du couvercle ajoutent un "
         "terme en ν ln N, c'est-à-dire en Re^-1. Les pentes locales tendent vers −1/2 (−0.54 pour M2 au-delà de 2500), "
         "et le modèle à deux termes P√Re = a + c Re^-1/2 est une droite (figure de droite).")

# =============================================================================================
# =============================================================================================
# 27. Littérature
s = content_slide("C · Comparaison à Ghia et Erturk (Re = 10 000)")
pf = pic(s, FIGS / "C_profiles_ghia_erturk.png", 0.35, 1.25, w=8.0)
pfc = text(s, 0.35, 4.42, 8.0, 0.35, "Profils u(0,5 ; y) et v(x ; 0,5) moyennés sur les 20 derniers temps · "
           "○ Ghia (257²) · △ Erturk (601²)", size=11, color=GREY)
cd = CategoryChartData()
cd.categories = ["M1, 128", "M1, 256", "M2, 128", "M2, 256"]
cd.add_series("écart", (0.028, 0.044, 0.134, 0.059))
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(8.6), Inches(1.3), Inches(4.2), Inches(3.4), cd)
ch = gf.chart
chart_style(ch, "Écart max à Ghia sur u")
ch.has_legend = False
pl = ch.plots[0]
pl.gap_width = 60
pl.has_data_labels = True
pl.data_labels.number_format = "0.00"
pl.data_labels.number_format_is_linked = False
pl.data_labels.position = XL_LABEL_POSITION.OUTSIDE_END
pl.data_labels.font.size = Pt(13)
pl.data_labels.font.bold = True
pl.data_labels.font.color.rgb = rgb(BORD)
ser = pl.series[0]
for i, col in enumerate((M1C, M1C, M2C, M2C)):
    ser.points[i].format.fill.solid()
    ser.points[i].format.fill.fore_color.rgb = rgb(col)
quiet_axes(ch)
ch.value_axis.minimum_scale = 0
ch.value_axis.maximum_scale = 0.16
ch.value_axis.visible = False
ch.value_axis.has_major_gridlines = False
l_sh = [card(s, 0.35 + i * 4.18, 4.95, 3.98, 1.5, h_, b_, badge_label=bl, badge_fill=bf, size=13, head_size=15)
        for i, (bl, bf, h_, b_) in enumerate([
            ("M1", M1C, "M1 : le plus proche", "0,02 à 0,04 de Ghia et d'Erturk"),
            ("M2", M2C, "M2, N = 128 : loin", "0,13 à 0,19 (Thom, comme en Partie B) ; ÷ 2,4 à 3,8 à N = 256"),
            ("!", BORD, "Références stationnaires",
             [[("au-delà de Re", {}), sub("c"), (" : solutions instables, pas une moyenne en temps", {})]])])]
anim.apply(s, [
    {"trigger": "auto", "items": [(pf.shape_id, "wipe_l", 0, 1100, {"bld": "pic"}), (pfc.shape_id, "fade", 500, 400)]},
    {"trigger": "click", "items": [(gf.shape_id, "wipe_u", 0, 900, {"bld": "chart"})]},
] + [{"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*cd_))]} for cd_ in l_sh])
notes(s, "Profils médians moyennés sur les 20 derniers temps, comparés à Ghia (257²) et Erturk (601²). M1 est le plus "
         "proche des références, 0,02 à 0,04, sauf v près de la paroi droite à N = 128 (0,11 à Erturk), corrigé à "
         "N = 256 (0,03). M2 à N = 128 est loin, 0,13 à 0,19, bien qu'il soit stationnaire : son état stationnaire n'est "
         "pas celui des références ; c'est l'erreur de Thom vue en Partie B, qui croît comme h√Re. Elle est divisée par "
         "2,4 à 3,8 à N = 256. Upwind : 0,22 à 0,60. Attention : Ghia et Erturk calculent des solutions stationnaires ; "
         "au-delà de Re_c, ce sont des solutions instables, que notre moyenne n'a pas à reproduire exactement. Erturk : "
         "sur 129², calcul périodique à Re = 7500 ; sur 257², stationnaire jusqu'à 12 500 : une partie de "
         "l'instationnarité sur grille grossière est numérique.")

# =============================================================================================
# 21. Sensibilité : Δt et upwind
s = content_slide("C · Deux tests : le pas de temps, puis le schéma d'advection")
dt_card = card(s, 0.45, 1.3, 5.9, 2.75, "Test 1 · Δt divisé par 2 (M2, N = 128)",
               [[("0,04 %", {"size": 40, "bold": True, "color": RED}),
                 ("  d'écart sur la période d'oscillation", {"size": 15})]],
               badge_label="Δt", badge_fill=LILAC)
dt_stats = []
for i, (num, lab, col) in enumerate([("4,974", "période avec Δt", BORD), ("4,972", "avec Δt/2", LILAC),
                                     ("0,1 %", "écart sur K", RED)]):
    x = 0.45 + i * 1.98
    dt_stats.append(text(s, x, 3.3, 1.95, 0.6, [[(num, {"size": 28, "bold": True, "color": col})]], align="c",
                         anchor="b"))
    dt_stats.append(text(s, x, 3.92, 1.95, 0.35, lab, size=13, color=DARK, align="c"))
dt_why = box(s, 0.45, 4.3, 5.9, 2.15, fill=TINT, align="l", anchor="m", margin=0.15,
             paras=[[("⇒ l'erreur en temps est négligeable", {"bold": True, "color": BORD})],
                    "les écarts entre M1, M2 et les grilles viennent de la discrétisation en espace",
                    [("test fait sur M2 seulement : l'état de M1 dépend aussi de Δt (Partie A)",
                      {"size": 12, "color": GREY})]],
             size=15)
up_card = card_eq(s, 6.85, 1.3, 5.95, "Test 2 · advection upwind au lieu du centré",
                  [("t", "l'équation modifiée ajoute une diffusion numérique :", 13, GREY),
                   ("e", r"D = \frac{U\, h}{2}\, (1 - C) \approx 23\, \nu", 18)],
                  badge_label="∇", badge_fill=TEAL)
re_stats = []
for i, (num, lab, col) in enumerate([("10 000", "Re demandé", BORD), ("≈ 8 000", "Re critique publié", LILAC),
                                     ("≈ 410", "Re vu par l'upwind", RED)]):
    x = 6.85 + i * 2.0
    re_stats.append(text(s, x, 3.3, 1.95, 0.6, [[(num, {"size": 28, "bold": True, "color": col})]], align="c",
                         anchor="b"))
    re_stats.append(text(s, x, 3.92, 1.95, 0.35, lab, size=13, color=DARK, align="c"))
up_why = box(s, 6.85, 4.3, 5.95, 2.15, fill=TINT, align="l", anchor="m", margin=0.15,
             paras=[[("⇒ l'upwind calcule un autre écoulement", {"bold": True, "color": BORD})],
                    "stationnaire, et loin des références (0,22 à 0,60)",
                    [("ce n'est pas une preuve que l'écoulement réel à Re = 10 000 est instationnaire",
                      {"size": 12, "color": GREY})]],
             size=15)
anim.apply(s, [
    {"trigger": "auto", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*dt_card))] +
        [(x.shape_id, "zoom" if j % 2 == 0 else "fade", 500 + 200 * (j // 2), 450) for j, x in enumerate(dt_stats)]},
    {"trigger": "click", "items": [(dt_why.shape_id, "rise", 0, 500)]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*up_card))] +
        [(x.shape_id, "zoom" if j % 2 == 0 else "fade", 500 + 200 * (j // 2), 450) for j, x in enumerate(re_stats)]},
    {"trigger": "click", "items": [(up_why.shape_id, "rise", 0, 500)]},
])
notes(s, "Deux tests de sensibilité, qui répondent à deux questions différentes. Test 1, le pas de temps : M2 avec Δt puis "
         "Δt/2 donne la même période d'oscillation (4,974 contre 4,972, incertitude ± 0,007), K à 0,1 % près et les mêmes "
         "profils : l'erreur d'Euler est négligeable, donc les écarts entre méthodes ou entre grilles sont des erreurs "
         "d'espace. Le test est fait sur M2 car l'état de M1 dépend aussi de Δt (Partie A) : les deux effets seraient "
         "mêlés. Test 2, le schéma d'advection : l'équation modifiée de l'upwind (§5.4.2) donne une diffusion numérique "
         "D = ½ U h (1 − C), avec C = 0,40 : D = 2,3e-3, 23 fois ν. Le schéma calcule en fait un écoulement à "
         "Re_eff ≈ 410, très en dessous de Re_c : il est stationnaire et ses profils sont très loin des références. "
         "Attention : cela montre que l'upwind est inutilisable ici (le choix « malheureux »), pas que l'écoulement réel "
         "est instationnaire.")

# =============================================================================================
# 22. K et P
s = content_slide("C · K et P : il faut des temps très longs")
RESERVE.append(s)
fig = pic(s, FIGS / "C_K_P_residual.png", 0.45, 1.25, w=12.4)
kp = [("K", LILAC, "K établi vers t ≈ 1000", "à t = 300 (durée prévue), K croît encore de 3,4 % en 50"),
      ("P", TEAL, "P : palier dès t ≈ 50", "la couche limite s'établit vite"),
      ("R", RED, "Résidu : deux comportements", "M1 remonte vers 1,4 (oscillation) ; M2 au plancher du CG")]
kp_sh = [card(s, 0.45 + i * 4.18, 4.85, 3.98, 1.55, h_, b_, badge_label=bl, badge_fill=bf, size=13, head_size=15)
         for i, (bl, bf, h_, b_) in enumerate(kp)]
anim.apply(s, [
    {"trigger": "auto", "items": [(fig.shape_id, "wipe_l", 0, 1200, {"bld": "pic"})]},
    {"trigger": "click", "items": [(x, "rise", 250 * i + 60 * j, 500) for i, cd_ in enumerate(kp_sh)
                                   for j, x in enumerate(ids(*cd_))]},
])
notes(s, "Les deux diagnostics de l'énoncé, plus le résidu stationnaire, pour les 11 cas. P atteint un palier dès "
         "t ≈ 50 : la couche limite du couvercle s'établit vite. K, lui, croît encore à t = 300, la durée prévue au "
         "départ : le cœur du tourbillon se met en rotation très lentement ; l'écoulement moyen n'est établi que vers "
         "t ≈ 1000. Le résidu de M1 redescend puis remonte et se stabilise vers 1,4 : c'est l'oscillation. Celui de M2 "
         "descend jusqu'à un plancher d'environ 5e-4 fixé par la tolérance du gradient conjugué. Upwind (tirets) : "
         "stationnaire, K plus faible. P augmente avec N (singularité des coins) : on le compare à N fixé.")

# =============================================================================================
# 23. Régime en temps long
s = content_slide("C · Temps long à N = 128 : cycle limite pour M1, stationnaire pour M2")
reg = pic(s, FIGS / "C_regime_evolution.png", 0.4, 1.25, w=8.3)
prb = pic(s, IMG_C / "probes_case10.png", 0.4, 3.8, w=8.3)
pcap = text(s, 0.4, 5.47, 8.3, 0.35, "Haut : amplitude et période sur des fenêtres de 50 · bas : M1, u aux 6 sondes, "
            "t ∈ [1950, 2000], tendance retirée", size=11, color=GREY)
r2 = card(s, 8.95, 1.25, 3.85, 1.45, "M2 : stationnaire", "l'oscillation s'éteint ; rien au-dessus de l'arrondi après "
          "t ≈ 700", badge_label="M2", badge_fill=M2C, size=13, head_size=15)
r1 = card(s, 8.95, 2.85, 3.85, 1.45, "M1 : un 2ᵉ mode", "naît vers t ≈ 600, croît, puis sature vers t ≈ 1450",
          badge_label="M1", badge_fill=M1C, size=13, head_size=15)
tt = box(s, 8.95, 4.45, 3.85, 1.35, fill=RED, anchor="m",
         paras=[[("T = 2,283", {"size": 32, "bold": True})],
                [("amplitude constante de 1450 à 2000", {"size": 13})]], color=WHITE)
anim.apply(s, [
    {"trigger": "auto", "items": [(reg.shape_id, "wipe_l", 0, 1200, {"bld": "pic"})]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*r2))]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*r1))]},
    {"trigger": "click", "items": [(prb.shape_id, "wipe_l", 0, 1000, {"bld": "pic"}), (pcap.shape_id, "fade", 400, 400),
                                   (tt.shape_id, "zoom", 600, 500)]},
])
notes(s, "Régime mesuré sans FFT : sur des fenêtres de 50, on retire la tendance par une parabole, on garde un maximum "
         "par lobe ; période = écart moyen des maxima ; taux σ = pente du log de l'amplitude. M2 : l'oscillation de "
         "t = 300 (période ≈ 5) s'éteint, plus rien au-dessus du bruit d'arrondi après t ≈ 700, jusqu'à 2000. M1 : la "
         "première oscillation s'éteint aussi, mais vers t ≈ 600 un deuxième mode, de période 2,28, croît (amplitude "
         "doublée en ~80) puis sature vers 1450. De 1450 à 2000 : amplitude constante, T = 2,283, la même sur K et les "
         "6 sondes : un seul mode, global. À t = 300, tout semblait amorti : il fallait des temps longs. Sur la même "
         "grille, les deux méthodes ne donnent pas le même régime.")

# =============================================================================================
# 24. Zigzags
s = content_slide("C · Physique ou numérique ? Les zigzags sous le couvercle")
RESERVE.append(s)
lr = pic(s, IMG_C / "lid_rows.png", 0.35, 1.25, h=4.85)
lcap = text(s, 0.35, 6.12, 7.7, 0.4, "M1 N = 128 (t = 2000), M1 N = 256, M2 N = 256 (t = 300) · u sur les rangées 1, 2, 4 · "
            "droite : u(t) − u(t − 1)", size=11, color=GREY)
z = [("!", RED, "Zigzags nœud à nœud", "défaut du centré : Reynolds de maille 78 (N = 128) → 39 (N = 256)"),
     ("✗", BORD, "Pas la source de l'oscillation", "ils existent aussi dans l'état stationnaire de M2"),
     ("→", TEAL, "L'écoulement bouge ailleurs", "paroi gauche, paroi du bas, coin haut gauche (cartes de droite)")]
z_sh = [card(s, 8.3, 1.3 + i * 1.72, 4.5, 1.55, h_, b_, badge_label=bl, badge_fill=bf, size=13, head_size=15)
        for i, (bl, bf, h_, b_) in enumerate(z)]
anim.apply(s, [
    {"trigger": "auto", "items": [(lr.shape_id, "fade", 0, 800, {"bld": "pic"}), (lcap.shape_id, "fade", 300, 400)]},
] + [{"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*cd_))]} for cd_ in z_sh])
notes(s, "Premier contrôle : u sur les premières rangées sous le couvercle. Près du coin droit, des zigzags nœud à nœud, "
         "jusqu'à ± 0,2 sur la première rangée : c'est le défaut connu du schéma centré quand le Reynolds de maille "
         "Uh/ν dépasse 2 (78 à N = 128). Ils diminuent à N = 256 (39), surtout pour M2. Ils sont identiques à Δt/2 : "
         "origine spatiale. Mais ils ne sont pas la source de l'oscillation : M2, stationnaire, en a aussi ; et la carte "
         "de u(t) − u(t − 1) montre que l'écoulement bouge le long de la paroi gauche, de la paroi du bas et au coin "
         "haut gauche, pour les deux méthodes et les deux grilles.")

# =============================================================================================
# 25. Structure de l'oscillation
s = content_slide("C · La structure de l'oscillation")
RESERVE.append(s)
vo = pic(s, IMG_C / "vorticity.png", 0.35, 1.25, h=4.3)
vcap = text(s, 0.35, 5.55, 9.6, 0.35, "Haut : M1 N = 128 en cycle limite · bas : M2 N = 256 (t ≈ 300) · "
            "gauche : vorticité moyenne ω̄ ; ensuite ω − ω̄ à 4 instants", size=11, color=GREY)
v1 = card(s, 10.15, 1.3, 2.65, 2.0, "Paroi gauche", "paquets depuis le coin haut gauche, bras en spirale (M1)", size=13, head_size=14)
v2 = card(s, 10.15, 3.5, 2.65, 2.0, "M2, N = 256", "même structure",
          size=13, head_size=14)
vb = box(s, 0.35, 5.95, 12.45, 0.5, fill=BORD, anchor="m",
         paras=[[("Un mode organisé dans la couche de cisaillement, pas aux zigzags du coin droit", {})]],
         size=16, color=WHITE, bold=True)
anim.apply(s, [
    {"trigger": "auto", "items": [(vo.shape_id, "wipe_l", 0, 1200, {"bld": "pic"}), (vcap.shape_id, "fade", 600, 400)]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*v1))]},
    {"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*v2))]},
    {"trigger": "click", "items": [(vb.shape_id, "wipe_l", 0, 700)]},
])
notes(s, "Vorticité moyenne : tourbillon principal à vorticité presque uniforme, entouré d'une couche de cisaillement. "
         "La fluctuation ω − ω̄, à 4 instants, est organisée : des paquets descendent le long de la paroi gauche depuis "
         "le coin haut gauche, avec des bras en spirale vers le cœur pour M1. M2 à N = 256 montre le même type de "
         "structure aux mêmes endroits : quand le maillage est assez fin, les deux méthodes voient la même instabilité. "
         "Échelle de couleur bornée : ω a des pics en 1/h aux coins du couvercle.")

# =============================================================================================
# 26. Effet du maillage
s = content_slide("C · Effet du maillage : M1 et M2 se rapprochent à N = 256")
gcap = text(s, 0.45, 1.3, 12.4, 0.4, "Écart relatif entre M1 et M2 sur l'énergie cinétique K, à t = 300",
            size=15, color=GREY, align="c")
mesh_cols = []
for i, (lab, pct, k1, k2) in enumerate([("N = 128", "46 %", "4,36", "2,34"), ("N = 256", "13 %", "4,18", "3,63")]):
    x = 1.2 + i * 6.25
    mesh_cols.append((
        text(s, x, 1.85, 4.7, 0.45, lab, size=20, color=BORD, bold=True, align="c"),
        text(s, x, 2.3, 4.7, 1.15, [[(pct, {"size": 60, "bold": True, "color": RED})]], align="c", anchor="m"),
        text(s, x, 3.5, 4.7, 0.75, [[("M1 : K = " + k1 + "·10", {"color": M1C, "bold": True}), sup("−2", color=M1C)],
                                    [("M2 : K = " + k2 + "·10", {"color": M2C, "bold": True}), sup("−2", color=M2C)]],
             size=15, align="c", spacing=2)))
mesh_arrow = arrow(s, 6.45, 2.65, 0.45, 0.55, color=LILAC)
m_sh = [card(s, 0.45 + i * 6.25, 4.75, 6.05, 1.65, h_, b_, badge_label=bl, badge_fill=bf)
        for i, (bl, bf, h_, b_) in enumerate([
            ("M2", M2C, "M2 rejoint M1 en raffinant",
             "K de M2 : +55 % ; K de M1 : −4 % ⇒ le désaccord à N = 128 venait surtout de la résolution (Thom, Partie B)"),
            ("!", RED, "Aller plus loin ?", "N = 256 jusqu'à t ≳ 1500 : 4 à 8 jours par cas")])]
anim.apply(s, [
    {"trigger": "auto", "items": [(gcap.shape_id, "fade", 0, 400)] +
        [(x.shape_id, "zoom" if j == 1 else "fade", 200 + 900 * i + 150 * j, 500)
         for i, col in enumerate(mesh_cols) for j, x in enumerate(col)] + [(mesh_arrow.shape_id, "wipe_l", 800, 400)]},
] + [{"trigger": "click", "items": [(x, "rise", 70 * j, 500) for j, x in enumerate(ids(*cd_))]} for cd_ in m_sh])
notes(s, "À N = 256, jusqu'à t = 300 seulement (19 h pour M1, 38 h pour M2). On compare l'énergie cinétique K des deux "
         "méthodes : à N = 128, K de M2 est 46 % plus faible que celui de M1 ; à N = 256, l'écart tombe à 13 %. C'est "
         "surtout M2 qui bouge (K passe de 2,34e-2 à 3,63e-2), M1 change peu (4,36e-2 à 4,18e-2). Le désaccord à "
         "N = 128 venait donc surtout du manque de résolution, en particulier de la formule de Thom. Aucun régime n'est "
         "établi à t = 300 ; pour connaître le régime final à N = 256, il faudrait t ≳ 1500 : 4 à 8 jours de calcul par "
         "cas.")

# =============================================================================================
# 20. Choix et coût
s = content_slide("C · Reynolds maximal atteint : 10 000, et pourquoi on s'arrête là")
stats = [("10 000", [[("au-dessus de tous les Re", {}), sub("c")], "publiés (7400 à 8050)"]),
         ("11", "calculs, ≈ 95 h au total\nun cœur par cas"),
         ("38 h", "pour M2, N = 256,\njusqu'à t = 300 seulement")]
st_shapes = []
for i, (num, lab) in enumerate(stats):
    x = 0.5 + i * 4.15
    a_ = text(s, x, 1.55, 3.95, 0.95, [[(num, {"size": 44, "bold": True, "color": RED})]], align="c", anchor="b")
    b_ = text(s, x, 2.55, 3.95, 0.8, lab if isinstance(lab, list) else lab.split("\n"), size=15, color=DARK,
              align="c", spacing=0)
    st_shapes.append((a_, b_))
roles = [("Calcul principal", "M1 et M2, N = 128", BORD), ("Erreur en temps", "M2 avec Δt/2", LILAC),
         ("Contre-exemple", "advection upwind", TEAL), ("Maillage", "N = 256, t ≤ 300", M2C),
         ("Temps long", "N = 128, t ≤ 1000 et 2000", RED)]
role_lbl = text(s, 0.5, 4.0, 12, 0.35, "Les 11 calculs, par rôle (départ du repos, Euler explicite, Δt = 0,8 × limite)",
                size=14, color=GREY, bold=True)
role_sh = []
for i, (h_, b_, col) in enumerate(roles):
    role_sh.append(box(s, 0.5 + i * 2.48, 4.45, 2.3, 1.1, fill=WHITE, line=col, lw=2,
                       paras=[[(h_, {"bold": True, "size": 15, "color": col})], [(b_, {"size": 13, "color": DARK})]]))
anim.apply(s, [
    {"trigger": "auto", "items": [(x, k, 250 * i + 150 * j, 500) for i, pr in enumerate(st_shapes)
                                  for j, (x, k) in enumerate(zip(ids(*pr), ("zoom", "fade")))]},
    {"trigger": "click", "items": [(role_lbl.shape_id, "fade", 0, 400)] +
        [(x.shape_id, "rise", 150 + 150 * i, 450) for i, x in enumerate(role_sh)]},
])
notes(s, "Re = 10 000 : au-dessus de toutes les valeurs publiées de Re_c (7400 à 8050), et des profils de référence "
         "existent chez Ghia (257²) et Erturk (601²). Avec l'advection centrée, Δt ≤ 2ν ne dépend pas de N : 1,9 million "
         "de pas pour t = 300, à N = 128 comme à 256. 11 calculs, environ 95 h sur un cœur chacun, jusqu'à 4 en parallèle ; "
         "38 h pour M2 à N = 256. Plus haut : la couche limite fait Re^-1/2 = 0,01, soit 1,3 maille à N = 128 ; il faut "
         "N ∝ √Re et Δt ∝ 1/Re, donc un coût au moins en Re² : Re = 20 000 coûterait 4 fois plus. Les cas longs repartent "
         "du repos et redonnent exactement les cas courts : calculs reproductibles.")

# =============================================================================================
# 28. Bilan C
s = content_slide("Bilan de la Partie C")
RESERVE.append(s)
colsC = [("✓", TEAL, "Ce qu'on peut affirmer",
          ["Δt négligeable, calculs reproductibles", "upwind : Re effectif ≈ 410, stationnaire",
           "temps longs : t ≈ 1000 à 1450", "M1, N = 128 : cycle limite, T = 2,283",
           "mode issu de la paroi gauche, pas des zigzags"]),
         ("?", RED, "Ce qu'on ne peut pas affirmer",
          ["que ce cycle soit physique (M2 stationnaire)",
           "la période : non convergée en N, sans référence",
           "le régime final à N = 256 : 4 à 8 jours par cas"])]
colC_sh = []
for i, (sym, colr, head, items) in enumerate(colsC):
    x = 0.5 + i * 6.25
    bg_ = box(s, x, 1.35, 6.05, 3.95, fill=TINT)
    bd = badge(s, x + 0.25, 1.55, 0.75, sym, fill=colr, size=24)
    hd = text(s, x + 1.15, 1.6, 4.7, 0.6, head, size=19, color=BORD, bold=True, anchor="m")
    bl = text(s, x + 0.35, 2.45, 5.5, 2.8, [[("• " + it, {})] for it in items], size=15, color=DARK, spacing=6)
    colC_sh.append((bg_, bd, hd, bl))
endC = box(s, 0.5, 5.55, 12.3, 0.9, fill=BORD, anchor="m",
           paras=[[("Perte de stationnarité obtenue avec M1, ", {"bold": True}),
                   ("mais pas démontrée physique : il faudrait N = 256 jusqu'à t ≳ 1500", {})]],
           size=17, color=WHITE)
anim.apply(s, [
    {"trigger": "auto", "items": [(x, ["fade", "zoom", "fade", "fade"][j], 350 * i + 120 * j, 500)
                                  for i, c in enumerate(colC_sh) for j, x in enumerate(ids(*c))]},
    {"trigger": "click", "items": [(endC.shape_id, "wipe_l", 0, 800)]},
])
notes(s, "Ce qu'on peut affirmer : calculs stables et reproductibles, erreur en temps négligeable ; l'upwind tue "
         "l'instabilité, comme le prévoit l'équation modifiée ; partir du repos impose des temps très longs ; M1 à N = 128 "
         "perd sa stationnarité et atteint un cycle limite de période 2,283 ; l'oscillation vient de la couche de "
         "cisaillement le long de la paroi gauche, pas des zigzags. Ce qu'on ne peut pas affirmer : qu'il est physique "
         "(arguments pour : mode global, croissance puis saturation, structure dans la couche de cisaillement ; contre : "
         "M2 stationnaire sur la même grille, période qui change avec N) ; la période physique ; le régime final à "
         "N = 256. Points non expliqués : le cœur de M2 upwind presque au repos, l'écart des périodes à N = 256. "
         "RK3 n'était pas nécessaire : l'erreur en temps est négligeable.")

# =============================================================================================
# Bilan général : établi / à prendre avec précaution (consigne : « posture d'ingénieur »)
s = content_slide("Bilan : ce qui est établi, ce qui demande de la prudence")
colsF = [("✓", TEAL, "Établi sans ambiguïté",
          ["Poisson d'ordre 2 ; M1 ≈ M2 ≈ Ghia à Re = 100",
           "Re = 100 : convergence en maillage, N = 128 suffit",
           "Re ≤ 5000 : M1 à 0,02 de Ghia, 0,005 d'Erturk",
           [("P ∝ Re", {}), sup("−1/2"), (" (pentes locales → −0,54)", {})],
           [("Re = 10⁴ : Δt négligeable ; upwind ⇒ Re", {}), sub("eff"), (" ≈ 410", {})]]),
         ("!", RED, "À prendre avec précaution",
          ["P non convergé en maillage (coins) : comparé à N fixé",
           "M1 : ordre ≈ 1 en N (son état dépend de Δt)",
           "M2 + Thom exige N ≳ 2√Re (sinon fausse solution)",
           "cycle limite de M1 à Re = 10⁴ : pas prouvé physique"])]
colF_sh = []
for i, (sym, colr, head, items) in enumerate(colsF):
    x = 0.5 + i * 6.25
    bg_ = box(s, x, 1.3, 6.05, 4.15, fill=TINT)
    bd = badge(s, x + 0.25, 1.5, 0.75, sym, fill=colr, size=24)
    hd = text(s, x + 1.15, 1.55, 4.7, 0.6, head, size=19, color=BORD, bold=True, anchor="m")
    paras_ = [[("• ", {})] + ([(it, {})] if isinstance(it, str) else it) for it in items]
    bl = text(s, x + 0.35, 2.4, 5.55, 3.0, paras_, size=15, color=DARK, spacing=10)
    colF_sh.append((bg_, bd, hd, bl))
endF = box(s, 0.5, 5.65, 12.3, 0.8, fill=BORD, anchor="m",
           paras=[[("Re maximal atteint : 10 000 > Re", {"bold": True}), sub("c", bold=True),
                   ("  ·  au-delà : coût ≳ Re² et couche limite ≈ 1 maille à N = 128", {})]],
           size=17, color=WHITE)
anim.apply(s, [
    {"trigger": "auto", "items": [(x, ["fade", "zoom", "fade", "fade"][j], 350 * i + 120 * j, 500)
                                  for i, c in enumerate(colF_sh) for j, x in enumerate(ids(*c))]},
    {"trigger": "click", "items": [(endF.shape_id, "wipe_l", 0, 800)]},
])
notes(s, "Ce qui est établi : les briques sont vérifiées (Poisson d'ordre 2), les deux méthodes convergent vers la même "
         "solution que Ghia à Re = 100, et la grille est justifiée par une étude de convergence. Jusqu'à Re = 5000, M1 "
         "reste à 0,02 de Ghia et à 0,005 d'Erturk, et P suit la loi en Re^-1/2 de la couche limite. À Re = 10 000, "
         "l'erreur en temps est négligeable et l'upwind tue l'instabilité, comme le prévoit l'équation modifiée. "
         "À prendre avec précaution : P n'est pas convergé en maillage à cause des coins ; M1 ne montre que l'ordre 1 "
         "en N parce que son état dépend de Δt ; M2 avec Thom demande N ≳ 2√Re ; et le cycle limite de M1 à "
         "Re = 10 000 n'est pas démontré physique. Re maximal : 10 000 ; on s'arrête pour le coût (≳ Re²) et la "
         "résolution de la couche limite.")

# =============================================================================================
# Fin
ring_slide(["Merci !"], ["Questions ?"], "Questions : voir la section « À savoir pour les questions » de "
           "Doc/oral_parties_A_B.pdf. Les annexes (diapositives de réserve, puis codes épurés) suivent.")

# =============================================================================================
# Annexes : diapositives de réserve (déplacées ici à la fin), puis codes épurés de cavity/
annex = section_slide("Annexes", "Diapositives de réserve pour les questions, puis les codes",
                      ["Méthodes", "Partie A", "Partie B", "Partie C", "Codes épurés"],
                      "Annexes : diapositives retirées de l'exposé de 10 minutes, gardées pour les questions.")
section_slide("Codes", "cavity/ sans commentaires ni docstrings · numéros de ligne des fichiers d'origine",
              ["common.py", "projection.py (M1)", "psi_omega.py (M2)"],
              "Code tel qu'il est dans cavity/, seulement débarrassé des commentaires et des docstrings. Les "
              "numéros à gauche sont ceux des vrais fichiers : on retrouve la ligne pendant les questions.")

CODE_FONT, CODE_LINES = "Consolas", 30


def code_slide(fname, page, k, n, prev_name):
    """Une page de code : numéros d'origine dans la gouttière, coloration syntaxique (code_annex)."""
    found = code_annex.names(page)
    cont = page[0][1][:1].isspace()                # la page commence au milieu d'une fonction
    topic = ", ".join(([f"{prev_name} (suite)"] if cont else []) + found)
    s = content_slide(f"{fname}  ({k}/{n}) · {topic}")
    for r in s.shapes.title.text_frame.paragraphs[0].runs:
        r.font.size = Pt(22)
    box(s, 0.4, 1.22, 12.53, 5.6, fill="F8F6FA", line="E2DAEA", lw=1, radius=0.02)
    box(s, 0.4, 1.22, 0.66, 5.6, fill="EEE8F3", shape=MSO_SHAPE.RECTANGLE)
    nums = s.shapes.add_textbox(Inches(0.42), Inches(1.32), Inches(0.56), Inches(5.4)).text_frame
    code = s.shapes.add_textbox(Inches(1.2), Inches(1.32), Inches(11.6), Inches(5.4)).text_frame
    for tf in (nums, code):
        tf.word_wrap = False
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    for i, ((lineno, _), runs) in enumerate(zip(page, code_annex.highlight(page))):
        for tf, rr, align in ((nums, [(str(lineno) if lineno else " ", "8C8C8C", False)], PP_ALIGN.RIGHT),
                              (code, runs or [(" ", DARK, False)], PP_ALIGN.LEFT)):
            para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            para.alignment = align
            para.line_spacing = Pt(12.5)
            para.space_after = para.space_before = Pt(0)
            for t, col, bold in rr:
                run = para.add_run()
                run.text = t
                run.font.name = CODE_FONT
                run.font.size = Pt(10 if tf is nums else 10.5)
                run.font.color.rgb = rgb(col)
                run.font.bold = bold
    notes(s, f"cavity/{fname}, lignes {page[0][0]} à {page[-1][0]} du fichier d'origine.")
    return (found or [prev_name])[-1]


for fname in ("common.py", "projection.py", "psi_omega.py"):
    pgs = code_annex.pages(code_annex.strip_source(CAVITY / fname), CODE_LINES)
    last = "imports"
    for k, pg in enumerate(pgs, start=1):
        last = code_slide(fname, pg, k, len(pgs), last)

# réserve : juste après l'intercalaire « Annexes », dans leur ordre de création
_slides = list(prs.slides)
_ids = list(prs.slides._sldIdLst)
_anchor = _ids[_slides.index(annex)]
for sl in reversed(RESERVE):
    el = _ids[_slides.index(sl)]
    prs.slides._sldIdLst.remove(el)
    _anchor.addnext(el)

SLDNUM = ('<p:sp xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" '
          'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><p:nvSpPr><p:cNvPr id="{id}" '
          'name="Numéro de diapositive"/><p:cNvSpPr><a:spLocks noGrp="1"/></p:cNvSpPr><p:nvPr><p:ph type="sldNum" '
          'sz="quarter" idx="12"/></p:nvPr></p:nvSpPr><p:spPr/><p:txBody><a:bodyPr/><a:lstStyle/><a:p>'
          '<a:fld id="{{52338FEE-DEA1-0B41-B2EF-9F30B23FA466}}" type="slidenum"><a:rPr lang="fr-FR"/><a:t>{n}</a:t>'
          '</a:fld></a:p></p:txBody></p:sp>')
for n, sl in enumerate(prs.slides, start=1):
    if sl.slide_layout.name in ("Titre seul", "Titre de section"):
        new_id = max(sh.shape_id for sh in sl.shapes) + 1
        sl.shapes._spTree.append(etree.fromstring(SLDNUM.format(id=new_id, n=n)))

prs.save(OUT)
print("écrit :", OUT, "—", len(prs.slides), "diapositives")
