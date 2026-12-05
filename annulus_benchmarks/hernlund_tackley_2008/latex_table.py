"""LaTeX table (Portuguese) of summary.csv for the report: python latex_table.py summary.csv out.tex"""
import csv
import math
import sys

SETUP = {"A": "basal, $\\eta$ const.", "B": "basal, $\\eta(T)$", "C": "interno, $\\eta$ const.", "D": "interno, $\\eta(T)$"}


def num(x, d=3):
    v = float(x)
    if v != v:
        return "--"
    s = f"{v:.{d}g}"
    if "e" in s:
        s = f"{v:.0f}"
    return s.replace(".", "{,}")


def cell(r, key, pp):
    return "--" if r is None else f"{num(r[key])} ({num(r[pp], 2)})"


rows = list(csv.DictReader(open(sys.argv[1])))
by = {}
for r in rows:
    by.setdefault(r["case"], {})[r["code"]] = r
out = ["\\begin{tabular}{@{}l l c c c l c c c c c c c c@{}}", "\\toprule",
       "& & & & & & \\multicolumn{4}{c}{Nu ou $\\langle T\\rangle$} & \\multicolumn{4}{c}{$v_\\text{rms}$}\\\\",
       "\\cmidrule(lr){7-10}\\cmidrule(l){11-14}",
       "Caso & Montagem & $Ra$ & Malha & $t$ & & C++ & Julia & H\\&T cil. & H\\&T 3D & C++ & Julia & H\\&T cil. & H\\&T 3D\\\\",
       "\\midrule"]
for case in sorted(by):
    c, j = by[case].get("cpp"), by[case].get("jl")
    r = c or j
    q = "Nu" if r["quantity"] == "Nu" else "$\\langle T\\rangle$"
    out.append(f"{case} & {SETUP[case[0]]} & $10^{{{round(math.log10(float(r['Ra'])))}}}$ & ${r['mesh'].replace('x', '\\times')}$ & "
               f"{num(r['t_final'], 2)} & {q} & {cell(c, 'mean', 'pk_pk')} & {cell(j, 'mean', 'pk_pk')} & "
               f"{num(r['paper_scaled_cyl'])} ({num(r['paper_pk_pk'], 2)}) & {num(r['paper_3D'])} & "
               f"{cell(c, 'v_rms', 'v_rms_pk_pk')} & {cell(j, 'v_rms', 'v_rms_pk_pk')} & "
               f"{num(r['paper_v_rms'])} ({num(r['paper_v_rms_pk_pk'], 2)}) & {num(r['paper_v_rms_3D'])}\\\\")
out += ["\\bottomrule", "\\end{tabular}"]
open(sys.argv[2], "w").write("\n".join(out) + "\n")
print("\n".join(out))
