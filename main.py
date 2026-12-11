#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
SMILES -> ChemDraw (CDXML) 结构图生成工具

输入：
  1) 编号 + SMILES 文本（任意格式，自动解析）
  2) 模板 .mol 文件（ChemDraw 另存，画 1-3 个代表结构）
输出：
  structures.cdxml（ACS Document 1996 样式，带编号）
"""

import os
import re
import sys
import traceback
from math import ceil, hypot
from statistics import median

import tkinter as tk
from tkinter import filedialog, messagebox, scrolledtext, ttk

from rdkit import Chem, RDLogger
from rdkit.Chem import rdDepictor, rdFMCS
from rdkit.Geometry import Point2D, Point3D

RDLogger.DisableLog("rdApp.*")

# ============================ 参数 ============================
MIN_ATOMS          = 3        # 少于此原子数不当作 SMILES
MIN_TEMPLATE_ATOMS = 6        # 小于此原子数的模板片段忽略
MAX_TEMPLATES      = 3        # 模板数量上限

BOND_LEN_PT = 14.40           # ACS 1996 键长（点）
UNIT_BOND   = 1.5             # 分子坐标单位下的标准键长
SCALE       = BOND_LEN_PT / UNIT_BOND

PAGE_W_PT = 8.5 * 72 * 3      # 画布宽度：3 页
PAGE_H_PT = 11 * 72
MARGIN_PT = 40.0
GAP_X     = 2.5               # 结构水平间隙（分子坐标单位）
GAP_Y     = 4.0               # 行间垂直间隙
LABEL_H   = 18 / SCALE
LABEL_GAP = 22.0              # 编号距结构底部（点）
FONT_SIZE = 10
EXPAND    = 3                 # 核心锚定向外扩展层数


# ====================== 预处理：解析文本 ======================
def _clean_line(line):
    s = line.strip()
    if not s or s.startswith("```"):
        return ""
    if s.startswith("|"):
        s = s.strip("|").replace("|", "\t")
    if re.fullmatch(r"[\s\-:|+=_]+", s):
        return ""
    s = re.sub(r"^\s*(?:[-*\u2022\u00b7>+]+\s*)+", "", s)
    s = re.sub(r"^\s*\(?\d+\s*[\.\)\u3001]\s+", "", s)
    return s.strip()


def _try_smiles(tok):
    for cand in (tok,
                 tok.strip("`\"'"),
                 tok.strip("`\"'(),;:[]"),
                 tok.strip("`\"'(),;:[]").strip()):
        if len(cand) < 2:
            continue
        m = Chem.MolFromSmiles(cand)
        if m is not None and m.GetNumAtoms() >= MIN_ATOMS:
            return cand, m
    return None, None


def _parse_line(line):
    s = _clean_line(line)
    if not s:
        return None
    toks = [t for t in re.split(r"[\t,;|\uff0c\uff1b\u3001]+|\s+", s) if t]
    if not toks:
        return None

    best, n = None, len(toks)
    for i in range(n):
        for j in range(i + 1, n + 1):
            smi, m = _try_smiles("".join(toks[i:j]))
            if m is None:
                continue
            cand = (m.GetNumAtoms(), -(j - i), i, j, smi)
            if best is None or cand > best:
                best = cand
    if best is None:
        return ("__FAIL__", s)

    _, _, i, j, smi = best
    rest = toks[:i] + toks[j:]
    name = " ".join(t.strip("`\"'(),;:") for t in rest).strip()
    return (name, smi)


def parse_text(text):
    """返回 (data, failed)，data 为 [(编号, SMILES), ...]"""
    out, failed, seen, auto = [], [], {}, 0
    for line in text.splitlines():
        r = _parse_line(line)
        if r is None:
            continue
        name, smi = r
        if name == "__FAIL__":
            failed.append(smi)
            continue
        if not name:
            auto += 1
            name = "Cpd-%d" % auto
        if name in seen:
            seen[name] += 1
            name = "%s_%d" % (name, seen[name])
        else:
            seen[name] = 0
        out.append((name, smi))
    return out, failed


# ==================== 预处理：读取模板文件 ====================
def _v3000_to_v2000(path):
    """ChemDraw 的 V3000 molfile 转 V2000；本就是 V2000 返回 None"""
    with open(path, encoding="utf-8", errors="ignore") as f:
        txt = f.read().replace("\r\n", "\n")
    if "V3000" not in txt:
        return None

    atoms, bonds, mode = {}, [], None
    for L in txt.split("\n"):
        s = L.strip()
        if s.startswith("M  V30 BEGIN ATOM"):
            mode = "A"; continue
        if s.startswith("M  V30 END ATOM"):
            mode = None; continue
        if s.startswith("M  V30 BEGIN BOND"):
            mode = "B"; continue
        if s.startswith("M  V30 END BOND"):
            mode = None; continue
        if mode == "A" and s.startswith("M  V30 "):
            p = s[7:].split()
            atoms[int(p[0])] = p[1:]
        if mode == "B" and s.startswith("M  V30 "):
            bonds.append(s[7:].split())

    def cfg(extra):
        for e in extra:
            if e.upper().startswith("CFG="):
                return {"1": 1, "2": 4, "3": 6}.get(e.split("=")[1], 0)
        return 0

    idx = sorted(atoms)
    remap = {o: n for n, o in enumerate(idx, 1)}
    out = ["converted", "  tool  2D", ""]
    out.append("%3d%3d  0  0  1  0  0  0  0  0999 V2000" % (len(idx), len(bonds)))
    for o in idx:
        a = atoms[o]
        out.append("%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0"
                   % (float(a[1]), float(a[2]), float(a[3]), a[0]))
    for b in bonds:
        out.append("%3d%3d%3d%3d  0  0  0"
                   % (remap[int(b[2])], remap[int(b[3])], int(b[1]), cfg(b[4:])))
    out.append("M  END")

    dst = os.path.join(os.path.dirname(path) or ".", "_converted_template.mol")
    with open(dst, "w") as f:
        f.write("\n".join(out) + "\n")
    return dst


def load_templates(path, log=print):
    """读取一个 .mol，按连通性拆成多个独立模板"""
    conv = _v3000_to_v2000(path)
    use = conv or path
    whole = Chem.MolFromMolFile(use, sanitize=False)
    if whole is None:
        raise ValueError("模板读取失败，请确认是 MDL Molfile (.mol)")
    try:
        Chem.SanitizeMol(whole)
    except Exception as e:
        log("提示：模板结构校验有警告，继续处理 — %s" % e)

    log("模板文件共 %d 原子" % whole.GetNumAtoms())
    frags = Chem.GetMolFrags(whole, asMols=True, sanitizeFrags=False)

    templates = []
    for i, f in enumerate(frags, 1):
        if f.GetNumAtoms() < MIN_TEMPLATE_ATOMS:
            log("  片段 %d：%d 原子，太小，忽略" % (i, f.GetNumAtoms()))
            continue
        try:
            Chem.SanitizeMol(f)
        except Exception:
            pass
        name = "T%d" % (len(templates) + 1)
        f.SetProp("_Name", name)
        templates.append(f)
        log("  片段 %d -> 模板 %s：%d 原子" % (i, name, f.GetNumAtoms()))

    if not templates:
        raise ValueError("没有找到可用的模板片段")
    if len(templates) > MAX_TEMPLATES:
        raise ValueError(
            "检测到 %d 个模板，超过上限 %d 个。\n"
            "请在 ChemDraw 中只保留最多 %d 个代表性结构后重新保存。"
            % (len(templates), MAX_TEMPLATES, MAX_TEMPLATES))

    if conv and os.path.exists(conv):
        try:
            os.remove(conv)
        except OSError:
            pass
    return templates


# ======================= 步骤 1：生成结构 =======================
def build_mols(data, log=print):
    rdDepictor.SetPreferCoordGen(True)
    mols = []
    for name, smi in data:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            log("解析失败：%s  %s" % (name, smi))
            continue
        rdDepictor.Compute2DCoords(m)
        m.SetProp("_Name", name)
        mols.append(m)
    log("成功生成结构 %d 个" % len(mols))
    return mols


# ==================== 步骤 2：对齐 + 排版 ====================
def _bounds(m):
    xy = m.GetConformer().GetPositions()[:, :2]
    return xy[:, 0].min(), xy[:, 0].max(), xy[:, 1].min(), xy[:, 1].max()


def _shift(m, dx, dy):
    conf = m.GetConformer()
    for i in range(m.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(p.x + dx, p.y + dy, 0))


def _normalized_template(source):
    t = Chem.Mol(source)
    if source.HasProp("_Name"):
        t.SetProp("_Name", source.GetProp("_Name"))
    conf = t.GetConformer()
    pts = conf.GetPositions()

    lengths = []
    for b in t.GetBonds():
        a, c = pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]
        d = hypot(a[0] - c[0], a[1] - c[1])
        if d > 0:
            lengths.append(d)
    if not lengths:
        raise ValueError("%s 没有可用的模板键长" % t.GetProp("_Name"))

    k = UNIT_BOND / median(lengths)
    x0, y0 = pts[0, :2]
    for i, (x, y, _) in enumerate(pts):
        conf.SetAtomPosition(i, Point3D((x - x0) * k, (y - y0) * k, 0))
    return t


def _core_indices(t, expand=EXPAND, log=print):
    """最大连通环系，再向外扩展若干层"""
    ring_atoms = {a.GetIdx() for a in t.GetAtoms() if a.IsInRing()}
    if not ring_atoms:
        core = set(range(t.GetNumAtoms()))
    else:
        cuts = [b.GetIdx() for b in t.GetBonds() if not b.IsInRing()]
        sep = Chem.FragmentOnBonds(t, cuts, addDummies=False) if cuts else t
        systems = [set(part) & ring_atoms for part in Chem.GetMolFrags(sep)]
        core = max(systems, key=len, default=set())
        for _ in range(expand):
            nbrs = set()
            for idx in core:
                for a in t.GetAtomWithIdx(idx).GetNeighbors():
                    nbrs.add(a.GetIdx())
            core |= nbrs

    if core:
        log("模板 %s：%d 原子，锚定 %d 原子"
            % (t.GetProp("_Name"), t.GetNumAtoms(), len(core)))
    return core


def _template_match(m, t):
    full = m.GetSubstructMatch(t)
    if full:
        return (len(full), t.GetNumBonds(), True), dict(enumerate(full))

    mcs = rdFMCS.FindMCS([m, t], ringMatchesRingOnly=True,
                         completeRingsOnly=True, timeout=15)
    if not mcs.numBonds:
        return None
    q = Chem.MolFromSmarts(mcs.smartsString)
    if q is None:
        return None
    t_hit, m_hit = t.GetSubstructMatch(q), m.GetSubstructMatch(q)
    if not t_hit or not m_hit:
        return None
    return (len(m_hit), mcs.numBonds, False), dict(zip(t_hit, m_hit))


def align_and_layout(mols, templates, log=print):
    refs = [_normalized_template(t) for t in templates]
    ref_cores = [(t, _core_indices(t, log=log)) for t in refs]
    log("")

    aligned, usage = [], {}
    for i, src in enumerate(mols, start=1):
        if src is None or not src.GetNumAtoms():
            continue
        m = Chem.Mol(src)
        name = m.GetProp("_Name").strip() if m.HasProp("_Name") else ""
        name = name or ("Cpd-%d" % i)
        m.SetProp("_Name", name)

        cands = []
        for t, core in ref_cores:
            match = _template_match(m, t)
            if match is None:
                continue
            score, mapping = match
            if len(core) < 2 or not core.issubset(mapping):
                continue
            cands.append((score, t, core, mapping))
        cands.sort(key=lambda c: c[0], reverse=True)

        placed = False
        for score, t, core, mapping in cands:
            tname = t.GetProp("_Name")
            conf = t.GetConformer()
            anchors = {mapping[ti]: Point2D(conf.GetAtomPosition(ti).x,
                                            conf.GetAtomPosition(ti).y)
                       for ti in sorted(core)}
            trial = Chem.Mol(m)
            try:
                rdDepictor.Compute2DCoords(trial, canonOrient=False,
                                           coordMap=anchors,
                                           bondLength=UNIT_BOND,
                                           forceRDKit=True)
            except (RuntimeError, ValueError) as err:
                log("  %s | %s：对齐失败，%s" % (name, tname, err))
                continue
            m = trial
            usage[tname] = usage.get(tname, 0) + 1
            log("%-10s -> %s：匹配 %d 原子" % (name, tname, score[0]))
            placed = True
            break

        if not placed:
            rdDepictor.Compute2DCoords(m, bondLength=UNIT_BOND, forceRDKit=True)
            log("%-10s -> 无可锚定的模板，自动布局" % name)

        aligned.append(m)

    if not aligned:
        raise ValueError("没有可排版的分子")

    log("\n模板使用统计：%s" % usage)

    # 分行
    row_width_limit = (PAGE_W_PT - 2 * MARGIN_PT) / SCALE
    rows, row_w = [], 0.0
    for m in aligned:
        x0, x1, _, _ = _bounds(m)
        label_w = 7 * len(m.GetProp("_Name")) / SCALE
        item_w = max(x1 - x0, label_w)
        if item_w > row_width_limit:
            raise ValueError("%s 超出画布可用宽度" % m.GetProp("_Name"))
        if not rows or row_w + GAP_X + item_w > row_width_limit:
            rows.append([m]); row_w = item_w
        else:
            rows[-1].append(m); row_w += GAP_X + item_w

    # 行内底部对齐
    row_top = 0.0
    for row in rows:
        box = [_bounds(m) for m in row]
        row_h = max(y1 - y0 for _, _, y0, y1 in box)
        row_bottom = row_top - row_h
        x = 0.0
        for m, (x0, x1, y0, _) in zip(row, box):
            nm = m.GetProp("_Name")
            w = x1 - x0
            item_w = max(w, 7 * len(nm) / SCALE)
            _shift(m, x + (item_w - w) / 2 - x0, row_bottom - y0)
            x += item_w + GAP_X
        row_top = row_bottom - LABEL_H - GAP_Y

    log("共 %d 个结构，排成 %d 行：%s"
        % (len(aligned), len(rows), [len(r) for r in rows]))
    return aligned


# ===================== 步骤 3：导出 CDXML =====================
def write_cdxml(aligned, out_path, log=print):
    mols3 = []
    for m0 in aligned:
        m = Chem.Mol(m0)
        Chem.Kekulize(m, clearAromaticFlags=True)
        Chem.WedgeMolBonds(m, m.GetConformer())
        mols3.append(m)

    lens = []
    for m in mols3:
        c = m.GetConformer()
        for b in m.GetBonds():
            p1 = c.GetAtomPosition(b.GetBeginAtomIdx())
            p2 = c.GetAtomPosition(b.GetEndAtomIdx())
            lens.append(((p1.x - p2.x) ** 2 + (p1.y - p2.y) ** 2) ** 0.5)
    lens.sort()
    scale = BOND_LEN_PT / lens[len(lens) // 2]

    allx, ally = [], []
    for m in mols3:
        c = m.GetConformer()
        for i in range(m.GetNumAtoms()):
            p = c.GetAtomPosition(i)
            allx.append(p.x); ally.append(p.y)
    minx, maxy = min(allx), max(ally)
    page_h = max(PAGE_H_PT, (maxy - min(ally)) * scale + 2 * MARGIN_PT + 40)
    h_pages = max(1, int(ceil(page_h / PAGE_H_PT)))
    page_h = h_pages * PAGE_H_PT          # 高度取整到整页，宽度固定 3 页
    log("画布：3 页宽 × %d 页高（%.0f × %.0f 点）"
        % (h_pages, PAGE_W_PT, page_h))

    def X(x): return (x - minx) * scale + MARGIN_PT
    def Y(y): return (maxy - y) * scale + MARGIN_PT

    nid, parts = 1, []
    for m in mols3:
        conf = m.GetConformer()
        idmap, nodes, bonds = {}, [], []

        for a in m.GetAtoms():
            p = conf.GetAtomPosition(a.GetIdx())
            idmap[a.GetIdx()] = nid
            el = "" if a.GetSymbol() == "C" else ' Element="%d"' % a.GetAtomicNum()
            chg = ' Charge="%d"' % a.GetFormalCharge() if a.GetFormalCharge() else ""
            nodes.append('<n id="%d" p="%.2f %.2f"%s%s/>'
                         % (nid, X(p.x), Y(p.y), el, chg))
            nid += 1

        for b in m.GetBonds():
            order = {Chem.BondType.SINGLE: 1,
                     Chem.BondType.DOUBLE: 2,
                     Chem.BondType.TRIPLE: 3}.get(b.GetBondType(), 1)
            d = b.GetBondDir()
            disp = ""
            if d == Chem.BondDir.BEGINWEDGE:
                disp = ' Display="WedgeBegin"'
            elif d == Chem.BondDir.BEGINDASH:
                disp = ' Display="WedgedHashBegin"'
            bonds.append('<b id="%d" B="%d" E="%d" Order="%d"%s/>'
                         % (nid, idmap[b.GetBeginAtomIdx()],
                            idmap[b.GetEndAtomIdx()], order, disp))
            nid += 1

        parts.append('<fragment id="%d">%s%s</fragment>'
                     % (nid, "".join(nodes), "".join(bonds)))
        nid += 1

        xs = [conf.GetAtomPosition(i).x for i in range(m.GetNumAtoms())]
        ys = [conf.GetAtomPosition(i).y for i in range(m.GetNumAtoms())]
        cx = X((min(xs) + max(xs)) / 2)
        ty = Y(min(ys)) + LABEL_GAP
        parts.append('<t id="%d" p="%.2f %.2f" Justification="Center">'
                     '<s font="3" size="%d" face="0">%s</s></t>'
                     % (nid, cx, ty, FONT_SIZE, m.GetProp("_Name")))
        nid += 1

    cdxml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">\n'
        '<CDXML CreationProgram="SMILES2CDXML" '
        'BondLength="%.2f" BondSpacing="18" LineWidth="0.60" '
        'BoldWidth="2" HashSpacing="2.50" MarginWidth="1.60" '
        'LabelFont="3" LabelSize="10" LabelFace="0" '
        'CaptionFont="3" CaptionSize="10" CaptionFace="0" '
        'PrintMargins="36 36 36 36">\n'
        '<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>\n'
        '<page HeightPages="%d" WidthPages="3" Width="%.0f" Height="%.0f" '
        'BoundingBox="0 0 %.0f %.0f">\n%s\n</page>\n</CDXML>\n'
        % (BOND_LEN_PT, h_pages, PAGE_W_PT, page_h,
           PAGE_W_PT, page_h, "\n".join(parts)))

    with open(out_path, "w", encoding="utf-8") as f:
        f.write(cdxml)
    log("已生成：%s（%d 个结构）" % (out_path, len(mols3)))
    return len(mols3)


# ========================= 整体流程 =========================
def run(raw_text, template_path, out_path, log=print):
    data, failed = parse_text(raw_text)
    log("解析得到 %d 个化合物" % len(data))
    if failed:
        log("无法识别 %d 行：" % len(failed))
        for f in failed:
            log("   " + f[:80])
    if not data:
        raise ValueError("没有解析出任何化合物，请检查输入文本")

    templates = load_templates(template_path, log=log)
    mols = build_mols(data, log=log)
    if not mols:
        raise ValueError("没有成功生成任何结构")

    aligned = align_and_layout(mols, templates, log=log)
    return write_cdxml(aligned, out_path, log=log)


# ========================== 图形界面 ==========================
class App:
    def __init__(self, root):
        root.title("SMILES → ChemDraw 结构图生成工具  |  "
                   "SMILES to ChemDraw Structure Builder")
        root.geometry("1040x900")
        root.minsize(860, 700)
        self.template_path = None

        PADX = 14

        # ---- 底部署名（先放，保证始终可见）----
        foot = tk.Frame(root)
        foot.pack(side="bottom", fill="x")
        ttk.Separator(foot).pack(fill="x")
        tk.Label(foot,
                 text="Developed by Hongbo Zheng · The Scripps Research Institute",
                 anchor="center", fg="#666", font=("", 9)).pack(pady=6)

        # ---- ① 输入 ----
        head1 = tk.Frame(root)
        head1.pack(fill="x", padx=PADX, pady=(12, 4))
        tk.Label(head1, text="① 粘贴「编号 + SMILES」，每行一个（格式不限）",
                 anchor="w", font=("", 11, "bold")).pack(fill="x")
        tk.Label(head1,
                 text="Paste compound ID + SMILES, one per line (any format)",
                 anchor="w", fg="#666", font=("", 9)).pack(fill="x")
        self.txt = scrolledtext.ScrolledText(root, height=14,
                                             font=("Consolas", 10))
        self.txt.pack(fill="both", expand=True, padx=PADX)

        # ---- ② 模板 + ③ 生成 ----
        bar = tk.Frame(root)
        bar.pack(fill="x", padx=PADX, pady=14)

        left = tk.Frame(bar)
        left.pack(side="left", fill="x", expand=True)
        tk.Label(left, text="② 模板文件（ChemDraw 另存的 .mol，1–3 个结构）",
                 anchor="w", font=("", 11, "bold")).pack(fill="x")
        tk.Label(left,
                 text="Template file (.mol from ChemDraw, 1–3 structures)",
                 anchor="w", fg="#666", font=("", 9)).pack(fill="x")
        row = tk.Frame(left)
        row.pack(fill="x", pady=(6, 0))
        tk.Button(row, text="选择 .mol 文件…\nBrowse .mol", command=self.pick,
                  font=("", 10), width=18, height=2).pack(side="left")
        self.lbl = tk.Label(row, text="尚未选择  |  No file selected",
                            fg="#888", font=("", 10), anchor="w")
        self.lbl.pack(side="left", padx=12)

        self.btn = tk.Button(bar, text="③  生成 CDXML\nGenerate CDXML",
                             command=self.go,
                             font=("", 12, "bold"), width=18, height=3,
                             bg="#2c6fbb", fg="white",
                             activebackground="#1f4f87", activeforeground="white",
                             relief="raised", bd=2, cursor="hand2")
        self.btn.pack(side="right", padx=(16, 0))

        ttk.Separator(root).pack(fill="x", padx=PADX)

        # ---- 日志 ----
        head2 = tk.Frame(root)
        head2.pack(fill="x", padx=PADX, pady=(10, 4))
        tk.Label(head2, text="运行日志", anchor="w",
                 font=("", 11, "bold")).pack(side="left")
        tk.Label(head2, text="  |  Log", anchor="w",
                 fg="#666", font=("", 9)).pack(side="left")
        self.log = scrolledtext.ScrolledText(root, height=16, state="disabled",
                                             font=("Consolas", 10),
                                             bg="#f7f7f7")
        self.log.pack(fill="both", expand=True, padx=PADX, pady=(0, 12))

    def pick(self):
        p = filedialog.askopenfilename(
            title="选择模板文件  |  Select template file",
            filetypes=[("MDL Molfile (*.mol)", "*.mol"),
                       ("所有文件 All files", "*.*")])
        if p:
            self.template_path = p
            self.lbl.config(text=os.path.basename(p), fg="#000")

    def write(self, s):
        self.log.config(state="normal")
        self.log.insert("end", str(s) + "\n")
        self.log.see("end")
        self.log.config(state="disabled")
        self.log.update()

    def go(self):
        raw = self.txt.get("1.0", "end")
        if not raw.strip():
            messagebox.showwarning(
                "提示  |  Notice",
                "请先粘贴化合物\nPlease paste compounds first")
            return
        if not self.template_path:
            messagebox.showwarning(
                "提示  |  Notice",
                "请先选择模板 .mol 文件\nPlease select a template .mol file")
            return
        out = filedialog.asksaveasfilename(
            title="保存为  |  Save as",
            defaultextension=".cdxml",
            initialfile="structures.cdxml",
            filetypes=[("ChemDraw XML (*.cdxml)", "*.cdxml")])
        if not out:
            return

        self.log.config(state="normal")
        self.log.delete("1.0", "end")
        self.log.config(state="disabled")
        self.btn.config(state="disabled")
        try:
            n = run(raw, self.template_path, out, log=self.write)
            messagebox.showinfo(
                "完成  |  Done",
                "已生成 %d 个结构\n%d structures generated\n\n%s" % (n, n, out))
        except Exception as e:
            self.write("\n错误 Error：%s" % e)
            self.write(traceback.format_exc())
            messagebox.showerror("出错  |  Error", str(e))
        finally:
            self.btn.config(state="normal")


def main():
    root = tk.Tk()
    App(root)
    root.mainloop()


if __name__ == "__main__":
    main()
