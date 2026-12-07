"""Deterministic layout for a replayed mechanism and its two editable/viewable representations."""

from dataclasses import dataclass
from itertools import count
from math import atan2, ceil, cos, hypot, radians, sin, tan
import re
from textwrap import wrap
from xml.etree import ElementTree as ET

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Geometry import Point2D, Point3D

from .chemistry import parse_smiles
from .chemdraw import MAX_MOLECULE_ATOMS

SVG_NS = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG_NS)
SVG_NUMBER = re.compile(r"-?\d+(?:\.\d+)?")


def xml_id(element, index):
    element.set("id", str(next(index)))
    return element


def svg(tag, **attributes):
    return ET.Element(f"{{{SVG_NS}}}{tag}", {key.replace("_", "-"): str(value) for key, value in attributes.items()})


def attach_text(parent, label, x, y, index, size=11):
    tag = xml_id(ET.SubElement(parent, "t", p=f"{x} {y}"), index)
    ET.SubElement(tag, "s", size=str(size)).text = label
    return tag


def point_text(point):
    return f"{point[0]:.3f} {point[1]:.3f}"


def append_arrow(page, index, start, end, angle=0, center=None, samples=()):
    xs, ys = zip(start, end, *samples)
    attrs = {
        "BoundingBox": f"{min(xs):.3f} {min(ys):.3f} {max(xs):.3f} {max(ys):.3f}",
        "ArrowType": "FullHead", "FillType": "None", "ArrowheadType": "Solid",
        "ArrowheadHead": "Full", "HeadSize": "1000", "ArrowheadWidth": "250",
        "ArrowheadCenterSize": "875", "Head3D": f"{point_text(end)} 0",
        "Tail3D": f"{point_text(start)} 0",
    }
    if angle:
        # ChemDraw rotates backward from the head to calculate the tail. Its sign is opposite SVG's sweep.
        minor_axis = (center[0] - (start[1] - center[1]), center[1] + (start[0] - center[0]))
        attrs.update(
            AngularSize=str(-angle), Center3D=f"{point_text(center)} 0",
            MajorAxisEnd3D=f"{point_text(start)} 0", MinorAxisEnd3D=f"{point_text(minor_axis)} 0",
        )
    return xml_id(ET.SubElement(page, "arrow", attrs), index)


def cdxml_document(width, height):
    index = count(1)
    root = xml_id(ET.Element("CDXML", BondLength="22", LabelSize="11", CaptionSize="10"), index)
    page = xml_id(ET.SubElement(root, "page", BoundingBox=f"0 0 {width} {height}"), index)
    scheme = xml_id(ET.SubElement(page, "scheme"), index)
    return root, page, scheme, index


def serialized_cdxml(root):
    return '<?xml version="1.0" encoding="UTF-8"?>\n' + ET.tostring(root, encoding="unicode")




BOND_LENGTH = 24
FONT_SIZE = 11
SCALE = BOND_LENGTH / 1.5
MOLECULE_MARGIN = 20
ELECTRON = "#1759a0"
REACTION = "#455469"
Point = tuple[float, float]
Box = tuple[float, float, float, float]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def subtract(a, b):
    return a[0] - b[0], a[1] - b[1]


def multiply(a, k):
    return a[0] * k, a[1] * k


def unit(a):
    length = hypot(*a)
    if length < 0.01:
        raise ValueError("弯箭头锚点重叠")
    return multiply(a, 1 / length)


def rotate(a, angle):
    c, s = cos(angle), sin(angle)
    return c * a[0] - s * a[1], s * a[0] + c * a[1]


def middle(points):
    return tuple(sum(axis) / len(axis) for axis in zip(*points))


def box_at(box, offset):
    x, y = offset
    return box[0] + x, box[1] + y, box[2] + x, box[3] + y


def contains(box, point, padding=0):
    x, y = point
    return box[0] - padding <= x <= box[2] + padding and box[1] - padding <= y <= box[3] + padding


def gap(point, line):
    start, end = line
    x, y = subtract(end, start)
    dx, dy = subtract(point, start)
    length = x * x + y * y
    fraction = max(0, min(1, (x * dx + y * dy) / length)) if length else 0
    return hypot(dx - fraction * x, dy - fraction * y)


@dataclass
class Fragment:
    mol: Chem.Mol
    coords: dict[int, Point]
    labels: dict[int, Box]
    bonds: list[tuple[frozenset[int], Point, Point]]
    drawing: ET.Element
    width: int
    height: int
    scaffold: int


@dataclass
class Side:
    parts: list[tuple[Fragment, Point]]
    pluses: list[Point]
    coords: dict[int, Point]
    labels: dict[int, Box]
    bonds: list[tuple[frozenset[int], Point, Point]]
    width: int
    height: int
    focus_y: float


@dataclass
class Arc:
    start: Point
    end: Point
    center: Point
    radius: float
    angle: int
    samples: tuple[Point, ...]
    dots: tuple[Point, ...]
    score: float


@dataclass
class Row:
    label: list[str]
    caption: list[str]
    before: Side
    after: Side
    before_at: Point
    after_at: Point
    reaction: tuple[Point, Point]
    arcs: list[Arc]
    width: int
    height: int


def common_anchors(mol, numbers, history):
    shared = [number for atom, number in zip(mol.GetAtoms(), numbers, strict=True)
              if atom.GetAtomicNum() > 1 and number in history]
    by_reference = {history[number][0] for number in shared}
    best = max(by_reference, key=lambda r: (sum(history[n][0] == r for n in shared), -r), default=None)
    return [number for number in shared if history[number][0] == best]


def coordinates(mol, numbers):
    positions = mol.GetConformer().GetPositions()
    return {number: tuple(map(float, p[:2])) for number, p in zip(numbers, positions, strict=True)}


def orient(mol, numbers, history):
    """Constrain a shared skeleton when possible, with a rotation-only fallback for unsuited geometry."""
    points = coordinates(mol, numbers)
    anchors = common_anchors(mol, numbers, history)
    if len(anchors) >= 3 and not any(bond.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)
                                     for bond in mol.GetBonds()):
        constrained = Chem.Mol(mol)
        rdDepictor.Compute2DCoords(constrained, canonOrient=False,
                                  coordMap={numbers.index(n): Point2D(*history[n][1]) for n in anchors})
        fixed = coordinates(constrained, numbers)
        lengths = [hypot(*subtract(fixed[numbers[b.GetBeginAtomIdx()]], fixed[numbers[b.GetEndAtomIdx()]]))
                   for b in mol.GetBonds()]
        points_list = list(fixed.values())
        if (all(0.9 < length < 2.05 for length in lengths)
                and all(hypot(*subtract(p, q)) > 0.55 for i, p in enumerate(points_list) for q in points_list[:i])):
            return fixed
    if len(anchors) < 2:
        return points
    actual = [points[n] for n in anchors]
    reference = [history[n][1] for n in anchors]
    src, dest = middle(actual), middle(reference)
    pairs = [(subtract(a, src), subtract(b, dest)) for a, b in zip(actual, reference)]
    dot = sum(a[0] * b[0] + a[1] * b[1] for a, b in pairs)
    cross = sum(a[0] * b[1] - a[1] * b[0] for a, b in pairs)
    if hypot(dot, cross) < 0.05:
        return points
    rotation = atan2(cross, dot)
    return {number: rotate(point, rotation) for number, point in points.items()}


def make_fragment(mol, points, show_atom_maps=False):
    numbers = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
    conformer = mol.GetConformer()
    for i, number in enumerate(numbers):
        x, y = points[number]
        conformer.SetAtomPosition(i, Point3D(x, y, 0))
    xs, ys = zip(*points.values())
    padding = MOLECULE_MARGIN / SCALE
    width = ceil((max(xs) - min(xs)) * SCALE + 2 * MOLECULE_MARGIN)
    height = ceil((max(ys) - min(ys)) * SCALE + 2 * MOLECULE_MARGIN)
    draw = rdMolDraw2D.MolDraw2DSVG(width, height)
    options = draw.drawOptions()
    options.clearBackground = False
    options.useBWAtomPalette()
    options.padding = 0
    options.fixedFontSize = FONT_SIZE
    options.bondLineWidth = 1.6
    display = Chem.Mol(mol)
    for atom in display.GetAtoms():
        if show_atom_maps:
            atom.SetProp("atomNote", str(atom.GetAtomMapNum()))
        atom.SetAtomMapNum(0)
    Chem.WedgeMolBonds(mol, conformer)
    draw.SetScale(width, height, Point2D(min(xs) - padding, min(ys) - padding),
                  Point2D(max(xs) + padding, max(ys) + padding))
    draw.DrawMolecule(display)
    coords = {number: (draw.GetDrawCoords(i).x, draw.GetDrawCoords(i).y) for i, number in enumerate(numbers)}
    draw.FinishDrawing()
    drawing = ET.fromstring(draw.GetDrawingText())
    labels = {}
    for path in drawing:
        name = path.get("class", "")
        if not name.startswith("atom-") or not name[5:].isdigit() or "d" not in path.attrib:
            continue
        number = numbers[int(name[5:])]
        points = list(map(float, SVG_NUMBER.findall(path.get("d"))))
        xs, ys = points[::2], points[1::2]
        if not xs or not ys:
            continue
        previous = labels.get(number, (*coords[number], *coords[number]))
        labels[number] = (min(min(xs), previous[0]), min(min(ys), previous[1]),
                          max(max(xs), previous[2]), max(max(ys), previous[3]))
    bonds = []
    for bond in mol.GetBonds():
        left, right = numbers[bond.GetBeginAtomIdx()], numbers[bond.GetEndAtomIdx()]
        bonds.append((frozenset((left, right)), coords[left], coords[right]))
    return Fragment(mol, coords, labels, bonds, drawing, width, height, min(numbers))


def depict(smiles, history, show_atom_maps=False):
    fragments, updated = [], dict(history)
    whole = parse_smiles(smiles)
    if whole.GetNumAtoms() > MAX_MOLECULE_ATOMS:
        raise ValueError(f"A diagram side supports up to {MAX_MOLECULE_ATOMS} atoms.")
    for mol in Chem.GetMolFrags(whole, asMols=True):
        numbers = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
        if not all(numbers) or len(set(numbers)) != len(numbers):
            raise ValueError("分子原子缺少唯一题内编号")
        rdDepictor.Compute2DCoords(mol)
        points = orient(mol, numbers, history)
        fragments.append(make_fragment(mol, points, show_atom_maps))
        updated.update({number: (min(numbers), point) for number, point in points.items()})
    return fragments, updated


def pack(fragments, active, reverse=False):
    def size(fragment):
        return fragment.mol.GetNumHeavyAtoms()

    active_parts = sorted((part for part in fragments if part.coords.keys() & active),
                          key=lambda part: (-size(part), part.scaffold))
    idle = sorted((part for part in fragments if not part.coords.keys() & active), key=lambda part: part.scaffold)
    if reverse and len(active_parts) > 1:
        active_parts.reverse()
    packs = [active_parts] if active_parts else [[]]
    if idle:
        if active_parts:
            packs.append([])
        for part in idle:
            if packs[-1] and sum(p.width + 6 for p in packs[-1]) + part.width > 340:
                packs.append([])
            packs[-1].append(part)

    coords, labels, bonds, positions, pluses = {}, {}, [], [], []
    width, y, focus_y = 0, 0, 0
    for ordinal, track in enumerate(packs):
        span = max(part.height for part in track)
        if ordinal == 0:
            focus_y = span / 2
        x = 0
        for part in track:
            if x:
                pluses.append((x + 5, y + span / 2 + 3))
                x += 10
            offset = (x, y + (span - part.height) / 2)
            positions.append((part, offset))
            coords.update({key: add(value, offset) for key, value in part.coords.items()})
            labels.update({key: box_at(value, offset) for key, value in part.labels.items()})
            bonds.extend((ids, add(start, offset), add(end, offset)) for ids, start, end in part.bonds)
            x += part.width
        width = max(x, width)
        y += span + 2
    return Side(positions, pluses, coords, labels, bonds, width, y - 2, focus_y)


def origin(endpoint, coords):
    values = [coords[number] for number in endpoint["atoms"]]
    return middle(values)


def endpoint_options(endpoint, side, bearing, source):
    first, *other = endpoint["atoms"]
    center = side.coords[first]
    if other:
        second = side.coords[other[0]]
        towards = unit(subtract(second, center))
        normal = rotate(towards, radians(90))
        return [add(add(center, multiply(subtract(second, center), fraction)), multiply(normal, offset))
                for fraction, offset in ((0.5, 1.7), (0.5, -1.7), (0.4, 1.7), (0.6, -1.7))]
    box = side.labels.get(first)
    options = []
    for angle in (0, 65, -65, 120, -120):
        direction = rotate(bearing, radians(angle))
        distance = 4.4 if source else 4.2
        if box:
            while distance < 29 and contains(box, add(center, multiply(direction, distance)), 2.2):
                distance += 1
        options.append(add(center, multiply(direction, distance)))
    return options


def arc_geometry(start, end, angle):
    dx, dy = subtract(end, start)
    sweep = radians(angle)
    center = add(middle((start, end)), multiply((-dy, dx), 0.5 / tan(sweep / 2)))
    ray = subtract(start, center)
    samples = tuple(add(center, rotate(ray, sweep * index / 14)) for index in range(15))
    return center, hypot(*ray), samples


def obstacle_cost(options, side, source_atoms, target_atoms):
    samples = np.asarray([arc.samples for arc in options])
    penalty = np.zeros(len(options))
    padding = np.full(samples.shape[1], 1.8)
    padding[-3:] = 3.3
    for x1, y1, x2, y2 in side.labels.values():
        hit = ((samples[:, :, 0] >= x1 - padding) & (samples[:, :, 0] <= x2 + padding)
               & (samples[:, :, 1] >= y1 - padding) & (samples[:, :, 1] <= y2 + padding))
        penalty += 18 * hit.sum(axis=1)
    for ids, start, end in side.bonds:
        relative = samples - start
        vector = np.subtract(end, start)
        length = vector @ vector
        if length:
            projection = np.clip((relative @ vector) / length, 0, 1)
            relative -= projection[:, :, None] * vector
        hit = np.sum(relative * relative, axis=2) < 2.7 ** 2
        if ids & source_atoms:
            hit[:, :3] = False
        if ids & target_atoms:
            hit[:, -3:] = False
        penalty += 3.5 * hit.sum(axis=1)
    for arc, extra in zip(options, penalty, strict=True):
        arc.score += float(extra)


def arc_candidates(arrow, side):
    if arrow["electrons"] != 2:
        raise ValueError("当前渲染器仅支持已校验的双电子箭头")
    source, target = arrow["source"], arrow["target"]
    start, end = [origin(endpoint, side.coords) for endpoint in (source, target)]
    bearing = unit(subtract(end, start))
    starts = endpoint_options(source, side, bearing, True)
    ends = endpoint_options(target, side, multiply(bearing, -1), False)
    source_atoms, target_atoms = frozenset(source["atoms"]), frozenset(target["atoms"])
    options = []
    for s_index, tail in enumerate(starts):
        for t_index, head in enumerate(ends):
            length = hypot(*subtract(head, tail))
            if length < 6:
                continue
            for angle in (55, -55, 80, -80, 105, -105, 135, -135):
                center, radius, samples = arc_geometry(tail, head, angle)
                score = length * 0.024 + (s_index + t_index) * 0.6 + (abs(angle) - 55) * 0.017
                dots = ()
                if source["kind"] == "lone_pair":
                    outward = unit(subtract(tail, start))
                    baseline = add(tail, multiply(outward, -0.9))
                    half = multiply(rotate(outward, radians(90)), 1.65)
                    dots = (add(baseline, half), subtract(baseline, half))
                    score += sum(15 for point in dots for box in side.labels.values() if contains(box, point, 0.6))
                options.append(Arc(tail, head, center, radius, angle, samples, dots, score))
    if not options:
        raise ValueError("找不到可区分的弯箭头起止位置")
    obstacle_cost(options, side, source_atoms, target_atoms)
    return sorted(options, key=lambda arc: arc.score)[:10]


def interference(arc, other):
    points = arc.samples[1:-1:2]
    lines = list(zip(other.samples[1:-2:2], other.samples[3::2]))
    crossings = sum(any(gap(point, line) < 3.2 for line in lines) for point in points)
    head = hypot(*subtract(arc.end, other.end))
    return crossings * 4 + (12 if head < 5 else 0)


def route_arcs(movements, side):
    beam = [(0.0, [])]
    for movement in movements:
        options = arc_candidates(movement, side)
        extensions = [(score + arc.score + sum(interference(arc, earlier) for earlier in paths), paths + [arc])
                      for score, paths in beam for arc in options]
        beam = sorted(extensions, key=lambda row: row[0])[:7]
    return beam[0]


def caption_for(steps, details, ordinal):
    step = steps[ordinal - 1]
    stage = step.get("stage", 1)
    if ordinal > 1 and stage == steps[ordinal - 2].get("stage", 1):
        return ""
    supplied = (details or {}).get("stages", [])
    if stage > len(supplied):
        return ""
    condition = supplied[stage - 1]
    parts = [{"tbutanol": "t-BuOH"}.get(item["key"], item["label"]) for item in condition["components"]
             if item["sources"] != ["structure"] or item["key"]]
    if not parts and not condition["text"]:
        parts = [item["label"] for item in condition["components"]]
    parts.extend(condition["operations"])
    caption = " · ".join(parts)
    return caption


def layout_row(step, left, right, caption, ordinal):
    active = {atom for arrow in step["arrows"] for endpoint in ("source", "target") for atom in arrow[endpoint]["atoms"]}
    before = pack(left, active)
    try:
        score, paths = route_arcs(step["arrows"], before)
        if score > 35 and len(left) > 1:
            alternate = pack(left, active, reverse=True)
            other_score, second_paths = route_arcs(step["arrows"], alternate)
            if other_score < score:
                before, paths = alternate, second_paths
    except (KeyError, ValueError) as error:
        raise ValueError(f"第 {ordinal} 步的弯箭头端点无法可靠定位（{error}）") from error
    after = pack(right, active)
    min_x = min([0, *(p[0] for arc in paths for p in arc.samples)])
    max_x = max([before.width, *(p[0] for arc in paths for p in arc.samples)])
    min_y = min([0, *(p[1] for arc in paths for p in arc.samples)])
    max_y = max([before.height, *(p[1] for arc in paths for p in arc.samples)])
    width_before, height_before = ceil(max_x - min_x), ceil(max_y - min_y)
    label = f"Step {ordinal} · Stage {step['stage']}  {step.get('title', '')}".rstrip()
    title_lines = wrap(label, 56)
    caption_lines = wrap(caption, 58)
    header = 42 + 15 * (len(title_lines) - 1 + len(caption_lines))
    pad = 20
    gap = 64
    if width_before + after.width + gap > 690:
        center_x = pad + max(width_before, after.width) / 2
        before_at = (center_x - width_before / 2 - min_x, header - min_y)
        after_at = (center_x - after.width / 2, header + height_before + 45)
        reaction = ((center_x, header + height_before + 9), (center_x, header + height_before + 34))
        width = 2 * pad + max(width_before, after.width)
        height = header + height_before + 45 + after.height + 14
    else:
        above = max(before.focus_y - min_y, after.focus_y)
        below = max(max_y - before.focus_y, after.height - after.focus_y)
        axis = header + above
        before_at = (pad - min_x, axis - before.focus_y)
        after_at = (pad + width_before + gap, axis - after.focus_y)
        reaction = ((pad + width_before + 9, axis), (after_at[0] - 9, axis))
        width = pad + int(after_at[0]) + after.width
        height = ceil(axis + below + 11)
    longest = max(map(len, caption_lines), default=0)
    width = max(280, width, ceil(longest * 9 + 40), ceil(max(map(len, title_lines)) * 13 + 40))
    return Row(title_lines, caption_lines, before, after, before_at, after_at, reaction, paths, width, height)


def layout(steps, details=None, show_atom_maps=False):
    history = {}
    rows = []
    for ordinal, step in enumerate(steps, 1):
        before, history = depict(step["before"], history, show_atom_maps)
        after, history = depict(step["after"], history, show_atom_maps)
        rows.append(layout_row(step, before, after, caption_for(steps, details, ordinal), step["step"]))
    if not rows:
        raise ValueError("缺少可绘制的机理步骤")
    return rows


def text_svg(group, label, point, *, size=FONT_SIZE, color=REACTION, weight=500):
    tag = svg("text", x=f"{point[0]:.3f}", y=f"{point[1]:.3f}", fill=color, font_size=size,
              font_family="Arial,Microsoft YaHei,sans-serif", font_weight=weight)
    tag.text = label
    group.append(tag)


def write_side(page, group, index, side, offset, native):
    ids, atoms = [], {}
    for part, local in side.parts:
        at = add(offset, local)
        graphic = svg("g", transform=f"translate({point_text(at)})")
        graphic.extend(part.drawing)
        group.append(graphic)
        if not native:
            continue
        fragment = ET.fromstring(Chem.MolToCDXMLBlock(part.mol)).find(".//fragment")
        if fragment is None or len(nodes := fragment.findall("n")) != len(part.coords):
            raise ValueError("无法将机理原子对应到 ChemDraw 图形")
        remap = {tag.get("id"): str(next(index)) for tag in fragment.iter() if tag.get("id")}
        for tag in fragment.iter():
            for attr in ("id", "B", "E"):
                if tag.get(attr) in remap:
                    tag.set(attr, remap[tag.get(attr)])
        for node, (number, coord) in zip(nodes, part.coords.items(), strict=True):
            node.set("p", point_text(add(coord, at)))
            atoms[number] = node.get("id")
            if node.get("Charge"):
                write_charge(fragment, index, node, add(coord, at))
        page.append(fragment)
        ids.append(fragment.get("id"))
    for plus in side.pluses:
        point = add(offset, plus)
        text_svg(group, "+", point)
        attach_text(page, "+", *point, index)
    return " ".join(ids), atoms


def write_charge(fragment, index, node, point):
    """ChemDraw regenerates its formal charge from the attached native symbol when it saves."""
    charge = int(node.get("Charge"))
    x, y = add(point, (8.2, -10.5))
    if abs(charge) == 1:
        symbol = "CirclePlus" if charge > 0 else "CircleMinus"
        graphic = xml_id(ET.SubElement(fragment, "graphic", GraphicType="Symbol", SymbolType=symbol,
                                       BoundingBox=f"{x:.3f} {y:.3f} {x:.3f} {y + 6:.3f}"), index)
        ET.SubElement(graphic, "represent", attribute="Charge", object=node.get("id"))
    else:
        sign = "+" if charge > 0 else "−"
        label = attach_text(fragment, f"{abs(charge)}{sign}", x - 3, y + 6, index, size=8)
        ET.SubElement(label, "represent", attribute="Charge", object=node.get("id"))


def apply_palette(root):
    colors = ET.Element("colortable")
    for color in ((1, 1, 1), (0, 0, 0), (0.09, 0.35, 0.63)):
        ET.SubElement(colors, "color", dict(zip(("r", "g", "b"), map(str, color), strict=True)))
    root.insert(0, colors)


def svg_document(width, height):
    result = svg("svg", viewBox=f"0 0 {width} {height}", role="img")
    result.append(svg("rect", x=0, y=0, width=width, height=height, fill="#ffffff"))
    return result


def arrowhead(drawing, point, direction, color, length):
    back = subtract(point, multiply(direction, length))
    spread = multiply(rotate(direction, radians(90)), length * 0.43)
    vertices = (point, add(back, spread), subtract(back, spread))
    drawing.append(svg("polygon", points=" ".join(f"{x:.3f},{y:.3f}" for x, y in vertices), fill=color))


def write_arc(page, drawing, index, arc, offset):
    start, end = add(arc.start, offset), add(arc.end, offset)
    center = add(arc.center, offset)
    samples = tuple(add(p, offset) for p in arc.samples)
    native = append_arrow(page, index, start, end, arc.angle, center, samples)
    native.attrib.update(color="4", HeadSize="525", ArrowheadCenterSize="460")
    drawing.append(svg("path", d=f"M {point_text(start)} A {arc.radius:.3f} {arc.radius:.3f} 0 0 {int(arc.angle > 0)} {point_text(end)}",
                       stroke=ELECTRON, stroke_width=1.55, fill="none", data_arrow="electron"))
    tangent = rotate(unit(subtract(end, center)), radians(90 if arc.angle > 0 else -90))
    arrowhead(drawing, end, tangent, ELECTRON, 5.6)
    for dot in arc.dots:
        x, y = add(dot, offset)
        drawing.append(svg("circle", cx=f"{x:.3f}", cy=f"{y:.3f}", r="1.15", fill=ELECTRON))
        xml_id(ET.SubElement(page, "graphic", GraphicType="Oval", OvalType="Circle Filled",
                             BoundingBox=f"{x:.3f} {y:.3f} {x+1.15:.3f} {y:.3f}"), index)
    return native


def scale_document(root, width):
    scale = min(0.83, 480 / width)
    root.set("BondLength", f"{BOND_LENGTH * scale:.3f}")
    root.set("LabelSize", f"{FONT_SIZE * scale:.3f}")
    root.set("LineWidth", f"{1.6 * scale:.3f}")
    for page in root.findall("page"):
        page.set("WidthPages", "1")
        height = float(page.get("BoundingBox").split()[-1])
        page.set("HeightPages", str(max(1, ceil(height * scale / 680))))
    for item in root.iter():
        for field in ("p", "BoundingBox", "Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"):
            if field in item.attrib:
                item.set(field, " ".join(f"{float(value) * scale:.3f}" for value in item.get(field).split()))
        if item.tag == "s" and "size" in item.attrib:
            item.set("size", f"{float(item.get('size')) * scale:.3f}")


ARROW_GEOMETRY = ("Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D",
                  "AngularSize", "ArrowheadHead", "ArrowheadTail", "ArrowType")


def render_molecules(smiles, show_atom_maps=False):
    mol = parse_smiles(".".join(smiles))
    input_maps = [atom.GetAtomMapNum() for atom in mol.GetAtoms() if atom.GetAtomMapNum()]
    used = set(input_maps)
    if len(input_maps) != len(used):
        raise ValueError("Input atom-map numbers must be unique across the diagram.")
    missing = (n for n in count(1) if n not in used)
    for atom in mol.GetAtoms():
        if not atom.GetAtomMapNum():
            atom.SetAtomMapNum(next(missing))
    parts, _ = depict(Chem.MolToSmiles(mol), {}, show_atom_maps)
    side = pack(parts, set())
    drawing = svg_document(side.width + 32, side.height + 32)
    for part, offset in side.parts:
        group = svg("g", transform=f"translate({point_text(add(offset, (16, 16)))})")
        group.extend(part.drawing)
        drawing.append(group)
    for point in side.pluses:
        text_svg(drawing, "+", add(point, (16, 16)))
    return ET.tostring(drawing, encoding="unicode")


def render_mechanism(steps, condition_details=None, *, show_atom_maps=False, draft=False, native=True):
    rows = layout(steps, condition_details, show_atom_maps)
    width = max(row.width for row in rows)
    banner_height = 31 if draft else 0
    height = sum(row.height for row in rows) + banner_height
    drawing = svg_document(width, height)
    if draft:
        text_svg(drawing, "UNVERIFIED DRAFT", (20, 23), size=15, color="#a2271d", weight=700)
    root, page, scheme, index = cdxml_document(width, height - banner_height)
    apply_palette(root)
    page_limit = 655 / min(0.83, 480 / width)
    current_page_height = 0
    overall_y = banner_height
    atlas = []
    y = 0
    for ordinal, (row, step) in enumerate(zip(rows, steps, strict=True), 1):
        if y and y + row.height > page_limit:
            page.set("BoundingBox", f"0 0 {width} {current_page_height}")
            page = xml_id(ET.SubElement(root, "page"), index)
            scheme = xml_id(ET.SubElement(page, "scheme"), index)
            y = 0
        group = svg("g", transform=f"translate(0 {overall_y - y})", data_step=step["step"])
        drawing.append(group)
        titles, captions = [], []
        for line, title in enumerate(row.label):
            baseline = y + 23 + line * 15
            text_svg(group, title, (20, baseline), size=14, color="#173759", weight=650)
            titles.append(attach_text(page, title, 20, baseline, index, size=14))
        for line, text in enumerate(row.caption):
            baseline = y + 41 + (len(row.label) - 1 + line) * 15
            text_svg(group, text, (20, baseline))
            captions.append(attach_text(page, text, 20, baseline, index))
        left, left_atoms = write_side(page, group, index, row.before, add(row.before_at, (0, y)), native)
        right, right_atoms = write_side(page, group, index, row.after, add(row.after_at, (0, y)), native)
        start, end = [add(p, (0, y)) for p in row.reaction]
        straight = append_arrow(page, index, start, end)
        straight.attrib.update(HeadSize="630", ArrowheadCenterSize="550")
        group.append(svg("line", x1=start[0], y1=start[1], x2=end[0], y2=end[1], stroke=REACTION,
                           stroke_width=1.5, data_arrow="reaction"))
        arrowhead(group, end, unit(subtract(end, start)), REACTION, 7)
        arcs = [write_arc(page, group, index, arc, add(row.before_at, (0, y))) for arc in row.arcs]
        mapping = " ".join(f"{left_atoms[n]} {right_atoms[n]}" for n in sorted(left_atoms.keys() & right_atoms.keys()))
        reaction_step = xml_id(ET.SubElement(
            scheme, "step", ReactionStepReactants=left, ReactionStepProducts=right,
            ReactionStepArrows=straight.get("id"), ReactionStepAtomMap=mapping,
            ReactionStepObjectsAboveArrow=" ".join(tag.get("id") for tag in captions)), index)
        atlas.append({"step_id": reaction_step.get("id"), "before_atoms": left_atoms, "after_atoms": right_atoms,
                      "arrows": [straight, *arcs], "text": [*titles, *captions]})
        y += row.height
        current_page_height = y
        overall_y += row.height
        if ordinal < len(rows):
            drawing.append(svg("line", x1=20, x2=width - 20, y1=overall_y, y2=overall_y, stroke="#dce4ed"))
    page.set("BoundingBox", f"0 0 {width} {current_page_height}")
    scale_document(root, width)
    native_objects = {tag.get("id"): tag for tag in root.iter("n")}
    for entry in atlas:
        entry["arrows"] = [{"id": arrow.get("id"), **{k: arrow.get(k) for k in ARROW_GEOMETRY}} for arrow in entry["arrows"]]
        entry["text"] = {tag.get("id"): "".join(tag.itertext()) for tag in entry["text"]}
        entry["positions"] = {key: native_objects[key].get("p")
                              for side in ("before_atoms", "after_atoms") for key in entry[side].values()}
    return serialized_cdxml(root), ET.tostring(drawing, encoding="unicode"), atlas
