# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P3b, commit 1 (design note 5.5; rulings P3B-R2, R15, R17, R24, R26, R28): THE SHARED METAL
FIXTURE. Small conforming meshes (unit cubes in six Kuhn tetrahedra; cells removed for a hole or a dent), their
configurations and the expected metal partition by note 5.1-5.2, read by the C++ unit test
(test/unit/test-identificationv2conductors.cpp) and by the builders' Python test of devcut (P10BC-R44). Per case
test/data/identificationv2/metal/<case>/: mesh.msh2 (Gmsh 2.2 ASCII; domains 1 substrate, 2 vacuum; untagged outer
faces attribute 100), config.json, expected.json (the pieces as sorted lists of triangle-centroid keys, round(c / 1e-9),
in name order; the counts; the TWO-PIECES nodes; the exterior faces; JOINED, ALONE; the refusal's and the note's words;
the outer classes per box plane). Each case's hand count is asserted here.
  python make_metal_fixture.py [<out dir>]   (default: the tree's test/data/identificationv2/metal)
Not run by CTest; plain Python 3, no numpy."""
import itertools
import math
import json
import os
import sys

KEY = 1e-9  # the centroid key's quantum (mesh units)
SUBSTRATE, VACUUM, UNTAGGED = 1, 2, 100


def grid(n, removed=()):
    """Vertices (i, j, k) and the positively oriented Kuhn tetrahedra of an n[0] x n[1] x n[2] block of unit cubes,
    each with its domain attribute (substrate below z = n[2] // 2); the cubes in removed are left out, and for an entry
    (i, j, k, 'xy') only the Kuhn tetrahedra of cube (i, j, k) whose axis order puts x before y (its half
    x - i >= y - j: a chamfered vertical edge, P3B-R32)."""
    nx, ny, nz = n
    vid = {v: i for i, v in enumerate(itertools.product(range(nx + 1), range(ny + 1), range(nz + 1)))}
    tets = []
    for cube in itertools.product(range(nx), range(ny), range(nz)):
        if cube in removed:
            continue
        for p in itertools.permutations(range(3)):
            if cube + ('xy',) in removed and p.index(0) < p.index(1):
                continue
            path = [tuple(cube)]
            for axis in p:
                path.append(tuple(c + (a == axis) for a, c in enumerate(path[-1])))
            d = [[path[m][a] - path[0][a] for a in range(3)] for m in (1, 2, 3)]
            det = (d[0][0] * (d[1][1] * d[2][2] - d[1][2] * d[2][1]) - d[0][1] * (d[1][0] * d[2][2] - d[1][2] * d[2][0])
                   + d[0][2] * (d[1][0] * d[2][1] - d[1][1] * d[2][0]))
            if det < 0:
                path[2], path[3] = path[3], path[2]
            tets.append(([vid[v] for v in path], SUBSTRATE if cube[2] < nz // 2 else VACUUM))
    return sorted(vid, key=vid.get), tets


def faces(tets):
    """Every triangle of the tetrahedra (a sorted vertex triple) and how many of them it bounds (1 = one-sided)."""
    count = {}
    for t, _ in tets:
        for f in itertools.combinations(sorted(t), 3):
            count[f] = count.get(f, 0) + 1
    return count


def outer(n):
    """A face on a plane of the block's bounding box."""
    return lambda pts, one_sided: any(all(p[a] == s for p in pts) for a in range(3) for s in (0, n[a]))


def cavity(n):
    """A one-sided face off the box: the walls of a hole or a dent."""
    return lambda pts, one_sided: one_sided and not outer(n)(pts, one_sided)


def on(axis, value, box):
    """A face on the plane coordinate[axis] = value inside box = ((x0, x1), (y0, y1), (z0, z1))."""
    return lambda pts, one_sided: all(p[axis] == value and all(box[a][0] <= p[a] <= box[a][1] for a in range(3))
                                      for p in pts)


def tag(verts, count, rules):
    """The boundary elements (triangle, attribute): the first rule (attribute, predicate) that holds tags a face; a
    one-sided face no rule tags is UNTAGGED; a two-sided one no rule tags is not written. A rule whose attribute is a
    tuple tags the face once per attribute (coincident copies: C15, P3B-R31)."""
    out = []
    for f, c in sorted(count.items()):
        pts = [verts[v] for v in f]
        a = next((attr for attr, pred in rules if pred(pts, c == 1)), UNTAGGED if c == 1 else None)
        out += [] if a is None else [(f, x) for x in (a if isinstance(a, tuple) else (a,))]
    return out


def write_msh2(path, verts, tets, tris):
    lines = ['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes', str(len(verts))]
    lines += [f'{i + 1} {x} {y} {z}' for i, (x, y, z) in enumerate(verts)]
    lines += ['$EndNodes', '$Elements', str(len(tris) + len(tets))]
    elements = [(2, f, a) for f, a in tris] + [(4, t, a) for t, a in tets]
    lines += [f'{e + 1} {kind} 2 {a} {a} ' + ' '.join(str(v + 1) for v in vs) for e, (kind, vs, a) in enumerate(elements)]
    with open(path, 'w') as out:
        out.write('\n'.join(lines + ['$EndElements']) + '\n')


def key(verts, f):
    return [round(sum(verts[v][a] for v in f) / 3 / KEY) for a in range(3)]


def find(root, i):
    while root[i] != i:
        root[i] = root[root[i]]
        i = root[i]
    return i


def join(root, a, b):
    a, b = find(root, a), find(root, b)
    root[max(a, b)] = min(a, b)


def partition(verts, tris, n, classes):
    """Note 5.1-5.2 on the hand classes: the metal faces, the exterior (a metal face on a box plane), the conductors
    through shared edges, the exterior included (union-find, the smaller root kept), the chain metal's pieces beside them;
    ids in the order of each piece's smallest sorted position triple (its first position = the NAME)."""
    box = outer(n)
    metal = list(dict.fromkeys((f, box([verts[v] for v in f], True)) for f, a in tris if classes[a][0] == 'METAL'))
    by_edge = {}
    for i, (f, _) in enumerate(metal):
        for e in itertools.combinations(f, 2):
            by_edge.setdefault(e, []).append(i)
    root, chain = list(range(len(metal))), list(range(len(metal)))
    for on_edge in by_edge.values():
        for i in on_edge[1:]:
            join(root, on_edge[0], i)
        inner = [i for i in on_edge if not metal[i][1]]
        for i in inner[1:]:
            join(chain, inner[0], i)
    name = {}
    for i, (f, _) in enumerate(metal):
        triple = tuple(sorted(verts[v] for v in f))
        name[find(root, i)] = min(name.get(find(root, i), triple), triple)
    order = sorted(name, key=name.get)
    of = [order.index(find(root, i)) for i in range(len(metal))]
    return metal, chain, name, order, of


def expected(verts, tris, n, classes):
    """The record a side must reproduce (one-to-one over every metal triangle by its key)."""
    metal, chain, name, order, of = partition(verts, tris, n, classes)
    nodes, held, sides = {}, {}, {}
    for i, (f, exterior) in enumerate(metal):
        for e in itertools.combinations(f, 2):
            sides.setdefault(e, set()).add(exterior)
        for v in f:
            nodes.setdefault(v, set()).add(of[i])
        if not exterior:
            held.setdefault(of[i], set()).add(find(chain, i))
    planes = {}
    for f, a in tris:
        pts = [verts[v] for v in f]
        for ax, s in itertools.product(range(3), (0, 1)):
            if all(p[ax] == s * n[ax] for p in pts):
                planes.setdefault('xyz'[ax] + '-+'[s], set()).add(classes[a][1])
    return {'metal_triangles': len(metal), 'n_conductors': len(order), 'names': [list(name[r][0]) for r in order],
            'pieces': [sorted(key(verts, f) for i, (f, _) in enumerate(metal) if of[i] == c) for c in range(len(order))],
            'exterior': sorted(key(verts, f) for f, ext in metal if ext),
            'two_pieces_nodes': sorted(list(verts[v]) for v, s in nodes.items() if len(s) > 1),
            'joined': sorted(c for c, s in held.items() if len(s) > 1),
            'alone': [c for c in range(len(order)) if c not in held],
            'junction_edges': sum(len(s) == 2 for s in sides.values()),
            'outer_class': {p: sorted(s) for p, s in sorted(planes.items())}}


# Per attribute by hand: (class METAL / REFUSED / NONE, outer class of a face of it on a box plane (decision 2494),
# the word that decides it, the metal law PEC / LS_SHEET, a sheet's Ls in H / square).
OPEN = ('NONE', 'OPEN', '', 'PEC', 0.0)
LS = 4.5e-14


def pec(word='PEC'):
    return ('METAL', 'CONDUCTOR', word, 'PEC', 0.0)


def refused(word):
    return ('REFUSED', 'OTHER', word, 'PEC', 0.0)


def film(n, z=1):
    """An interior film one cell in from the box's sides on the plane z."""
    return on(2, z, ((1, n[0] - 1), (1, n[1] - 1), (0, n[2])))


def plane(n, axis, side):
    """A face on the box plane coordinate[axis] = side * n[axis] (side 0 or 1)."""
    return on(axis, side * n[axis], tuple((0, n[a]) for a in range(3)))


def bottom(n):
    return on(2, 0, ((0, n[0]), (0, n[1]), (0, 0)))


S, M10N, M1N, M4N, M17N = (3, 3, 2), (3, 3, 3), (5, 5, 4), (4, 4, 2), (14, 7, 2)
MU0 = 1.25663706127e-6  # H / m, as Palace's electromagnetics::mu0_
EQ = MU0 * (0.1 * 1e-6) / math.tanh(0.2 / 0.1)  # M13's Superconductor: lambda 0.1, d 0.2 (mesh units of 1 um)


def refusal(word, a=10, *more):
    return {'attribute': a, 'contains': [f'a {word} boundary on attribute {a} is outside v1', *more]}


# (name, what it shows, block, removed cubes, tagging rules, Boundaries, hand classes, hand counts (conductors,
# exterior triangles, joined, alone, TWO-PIECES nodes, metal triangles), refusal, note)
CASES = [
    ('M1', 'a bump modelled as a HOLE joining two planes: 1 piece', M1N, {(2, 2, 1), (2, 2, 2)},
     [(12, cavity(M1N)), (10, film(M1N, 1)), (11, film(M1N, 3))], {'PEC': {'Attributes': [10, 11, 12]}},
     {10: pec(), 11: pec(), 12: pec()}, (1, 0, 0, 0, 0, 52), None, None),
    ('M2', "the reviewer's case B: a PEC box enclosure touching two films: 1 piece, JOINED through the exterior", S,
     (), [(13, outer(S)), (10, on(2, 1, ((0, 1), (1, 2), (0, 2)))), (11, on(2, 1, ((2, 3), (1, 2), (0, 2))))],
     {'PEC': {'Attributes': [10, 11, 13]}}, {10: pec(), 11: pec(), 13: pec()}, (1, 84, 1, 0, 0, 88), None, None),
    ('M3', 'one attribute on the box and off it: the box faces exterior (no chain), the film chain metal', S, (),
     [(10, bottom(S)), (10, film(S))], {'PEC': {'Attributes': [10]}}, {10: pec(), 100: OPEN},
     (2, 18, 0, 1, 0, 20), None, None),
    ('M4', 'two films on one node: 2 pieces, 1 TWO-PIECES node', M4N, (),
     [(10, on(2, 1, ((1, 2), (1, 2), (0, 2)))), (10, on(2, 1, ((2, 3), (2, 3), (0, 2))))],
     {'PEC': {'Attributes': [10]}}, {10: pec(), 100: OPEN}, (2, 0, 0, 0, 1, 4), None, None),
]
LAWS = [('M5', 'Conductivity', {'Conductivity': [{'Attributes': [10], 'Conductivity': 5.8e7}]}),
        ('M6', 'Impedance', {'Impedance': [{'Attributes': [10], 'Rs': 1.0}]}),
        ('M7', 'RationalImpedance', {'RationalImpedance': [{'Attributes': [10], 'Numerator': [1.0],
                                                            'Denominator': [1.0]}]})]
for name, word, bc in LAWS:
    CASES += [(name + 'a', f'{word} off the box: a named refusal', S, (), [(10, film(S))], bc,
               {10: refused(word)}, (0, 0, 0, 0, 0, 0), refusal(word), None),
              (name + 'b', f'{word} on the box: an outer face of class OTHER, no stop', S, (), [(10, bottom(S))], bc,
               {10: refused(word)}, (0, 0, 0, 0, 0, 0), None, None)]
SC_ONLY = {'Superconductor': [{'Attributes': [10], 'KineticInductance': LS}]}
MAGNETOSTATIC = 'Palace applies this boundary in magnetostatic runs only'
CASES += [
    ('M8', 'WavePortPEC on a face: not metal (P3B-R17)', S, (), [(10, film(S))],
     {'WavePortPEC': {'Attributes': [10]}}, {10: ('NONE', 'OTHER', '', 'PEC', 0.0)}, (0, 0, 0, 0, 0, 0), None, None),
    ('M9', 'PrescribedPotential: metal, its attributes and terminal attributes (the data file is not read)', S, (),
     [(10, film(S))],
     {'PrescribedPotential': [{'Index': 1, 'Attributes': [10], 'TerminalAttributes': [11],
                               'DataFile': 'potential.csv'}]},
     {10: pec('PrescribedPotential'), 11: pec('PrescribedPotential')}, (1, 0, 0, 0, 0, 2), None, None),
    ('M10', "the reviewer's case C: the enclosure and a dent's walls ONE PEC attribute: 1 piece, the walls chain metal",
     M10N, {(1, 1, 1), (1, 1, 2)}, [(13, outer(M10N)), (13, cavity(M10N))], {'PEC': {'Attributes': [13]}},
     {13: pec()}, (1, 106, 0, 0, 0, 124), None, None),
    ('M11', 'an Ls sheet (Impedance, Ls > 0, Rs = Cs = 0): metal, its own piece', S, (), [(10, film(S))],
     {'Impedance': [{'Attributes': [10], 'Ls': LS}]}, {10: ('METAL', 'CONDUCTOR', 'Impedance', 'LS_SHEET', LS)},
     (1, 0, 0, 0, 0, 2), None, None),
    ('M12', 'a sheet with a capacitance (Cs > 0): refused by name', S, (), [(10, film(S))],
     {'Impedance': [{'Attributes': [10], 'Ls': LS, 'Cs': 1e-15}]}, {10: refused('Impedance')}, (0, 0, 0, 0, 0, 0),
     refusal('Impedance'), None),
]
CASES += [
    ('M12s', "M12's twin: a sheet listed ONLY under Superconductor: refused by name (P3B-R24, R26 (a))", S, (),
     [(10, film(S))], SC_ONLY, {10: refused('Superconductor')}, (0, 0, 0, 0, 0, 0),
     refusal('Superconductor', 10, MAGNETOSTATIC, f'declare an Impedance with Ls = {LS:.6e} H/sq'), None),
    ('M12s-box', 'a Superconductor-only face on the box: class OTHER, no stop (P3B-R26 (a))', S, (),
     [(10, bottom(S))], SC_ONLY, {10: refused('Superconductor')}, (0, 0, 0, 0, 0, 0), None, None),
    ('M12t', 'a two-sided Superconductor sheet listed alone: refused as the one-sided one (P3B-R26 (c))', S, (),
     [(10, film(S))], {'Superconductor': [{'Attributes': [10], 'PenetrationDepth': 0.1, 'Thickness': 0.2,
                                           'TwoSided': True}]}, {10: refused('Superconductor')}, (0, 0, 0, 0, 0, 0),
     refusal('Superconductor', 10, MAGNETOSTATIC, f'Ls = {EQ:.6e} H/sq'), None),
    ('M12f', "M12's twin: a sheet listed ONLY as a FluxLoop film: refused by name (P3B-R24, R26 (a))", S, (),
     [(10, film(S))], {'FluxLoop': [{'Index': 1, 'FilmAttributes': [10], 'HoleAttributes': [11],
                                     'FluxAmounts': [1.0]}]}, {10: refused('FluxLoop'), 11: refused('FluxLoop')},
     (0, 0, 0, 0, 0, 0), refusal('FluxLoop', 10, MAGNETOSTATIC), None),
    ('M13', 'an Ls sheet ALSO listed under Superconductor: the Ls sheet and the printed line (P3B-R26 (b))', S, (),
     [(10, film(S))], {'Impedance': [{'Attributes': [10], 'Ls': LS}],
                       'Superconductor': [{'Attributes': [10], 'PenetrationDepth': 0.1, 'Thickness': 0.2}]},
     {10: ('METAL', 'CONDUCTOR', 'Impedance', 'LS_SHEET', LS)}, (1, 0, 0, 0, 0, 2), None,
     {'attribute': 10, 'contains': ['attribute 10 reads as Impedance', 'its Superconductor listing is ignored',
                                    f"the Impedance's Ls {LS:.6e} H/sq", f'equivalent Ls {EQ:.6e} H/sq']}),
    ('M13p', "M13's twin: a sheet listed under LumpedPort AND Superconductor: the port's class (not metal), no stop, "
     'the printed line (P3B-R28)', S, (), [(10, film(S))],
     {'LumpedPort': [{'Index': 1, 'R': 50.0, 'Attributes': [10], 'Direction': '+X'}],
      'Superconductor': [{'Attributes': [10], 'KineticInductance': LS}]},
     {10: ('NONE', 'OTHER', 'LumpedPort', 'PEC', 0.0)}, (0, 0, 0, 0, 0, 0), None,
     {'attribute': 10, 'contains': ['attribute 10 reads as LumpedPort', 'its Superconductor listing is ignored']}),
    ('M14', "the outer face's class by its word (decision 2494; W-c2-3): ZeroCharge OPEN, Absorbing OTHER, a word 7.1 "
     'does not list (SurfaceCurrent) OTHER, ZeroCharge with a Superconductor listing OPEN (P3B-R28), ZeroCharge with '
     'Absorbing OTHER, no word OPEN; a PEC film inside', S, (),
     [(10, film(S)), (12, plane(S, 0, 0)), (13, plane(S, 0, 1)), (16, plane(S, 1, 0)), (14, plane(S, 1, 1)),
      (15, plane(S, 2, 0))],
     {'PEC': {'Attributes': [10]}, 'ZeroCharge': {'Attributes': [12, 14, 15]},
      'Absorbing': {'Attributes': [13, 15], 'Order': 1},
      'SurfaceCurrent': [{'Index': 1, 'Attributes': [16], 'Direction': '+Z'}],
      'Superconductor': [{'Attributes': [14], 'KineticInductance': LS}]},
     {10: pec(), 12: OPEN, 13: ('NONE', 'OTHER', '', 'PEC', 0.0), 14: ('NONE', 'OPEN', 'PMC', 'PEC', 0.0),
      15: ('NONE', 'OTHER', '', 'PEC', 0.0), 16: ('NONE', 'OTHER', '', 'PEC', 0.0)}, (1, 0, 0, 0, 0, 2), None,
     {'attribute': 14, 'contains': ['attribute 14 reads as PMC', 'its Superconductor listing is ignored']}),
    ('M15a', 'C15 (P3B-R31): one film face carried twice, PEC and ZeroCharge (two kept triangles): refused by name',
     S, (), [((10, 20), film(S))], {'PEC': {'Attributes': [10]}, 'ZeroCharge': {'Attributes': [20]}},
     {10: pec(), 20: OPEN}, (1, 0, 0, 0, 0, 2), None, None),
    ('M15b', "C15's same-kind half (P3B-R31): one film face carried twice, both PEC (merged by P1): no stop, the note",
     S, (), [((10, 11), film(S))], {'PEC': {'Attributes': [10, 11]}}, {10: pec(), 11: pec()}, (1, 0, 0, 0, 0, 2),
     None, None),
    ('M16', 'a chamfered vertical edge (P3B-R32): the halves x - 2 >= y of the cubes (2, 0, k) left out, so the four '
     'chamfer faces are an OPEN outer face OFF the box (one TRUNC patch, flagged SIDE_UNREAD); a PEC film inside', S,
     {(2, 0, k, 'xy') for k in range(S[2])}, [(10, film(S))], {'PEC': {'Attributes': [10]}}, {10: pec(), 100: OPEN},
     (1, 0, 0, 0, 0, 2), None, None),
    ('M17', 'two parallel PEC films one cell apart, 12 cells long (package S-B, MINOR-3 of its review): at R = 0.4 a '
     "section claim's band holds the other film's edge (the device stage's homes read it)", M17N, (),
     [(10, on(2, 1, ((1, 13), (1, 3), (0, 2)))), (11, on(2, 1, ((1, 13), (4, 6), (0, 2))))],
     {'PEC': {'Attributes': [10, 11]}}, {10: pec(), 11: pec()}, (2, 0, 0, 0, 0, 96), None, None),
]


def main(out_dir):
    for name, about, n, removed, rules, bc, hand_classes, hand, refuses, note in CASES:
        verts, tets = grid(n, removed)
        tris = tag(verts, faces(tets), rules)
        classes = {UNTAGGED: OPEN, **hand_classes}
        record = expected(verts, tris, n, classes)
        counts = (record['n_conductors'], len(record['exterior']), len(record['joined']), len(record['alone']),
                  len(record['two_pieces_nodes']), record['metal_triangles'])
        assert counts == hand, (name, counts, hand)
        record = {'case': name, 'about': about, 'block': list(n), 'removed_cubes': sorted(list(c) for c in removed),
                  'materials': {str(a): dict(zip(('class', 'outer', 'word', 'law', 'ls'), c))
                                for a, c in sorted(hand_classes.items())},
                  **record, 'refusal': refuses, 'note': note}
        config = {'Problem': {'Type': 'Electrostatic'}, 'Model': {'Mesh': 'mesh.msh2', 'L0': 1e-6},
                  'Domains': {'Materials': [{'Attributes': [SUBSTRATE], 'Permittivity': 11.45},
                                            {'Attributes': [VACUUM], 'Permittivity': 1.0}]},
                  'Boundaries': bc}
        os.makedirs(os.path.join(out_dir, name), exist_ok=True)
        write_msh2(os.path.join(out_dir, name, 'mesh.msh2'), verts, tets, tris)
        for file, data in (('config.json', config), ('expected.json', record)):
            with open(os.path.join(out_dir, name, file), 'w') as out:
                # One line a key (valid JSON, readable in a diff).
                out.write('{\n' + ',\n'.join(f' {json.dumps(k)}: {json.dumps(v, sort_keys=True)}'
                                              for k, v in sorted(data.items())) + '\n}\n')
        print(f'{name}: {len(tets)} tetrahedra, {len(tris)} boundary triangles; counts {counts}')


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, '..', '..', 'data', 'identificationv2', 'metal'))
