# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The Palace configuration of a 2D section leg: Electrostatic, the response matrix over the
drive set.

Sources (PrescribedPotential on the wall, attribute 1), one per drive: a LIFT holds its
group's metal at 1 V (TerminalAttributes) with its wall trace; a MODE holds every metal at 0
V with its trace; an optional DEVICE source (a comparison, not part of the model) holds its
driven groups at 1 V with the device's wall potential. The reference group's metal is
Ground. Interface energies: one Dielectric entry per interface type of the owned cell (thin:
the metal line once as MS and once as MA), localized at the owned MS line's ends within R.
Units: the mesh in um (L0 1e-6), Lc 1 um: a reported energy (J) is that of a 1-um slice.
"""

import json

TYPE_OF = {"SA": "SA", "FSA": "SA", "MS": "MS", "FMS": "MS", "MA": "MA", "FMA": "MA"}
METAL = ("MS", "MA", "METAL", "FMS", "FMA", "FMETAL")
TYPES = ("SA", "MS", "MA")


def parse_attr(name):
    t, g, o = name.split(":")
    return t, int(g), int(o)


def metal_attrs(rec, group):
    """The boundary attributes of the metal lines of one group."""
    out = []
    for n, i in rec["attributes"].items():
        t, g, _ = parse_attr(n)
        if t in METAL and g == group:
            out.append(i)
    return sorted(out)


def dielectric_entries(rec, full=False):
    """[(index, [attributes], type, sheet, owned)]: one entry per interface type of the own
    sheet's OWNED cell (the stored response, S1.59); with full, also the own sheet's rest
    and the facing sheet (information). Order: SA, MS, MA."""
    grp = {}
    for n, i in rec["attributes"].items():
        t, g, o = parse_attr(n)
        types = (
            [TYPE_OF[t]] if t in TYPE_OF else (["MS", "MA"] if t.endswith("METAL") else [])
        )
        for ty in types:
            sheet = "facing" if t.startswith("F") else "own"
            if full or (sheet == "own" and o == 1):
                grp.setdefault((sheet != "own", 1 - o, TYPES.index(ty)), []).append(i)
    keys = sorted(grp)
    return [
        (k + 1, sorted(grp[key]), TYPES[key[2]], "facing" if key[0] else "own", 1 - key[1])
        for k, key in enumerate(keys)
    ]


def potentials(rec, sources):
    """The PrescribedPotential entries: sources = [(DataFile path, group(s) at 1 V or
    None)]."""
    pots = []
    for i, (trace, grp) in enumerate(sources, start=1):
        p = {"Index": i, "Attributes": [1], "DataFile": str(trace)}
        if grp is not None:
            held = grp if isinstance(grp, list) else [grp]
            p["TerminalAttributes"] = sorted(j for g_ in held for j in metal_attrs(rec, g_))
        pots.append(p)
    return pots


def dielectrics(smp, rec):
    """One Dielectric entry per owned interface type; Palace's response-matrix path reports
    LOCALIZED entries only, so each is localized at the owned MS line's ends within R and
    its stored value is the entry's Q_total (its whole attributes). The per-segment table
    surface-Q-edge-local.csv is not a record of a section (build.RECORD_FILES): it is not
    written (SaveLocalEdgeEnergy false, as devcut.configure's legs), since Palace measures
    it once a source on the volume near the edges (most of a leg's post-processing)."""
    entries = dielectric_entries(rec)
    ms = sorted(
        i for e in entries if e[2] == "MS" and e[3] == "own" and e[4] == 1 for i in e[1]
    )
    out = []
    for k, a_, ty, _, _ in entries:
        d = {"Index": k, "Attributes": a_, "Type": ty}
        d.update(Thickness=smp["layers"][ty][0], Permittivity=smp["layers"][ty][1])
        d.update(EdgeAttributes=ms, EdgeDistances=[smp["R"]], LocalizeEdgeEnergy=True)
        d.update(SaveLocalEdgeEnergy=False)
        d.update(EdgeFrameNormal=[0.0, 1.0, 0.0], EdgeExcludeAttributes=[1])
        out.append(d)
    return out


LINEAR = {
    "Type": "MUMPS",
    "KSPType": "CG",
    "Tol": 1.0e-12,
    "MaxIts": 50,
    "MGMaxLevels": 1,
    "EstimatorTol": 1.0,
    "EstimatorMaxIts": 1,
    "EstimatorMG": False,
}


def config(smp, rec, mesh, sources, out_dir, order=4, eps_air=1.0):
    """The Palace configuration of one leg: sources in drive order (potentials())."""
    subs = [1, 3] if smp["facing"] is not None else [1]
    materials = [{"Attributes": subs, "Permittivity": smp["eps_sub"]}]
    materials.append({"Attributes": [2], "Permittivity": eps_air})
    energy = [{"Index": 1, "Attributes": subs}, {"Index": 2, "Attributes": [2]}]
    es = {"Save": 0, "ResponseMatrix": True, "AggregateResponseMatrix": True}
    return {
        "Problem": {"Type": "Electrostatic", "Verbose": 1, "Output": str(out_dir)},
        "Model": {"Mesh": str(mesh), "L0": 1.0e-6, "Lc": 1.0},
        "Domains": {"Materials": materials, "Postprocessing": {"Energy": energy}},
        "Boundaries": {
            "Ground": {"Attributes": metal_attrs(rec, smp["reference"])},
            "PrescribedPotential": potentials(rec, sources),
            "Postprocessing": {"Dielectric": dielectrics(smp, rec)},
        },
        "Solver": {
            "Order": order,
            "Device": "CPU",
            "Electrostatic": es,
            "Linear": dict(LINEAR),
        },
    }


def write(path, cfg):
    with open(path, "w") as f:
        json.dump(cfg, f, indent=1, sort_keys=True)
