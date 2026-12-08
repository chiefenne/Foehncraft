"""Write the built-in hydrogen and ammonia mechanisms of stage H0
(crates/foehncraft-flow/data/mechanisms/konnov-h2.yaml and konnov-nh3.yaml)
from the detailed NH3 model of Lund University.

Source: Upasana P. Padhi and Alexander A. Konnov, "A detailed chemical
kinetic model of NH3 combustion", Zenodo (2026), doi 10.5281/zenodo.19725531,
licence CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/): the files
Mech_2026.txt, Therm.dat and Trans.txt (CHEMKIN format), 44 species and 428
reactions. Data only, no code.

Steps (both outputs record the changes, as CC BY asks):

1. Convert the three CHEMKIN files one to one to the YAML format of D103
   with the ck2yaml converter of the Cantera library (BSD licence; the tool
   that converted GRI-Mech 3.0 as well), with `--permissive`, which turns
   the reactions that emit a photon (NO2* => NO2 + hv and the like) into
   irreversible reactions without the photon:

       pip install cantera
       ck2yaml --permissive --input=Mech_2026.txt --thermo=Therm.dat \\
           --transport=Trans.txt --output=lu-nh3-full.yaml

2. Run this script on that file:

       python3 tools/data/konnov_mechanisms.py lu-nh3-full.yaml crates/foehncraft-flow/data/mechanisms

   - konnov-nh3: the ground-state species of the model (the electronically
     excited species of its chemiluminescence part, O(1D), OH*, O2*, NH*,
     NH2*, N2(A), NO(A) and NO2*, are left out, and helium, which the
     solver has no element data for) and every reaction among them;
   - konnov-h2: the hydrogen-oxygen part, the species of H and O alone with
     N2 and AR as bath gases, and every reaction among them.

   Third-body efficiencies of species left out are dropped (they cannot
   take part). No rate, thermo or transport number is changed.
"""

import re
import sys
from pathlib import Path

import yaml

EXCITED = {"O(1D)", "OH*", "O2*", "NH*", "NH2*", "N2(A)", "NO(A)", "NO2*"}
NO_ELEMENT_DATA = {"HE"}
H2_SET = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "O3", "AR", "N2"]

CITATION = (
    "U. P. Padhi, A. A. Konnov, \"A detailed chemical kinetic model of NH3\n"
    "# combustion\", Zenodo (2026), doi 10.5281/zenodo.19725531, CC BY 4.0"
)


class Yaml12Loader(yaml.SafeLoader):
    """YAML 1.2 booleans only: PyYAML reads the species name NO as False."""


Yaml12Loader.yaml_implicit_resolvers = {
    k: [(tag, rx) for tag, rx in v if tag != "tag:yaml.org,2002:bool"]
    for k, v in yaml.SafeLoader.yaml_implicit_resolvers.items()
}
Yaml12Loader.add_implicit_resolver(
    "tag:yaml.org,2002:bool",
    re.compile(r"^(?:true|True|TRUE|false|False|FALSE)$"),
    list("tTfF"),
)


class FlowDumper(yaml.SafeDumper):
    """Leaf mappings and lists of numbers in flow style, as ck2yaml writes."""


def _repr_dict(dumper, data):
    flow = all(not isinstance(v, (dict, list)) for v in data.values())
    return dumper.represent_mapping("tag:yaml.org,2002:map", data, flow_style=flow)


def _repr_list(dumper, data):
    flow = all(not isinstance(v, (dict, list)) for v in data) or all(
        isinstance(v, list) and all(not isinstance(x, (dict, list)) for x in v) for v in data
    )
    return dumper.represent_sequence("tag:yaml.org,2002:seq", data, flow_style=flow)


def _repr_str(dumper, data):
    if "\n" in data:
        return dumper.represent_scalar("tag:yaml.org,2002:str", data, style="|")
    # names YAML 1.1 would read as booleans or numbers are quoted
    if data in ("NO", "N", "Y", "yes", "no", "on", "off", "ON", "OFF"):
        return dumper.represent_scalar("tag:yaml.org,2002:str", data, style='"')
    return dumper.represent_scalar("tag:yaml.org,2002:str", data)


FlowDumper.add_representer(dict, _repr_dict)
FlowDumper.add_representer(list, _repr_list)
FlowDumper.add_representer(str, _repr_str)


def species_of(equation):
    """The species of an equation (coefficients, +, M and arrows removed)."""
    out = set()
    for tok in equation.replace("(+M)", " ").replace("(+ M)", " ").split():
        if tok in ("+", "<=>", "=>", "=", "<=", "M"):
            continue
        if re.fullmatch(r"[0-9.]+", tok):
            continue
        m = re.fullmatch(r"([0-9.]+)(.+)", tok)
        if m and not tok[0].isalpha():
            tok = m.group(2)
        out.add(tok)
    return out


def subset(doc, keep, name, what):
    keep = list(keep)
    kept = set(keep)
    species = [s for s in doc["species"] if s["name"] in kept]
    missing = kept - {s["name"] for s in species}
    if missing:
        raise SystemExit(f"{name}: species not in the source: {sorted(missing)}")
    reactions = []
    for r in doc["reactions"]:
        if not species_of(r["equation"]) <= kept:
            continue
        r = dict(r)
        r.pop("note", None)
        if "efficiencies" in r:
            r["efficiencies"] = {k: v for k, v in r["efficiencies"].items() if k in kept}
            if not r["efficiencies"]:
                del r["efficiencies"]
        reactions.append(r)
    elements = sorted({e for s in species for e in s["composition"]})
    elements = [e for e in ["O", "H", "N", "Ar"] if e in elements]
    out = {
        "description": (
            f"{what}\n"
            "Adapted from the detailed NH3 model of Lund University: "
            "U. P. Padhi, A. A. Konnov, 'A detailed chemical kinetic model of NH3 "
            "combustion', Zenodo (2026), doi 10.5281/zenodo.19725531, licence CC BY 4.0. "
            "Written for Foehncraft (stage H0) by tools/data/konnov_mechanisms.py."
        ),
        "units": doc["units"],
        "phases": [
            {
                "name": name,
                "thermo": "ideal-gas",
                "elements": elements,
                "species": keep,
                "kinetics": "gas",
                "transport": "mixture-averaged",
                "explicit-third-body-duplicates": "mark-duplicate",
                "state": {"T": 300.0, "P": "1 atm"},
            }
        ],
        "species": species,
        "reactions": reactions,
    }
    return out


def header(name, what, removed):
    return (
        f"# {name}: {what}\n"
        f"# Adapted from {CITATION}\n"
        "# (https://creativecommons.org/licenses/by/4.0/). Changes: converted from\n"
        "# CHEMKIN to the YAML format of D103 by ck2yaml (--permissive: the photon\n"
        "# of the light-emitting reactions removed); " + removed + "\n"
        "# efficiencies of species left out dropped. No rate, thermo or transport\n"
        "# number is changed. Data only, no code. Built-in mechanism of Foehncraft\n"
        "# (stage H0), written by tools/data/konnov_mechanisms.py.\n"
    )


def main(src, outdir):
    with open(src) as f:
        doc = yaml.load(f, Loader=Yaml12Loader)
    names = [s["name"] for s in doc["species"]]
    nh3 = [n for n in names if n not in EXCITED | NO_ELEMENT_DATA]
    # the closure species N2 last
    nh3 = [n for n in nh3 if n != "N2"] + ["N2"]
    sets = [
        (
            "konnov-nh3",
            "ammonia, hydrogen and their blends with air, NOx included "
            f"({len(nh3)} ground-state species)",
            nh3,
            "only the ground-state species kept (excited species and HE left out);",
        ),
        (
            "konnov-h2",
            "hydrogen and oxygen with N2 and AR as bath gases "
            f"({len(H2_SET)} species)",
            H2_SET,
            "only the species of H and O with N2 and AR kept;",
        ),
    ]
    for name, what, keep, removed in sets:
        out = subset(doc, keep, name, what)
        text = header(name, what, removed) + yaml.dump(
            out, Dumper=FlowDumper, sort_keys=False, width=100, allow_unicode=True
        )
        path = Path(outdir) / f"{name}.yaml"
        path.write_text(text)
        print(f"{path}: {len(out['species'])} species, {len(out['reactions'])} reactions")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
