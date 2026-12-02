"""Rewrite this analysis from ASTRA 0.0.14 to ASTRA 0.1.0, in place.

One-shot: run once on the 0.0.14 tree, then commit the result.

    uv run --no-project --with ruamel.yaml python tools/migrate_astra01.py

What it does, per ASTRA 0.1 (astra-spec 0.1.0rc3, docs/specification.md):

- `version` → `spec_version: "0.1.0"`, `name` → `label`; a file's `id` goes.
- inputs, outputs, decisions, options, findings and prior insights become maps
  keyed by id.
- Every `from:` goes. An inherited decision or input, and a re-exported
  output, is read where it is declared, by address: a file that reaches an
  element outside its own folder and below declares the folder under
  `analyses` (the root as `paper`), and lists and placeholders name the
  element through it (`paper.fiducial_catalog`, `catalog_processing.xi_reporting`).
- An input is one file. The catalogue family becomes one input per catalogue
  and the n(z) family one input per blind; an output that read a family
  lists every member.
- `default` goes; universes (root `universes/*.yaml` and the sub-analyses'
  files they bind) become the root's `universes`, each setting every decision
  by address. `baseline` is complete; the others derive from it.
- `excluded: true` + `excluded_reason` → `excluded: <reason>`;
  `location: {page: n}` → `location: {value: "page=n"}`; an insight's `notes`
  become its `description`; `created_at`, `derived` and evidence ids go.
- A recipe runs in the folder of its `astra.yaml`, so its commands name the
  root's scripts from there (`../../src/...`).
- `when:` (two outputs) goes. `xi_10000_bins`, whose command always measures
  the leakage-corrected catalog, loses the decision only its `when` used and
  has one result. ASTRA 0.1's switch would gate
  `validation.integration_grid_convergence` on the correction, but no
  astra-tools release reads switches yet (astra-spec 0.1.0rc3 added them).
"""

from __future__ import annotations

import io
import os
import re
from pathlib import Path

from ruamel.yaml import YAML
from ruamel.yaml.comments import CommentedMap as CM
from ruamel.yaml.comments import CommentedSeq as CS
from ruamel.yaml.scalarstring import DoubleQuotedScalarString

yaml = YAML()
yaml.preserve_quotes = True
yaml.width = 4096
yaml.indent(mapping=2, sequence=4, offset=2)

ROOT = Path(".")
KINDS = ("inputs", "outputs", "decisions", "findings", "prior_insights")

# The two input families, one input per file.
CATALOGS = {
    "catalog_v1_4_5": ("1.4.5", "Initial catalog: size cut r_h,gal/r_h,psf > 0.5."),
    "catalog_v1_4_6": ("1.4.6", "v1.4.6 catalog, whose footprint the published GLASS suite was drawn on."),
    "catalog_v1_4_6_3": ("1.4.6.3", "Size-cut catalog (fiducial): r_h,gal/r_h,psf > 0.707, with the v1.4.6.3 PSF-size fix."),
    "catalog_v1_4_8": ("1.4.8", "Masked catalog: the size-cut sample with stellar-halo masking (13% area loss)."),
    "catalog_v1_4_11_3": ("1.4.11.3", "Relaxed-flags catalog: the size-cut sample with relaxed SExtractor deblending flags (+26% n_eff)."),
}
NZ = {
    "nz_blind_a": ("A", "SOM-calibrated n(z) of the fiducial catalog, blind A."),
    "nz_blind_b": ("B", "SOM-calibrated n(z) of the fiducial catalog, blind B."),
    "nz_blind_c": ("C", "SOM-calibrated n(z) of the fiducial catalog, blind C."),
}
FAMILIES = {"shapepipe_v14_catalogs": list(CATALOGS), "redshift_distributions": list(NZ)}

specs: dict[tuple, CM] = {}
folders: dict[tuple, Path] = {}


def load(scope: tuple, folder: Path) -> None:
    doc = yaml.load((folder / "astra.yaml").read_text())
    specs[scope], folders[scope] = doc, folder
    for name, decl in (doc.get("analyses") or {}).items():
        load(scope + (name,), (folder / decl["path"]).resolve().relative_to(ROOT.resolve()))


def as_map(block) -> CM:
    """A list of elements keyed by `id`, as a map; a map loses its redundant ids."""
    if block is None:
        return CM()
    if isinstance(block, CS):
        out = CM()
        for i, item in enumerate(block):
            key = item.pop("id")
            out[key] = item
            if i in block.ca.items:
                out.ca.items[key] = [None, None, block.ca.items[i][0], None]
        return out
    for item in block.values():
        if isinstance(item, dict):
            item.pop("id", None)
    return block


def elems(scope: tuple, kind: str) -> CM:
    return specs[scope].get(kind) or CM()


def resolve(scope: tuple, ref: str, kinds: tuple) -> tuple:
    """The element a 0.0.14 reference names, following every `from`."""
    while ref.startswith("../"):
        scope, ref = scope[:-1], ref[3:]
    *path, eid = ref.split(".")
    scope = scope + tuple(path)
    if scope == () and eid in FAMILIES and "inputs" in kinds:
        return scope, "inputs", eid
    for kind in kinds:
        node = elems(scope, kind).get(eid)
        if node is not None:
            if "from" in node:
                nxt = ("decisions",) if kind == "decisions" else ("inputs", "outputs")
                return resolve(scope, node["from"], nxt)
            return scope, kind, eid
    raise KeyError(f"{'.'.join(scope)}: no {kinds} named {eid!r}")


needed: dict[tuple, dict[str, str]] = {}


def address(scope: tuple, target: tuple, eid: str) -> str:
    """How `scope`'s astra.yaml names `eid` of the analysis at `target`."""
    if target[: len(scope)] == scope:
        return ".".join(target[len(scope):] + (eid,))
    common = 0
    while common < min(len(scope), len(target)) and scope[common] == target[common]:
        common += 1
    if common == len(target):  # an ancestor
        name, decl = ("paper" if not target else target[-1]), target
        rest = ()
    else:
        decl = target[: common + 1]
        name, rest = decl[-1], target[common + 1:]
    rel = os.path.relpath(folders[decl], folders[scope])
    known = needed.setdefault(scope, {})
    assert known.get(name, rel) == rel, (scope, name, rel)
    known[name] = rel
    return ".".join((name,) + rest + (eid,))


def entries(scope: tuple, ref: str) -> list[str]:
    tgt, kind, eid = resolve(scope, ref, ("inputs", "outputs"))
    if tgt == () and kind == "inputs" and eid in FAMILIES:
        return [address(scope, (), m) for m in FAMILIES[eid]]
    return [address(scope, tgt, eid)]


def substitute(cmd, repl, rel: str):
    """Rewrite placeholders, and the root's `src/` as seen from the recipe's folder,
    keeping a folded scalar's folds."""
    pattern = re.compile(r"\{(inputs|decisions)\.([a-z0-9_.]+)\}|(?<![\w./-])src/")
    pieces, shifts, last = [], [], 0
    for m in pattern.finditer(cmd):
        new = repl(m) if m.group(1) else f"{rel}/src/"
        pieces += [cmd[last:m.start()], new]
        shifts.append((m.end(), len(new) - (m.end() - m.start())))
        last = m.end()
    pieces.append(cmd[last:])
    out = type(cmd)("".join(pieces))
    if hasattr(cmd, "fold_pos"):
        out.fold_pos = [p + sum(d for end, d in shifts if end <= p) for p in cmd.fold_pos]
    return out


def flow(items) -> CS:
    seq = CS(items)
    seq.fa.set_flow_style()
    return seq


def convert_decision(dec: CM) -> list:
    """Drop `default`, key options by id, fold the exclusion reason in. Returns the default."""
    default = dec.pop("default", None)
    dec["options"] = opts = as_map(dec["options"])
    for opt in opts.values():
        if opt is None:
            continue
        reason = opt.pop("excluded_reason", None)
        if opt.get("excluded") is True:
            opt["excluded"] = reason or "Excluded."
        elif "excluded" in opt and not opt["excluded"]:
            del opt["excluded"]
    for key in list(opts):
        if opts[key] is None:
            opts[key] = CM()
    return default


def convert_insight(scope: tuple, ins: CM) -> None:
    ins.pop("created_at", None)
    ins.pop("derived", None)
    notes = ins.pop("notes", None)
    if notes and "description" not in ins:
        ins["description"] = notes
    for ev in ins.get("evidence") or []:
        ev.pop("id", None)
        loc = ev.get("location")
        if isinstance(loc, dict) and "page" in loc:
            ev["location"] = CM(value=f"page={loc['page']}")
        if "artifact" in ev:
            tgt, _, eid = resolve(scope, ev["artifact"], ("outputs",))
            ev["artifact"] = address(scope, tgt, eid)


def spaced(text: str) -> str:
    """A blank line before each top-level key and each element of a section."""
    out, section, first = [], None, False
    for line in text.splitlines():
        top = re.match(r"([a-z_]+):", line)
        if top:
            section, first = top.group(1), True
            if section in KINDS + ("switches", "universes", "analyses") and out and out[-1] != "":
                out.append("")
        elif re.match(r"  [a-z][a-z0-9_]*:", line) and section in KINDS + ("switches", "universes"):
            if not first and out and out[-1] != "":
                out.append("")
            first = False
        out.append(line)
    return re.sub(r"\n{3,}", "\n\n", "\n".join(out) + "\n")


def main() -> None:
    load((), ROOT)
    for scope, doc in specs.items():
        for kind in KINDS:
            if kind in doc:
                doc[kind] = as_map(doc[kind])

    defaults: dict[tuple, str] = {}
    reexports = []  # (map, id) of every element that only names another
    renamed_outputs: dict[str, str] = {}  # root re-export id -> address

    for scope, doc in specs.items():
        # Decisions: inherited ones go; own ones are converted.
        for did in list(elems(scope, "decisions")):
            dec = doc["decisions"][did]
            if "from" in dec:
                reexports.append((doc["decisions"], did))
            else:
                defaults[(scope, did)] = convert_decision(dec)

    for scope, doc in specs.items():
        outputs = elems(scope, "outputs")
        for oid in list(outputs):
            out = outputs[oid]
            if "from" in out:
                tgt, _, eid = resolve(scope, out["from"], ("outputs",))
                if scope == ():
                    renamed_outputs[oid] = address((), tgt, eid)
                reexports.append((outputs, oid))
                continue
            emap: dict[str, list[str]] = {}
            new_inputs = CS()
            for ref in out.get("inputs") or []:
                emap[ref] = entries(scope, ref)
                new_inputs.extend(emap[ref])
            dmap = {}
            new_decisions = CS()
            for ref in out.get("decisions") or []:
                tgt, _, eid = resolve(scope, ref, ("decisions",))
                dmap[ref] = [address(scope, tgt, eid)]
                new_decisions.extend(dmap[ref])
            if "when" in out:
                del out["when"]
                if oid == "xi_10000_bins":
                    new_decisions = CS()
            if "inputs" in out:
                out["inputs"] = flow(new_inputs) if out["inputs"].fa.flow_style() else new_inputs
            if "decisions" in out:
                if new_decisions:
                    out["decisions"] = flow(new_decisions) if out["decisions"].fa.flow_style() else new_decisions
                else:
                    del out["decisions"]
            cmd = out["recipe"]["command"]

            def sub(m):
                kind, ref = m.group(1), m.group(2)
                table = emap if kind == "inputs" else dmap
                if ref not in table:
                    raise KeyError(f"{'.'.join(scope)}.{oid}: {{{kind}.{ref}}} is not listed")
                (new,) = table[ref]
                return "{" + kind + "." + new + "}"

            rel = os.path.relpath(ROOT, folders[scope])
            out["recipe"]["command"] = substitute(cmd, sub, rel) if scope else substitute(cmd, sub, ".")

        # Inputs: inherited ones go; the root's families become one input per file.
        inputs = elems(scope, "inputs")
        for iid in list(inputs):
            inp = inputs[iid]
            if "from" in inp:
                reexports.append((inputs, iid))
                continue
            inp.pop("type", None)
            src = inp.pop("source")
            if iid == "shapepipe_v14_catalogs":
                pos = list(inputs).index(iid)
                del inputs[iid]
                for k, (v, label) in reversed(CATALOGS.items()):
                    inputs.insert(pos, k, CM(label=f"ShapePipe v{v} cut catalog", description=label,
                                             path=f"data/v1.4.x/v{v}/unions_shapepipe_cut_struc_2024_v{v}.fits"))
                continue
            if iid == "redshift_distributions":
                pos = list(inputs).index(iid)
                del inputs[iid]
                for k, (b, label) in reversed(NZ.items()):
                    inputs.insert(pos, k, CM(label=f"n(z), blind {b}", description=label,
                                             path=f"data/nz/nz_SP_v1.4.6.3_{b}.txt"))
                continue
            inp["path"] = src

        for kind in ("findings", "prior_insights"):
            for ins in elems(scope, kind).values():
                convert_insight(scope, ins)

    for outputs, oid in reexports:
        del outputs[oid]

    # Universes, flattened to the root.
    def universe_sel(scope: tuple, name: str | None, sel: dict) -> None:
        own = {did: defaults[(scope, did)] for did in elems(scope, "decisions")}
        binds = {}
        if name:
            f = folders[scope] / "universes" / f"{name}.yaml"
            u = yaml.load(f.read_text())
            for did, opt in (u.get("decisions") or {}).items():
                tgt, _, eid = resolve(scope, did, ("decisions",))
                if tgt == scope:
                    own[eid] = opt
                else:
                    assert sel.get(address((), tgt, eid), opt) == opt, (scope, did)
            binds = {k: v.get("universe") for k, v in (u.get("analyses") or {}).items()}
        for did, opt in own.items():
            sel[address((), scope, did)] = opt
        for child in (specs[scope].get("analyses") or {}):
            universe_sel(scope + (child,), binds.get(child), sel)

    universes = CM()
    names = sorted(p.stem for p in (ROOT / "universes").glob("*.yaml"))
    names.remove("baseline")
    base = {}
    universe_sel((), "baseline", base)
    for name in ["baseline"] + names:
        u = yaml.load((ROOT / "universes" / f"{name}.yaml").read_text())
        sel = {}
        universe_sel((), name, sel)
        entry = CM()
        if u.get("label"):
            entry["label"] = u["label"]
        entry["description"] = u.get("description")
        if name == "baseline":
            entry["decisions"] = CM(sel)
        else:
            entry["derived_from"] = "baseline"
            entry["decisions"] = CM({k: v for k, v in sel.items() if base[k] != v})
        universes[name] = entry
    specs[()]["universes"] = universes

    # Declarations each file now needs, and the header.
    for scope, doc in specs.items():
        doc.pop("id", None)
        if "version" in doc:
            doc.insert(0, "spec_version", DoubleQuotedScalarString("0.1.0"))
            del doc["version"]
        if "name" in doc:
            pos = list(doc).index("name")
            doc.insert(pos, "label", doc.pop("name"))
        decls = doc.get("analyses") or CM()
        for name, decl in decls.items():
            decl["path"] = str(Path(decl["path"]))
        for name, rel in sorted(needed.get(scope, {}).items()):
            decls[name] = CM(path=rel)
        if decls:
            doc["analyses"] = decls
        for kind in KINDS:
            if kind in doc and not doc[kind]:
                del doc[kind]
        buf = io.StringIO()
        yaml.dump(doc, buf)
        (folders[scope] / "astra.yaml").write_text(spaced(buf.getvalue()))

    with open("work/notes/astra01-renamed-outputs.yaml", "w") as f:
        yaml.dump(CM(sorted(renamed_outputs.items())), f)


if __name__ == "__main__":
    main()
