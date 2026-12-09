"""Reference evidence, optional outgroup display trees and anchor-based splits."""

from collections import defaultdict
import hashlib
import re

from Bio import Phylo

from scripts.make_itol_annotations import write_reference_styles, write_reference_symbols
from .inputs import tsv_rows, tsv_writer
from .phylogeny import nodes, read_tree


def descendants(node):
    pending = [node]
    while pending:
        branch = pending.pop()
        if branch.clades:
            pending.extend(branch.clades)
        else:
            yield branch.name


def eligible_edges(tree, anchors):
    sizes = {}
    anchored = {}
    ordered = list(nodes(tree))
    for node in reversed(ordered):
        if node.clades:
            sizes[node] = sum(sizes[child] for child in node.clades)
            anchored[node] = sum(anchored[child] for child in node.clades)
        else:
            sizes[node] = 1
            anchored[node] = int(node.name in anchors)
    for node in ordered[1:]:
        if anchored[node] == len(anchors):
            yield sizes[node], node, False
        elif not anchored[node]:
            yield sizes[tree.root] - sizes[node], node, True


def split_key_map(tree):
    fingerprints = {}
    result = {}
    ordered = list(nodes(tree))
    for node in reversed(ordered):
        if not node.clades:
            fingerprints[node] = int.from_bytes(hashlib.blake2b(
                node.name.encode(), digest_size=16).digest())
        else:
            combined = 0
            for child in node.clades:
                combined ^= fingerprints[child]
            fingerprints[node] = combined
    total = fingerprints[tree.root]
    for node in ordered[1:]:
        value = fingerprints[node]
        result[node] = min(value, total ^ value)
    return result


def display_root(tree, tips, anchors, path):
    if not anchors or not anchors < tips:
        raise ValueError("Outgroup IDs must be present in the tree and form a nonempty proper subset")
    matches = [(node, complement) for size, node, complement in eligible_edges(tree, anchors)
               if size == len(anchors)]
    if not matches:
        raise ValueError("Outgroup IDs do not define one side of an unrooted tree edge")
    boundary, complement = matches[0]
    supports = {}
    for node, split in split_key_map(tree).items():
        if node.clades and (node.confidence is not None or node.name is not None):
            support = (node.confidence, node.name)
            if split in supports and supports[split] != support:
                raise ValueError("Cannot preserve conflicting support labels on the same split")
            supports[split] = support

    tree.root_with_outgroup(boundary, outgroup_branch_length=0.0)
    if complement:
        tree.root.clades.reverse()
    if set(descendants(tree.root.clades[0])) != anchors:
        tree.root.clades.reverse()
    if set(descendants(tree.root.clades[0])) != anchors:
        raise ValueError("Rerooting failed to recover the requested outgroup")
    updated = split_key_map(tree)
    if not supports.keys() <= set(updated.values()):
        raise ValueError("Rerooting changed one or more originally supported splits")
    labels = supports.copy()

    for node, split in sorted(updated.items(), key=lambda entry: (entry[0].branch_length or 0),
                              reverse=True):
        if node.clades:
            node.confidence, node.name = labels.pop(split, (None, None))
    tree.root.confidence = tree.root.name = None
    Phylo.write(tree, path, "newick", format_confidence="%.12g", format_branch_length="%.12g")


def references(mapping, metadata):
    baits = {row["normalized_id"]: row for row in mapping if row["source"] == "bait"}
    if metadata is None:
        return [{"tree_id": ident, "evidence_level": "uncertain"} for ident in baits]
    tree_rows = {row["normalized_id"]: row for row in mapping}
    aliases = defaultdict(list)
    for row in mapping:
        aliases[row["original_id"]].append(row)
    result = {}
    for row in tsv_rows(metadata, ("tree_id",)):
        ident = row["tree_id"]
        flag = row.get("use_as_bait", "").casefold()
        if flag not in {"", "yes", "no", "true", "false", "1", "0"}:
            raise ValueError(f"{metadata}: invalid use_as_bait for {ident!r}")
        marked_bait = flag in {"yes", "true", "1"}
        matches = [tree_rows[ident]] if ident in tree_rows else aliases[ident]
        if marked_bait:
            matches = [item for item in matches if item["normalized_id"] in baits]
        if len(matches) != 1:
            raise ValueError(f"{metadata}: reference ID is missing or ambiguous: {ident!r}")
        normalized = matches[0]["normalized_id"]
        if normalized in result:
            raise ValueError(f"{metadata}: duplicate reference {normalized}")
        result[normalized] = {**row, "tree_id": normalized,
                              "evidence_level": row.get("evidence_level") or "uncertain"}
    for ident in baits:
        result.setdefault(ident, {"tree_id": ident, "evidence_level": "uncertain"})
    return list(result.values())


def candidate_splits(directory, tree, tips, groups):
    claimed = {}
    names = set()
    summary = []
    strips = []
    for group in tsv_rows(groups, ("clade_id", "anchors", "color", "label")):
        ident = group["clade_id"]
        color = group["color"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", ident) or ident in names:
            raise ValueError(f"{groups}: invalid or duplicate group identifier {ident!r}")
        if not re.fullmatch(r"#[a-fA-F0-9]{6}", color):
            raise ValueError(f"{groups}: use a #RRGGBB color for {ident}")
        names.add(ident)
        anchors = {anchor.strip() for anchor in group["anchors"].split(";") if anchor.strip()}
        if len(anchors) < 2 or not anchors < tips:
            raise ValueError(f"{groups}: {ident} requires at least two distinct present tip IDs "
                             "and at least one tip outside the anchors")
        best = len(tips)
        matches = []
        for size, node, complement in eligible_edges(tree, anchors):
            if size < best:
                best = size
                matches = []
            if size == best:
                matches.append((node, complement))
        if not matches:
            raise ValueError(f"{ident}: no split includes all anchor IDs")
        alternatives = []
        seen = set()
        for node, complement in matches:
            descendants_set = set(descendants(node))
            members = tips - descendants_set if complement else descendants_set
            frozen = frozenset(members)
            if frozen not in seen:
                alternatives.append((node, members))
                seen.add(frozen)
        for index, (node, members) in enumerate(alternatives, 1):
            filename = f"{ident}_members.txt" if len(alternatives) == 1 else f"{ident}_alternative_{index}.txt"
            (directory / filename).write_text("".join(f"{tip}\n" for tip in sorted(members)))
            summary.append({"clade_id": ident, "alternative": index, "alternatives": len(alternatives),
                            "anchors": group["anchors"], "members": best, "total_tips": len(tips),
                            "support": node.confidence if node.confidence is not None else node.name or "",
                            "file": filename})
        if len(alternatives) == 1:
            for tip in sorted(alternatives[0][1]):
                if tip in claimed:
                    raise ValueError(f"Candidate groups overlap at {tip}: {ident} and {claimed[tip]}")
                claimed[tip] = ident
                strips.append((tip, color, group["label"] or ident))
    with (directory / "candidate_splits.tsv").open("w", encoding="utf-8", newline="") as handle:
        tsv_writer(handle, ["clade_id", "alternative", "alternatives", "anchors", "members",
                            "total_tips", "support", "file"]).writerows(summary)
    if strips:
        with (directory / "candidate_groups.itol.txt").open("w", encoding="utf-8") as handle:
            handle.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tCandidate splits\n"
                         "COLOR\t#7B2CBF\nDATA\n")
            for row in strips:
                handle.write("\t".join(row) + "\n")
    return len(names), sum(row["alternative"] == 2 for row in summary)


def annotate(run, directory, source, mapping_path, args):
    tree, tips = read_tree(source)
    mapping = list(tsv_rows(mapping_path, ("normalized_id", "source", "original_id")))
    mapping_ids = [row["normalized_id"] for row in mapping]
    if len(set(mapping_ids)) != len(mapping_ids) or not tips.issubset(mapping_ids):
        raise ValueError("Sequence mapping has duplicate IDs or omits tree tips")
    refs = references(mapping, args.references)
    retained = [row for row in refs if row["tree_id"] in tips]
    if len(retained) < len(refs):
        run.event(event="warning", stage=run.current,
                  message="Some reference IDs were excluded by alignment trimming",
                  ids=[row["tree_id"] for row in refs if row["tree_id"] not in tips])
    write_reference_styles(directory / "references.styles.txt", "BoneMeal", retained)
    write_reference_symbols(directory / "references.symbols.txt", "BoneMeal", retained)
    with (directory / "tree_metadata.tsv").open("w", encoding="utf-8", newline="") as handle:
        ref_ids = {row["tree_id"]: row for row in retained}
        columns = ["tree_id", "source", "proteome", "species", "assembly", "original_id",
                   "locus_id", "evidence_level"]
        writer = tsv_writer(handle, columns)
        for row in mapping:
            ident = row["normalized_id"]
            if ident in tips:
                reference = ref_ids.get(ident, {})
                metadata = {key: row.get(key, "") for key in columns}
                metadata.update(tree_id=ident, species=row.get("species") or reference.get("species", ""),
                                evidence_level=reference.get("evidence_level", ""))
                writer.writerow(metadata)
    if args.candidate_groups:
        groups, ambiguous = candidate_splits(directory, tree, tips, args.candidate_groups)
        if ambiguous:
            run.event(event="warning", stage=run.current,
                      message=f"{ambiguous} candidate group(s) have tied minimum splits")
    else:
        groups = ambiguous = 0
    if args.outgroup:
        output = directory / "outgroup_rooted.nwk"
        display_root(tree, tips, set(args.outgroup), output)
        _, rooted_tips = read_tree(output)
        if rooted_tips != tips:
            raise ValueError("Outgroup display tree changed tree tip IDs")
    return {"references": len(retained), "candidate_groups": groups,
            "ambiguous_groups": ambiguous, "display_outgroup": args.outgroup}

