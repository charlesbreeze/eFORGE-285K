"""Build the Illumina Infinium Mouse Methylation BeadChip (MM285) reference. See README.md for files and commands."""

from pathlib import Path
import tempfile
import argparse
import collections
import datetime
from genome import TwoBit
import reference_core as core

CANON = {"chr" + str(c) for c in range(1, 20)} | {"chrX", "chrY"}


def require(test, msg):
    if not test:
        raise ValueError(msg)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--inputs",
        type=Path,
        required=True,
        help="Directory containing the reference files listed in the README",
    )
    ap.add_argument(
        "--out", type=Path, default=Path("build/mouse"), help="New reference directory"
    )
    ap.add_argument(
        "--perl", help="Optional Perl executable to export a Storable copy of the bins"
    )
    args = ap.parse_args()
    out = args.out
    require(not out.exists(), "Use a new build directory")

    source = dict(
        manifest=args.inputs / "illumina-mouse-manifest.zip",
        atlas=args.inputs / "mouse-atlas-mm10.bed.gz",
        refgene=args.inputs / "mm10.refGene.txt.gz",
        chrom_sizes=args.inputs / "mm10.chrom.sizes",
        genome=args.inputs / "mm10.2bit",
    )
    missing = [f.name for f in source.values() if not f.is_file()]
    if missing:
        ap.error("Missing inputs: " + ", ".join(missing))
    core.SOURCES["genome"] = (
        "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.2bit"
    )
    sizes = {
        line.split()[0]: int(line.split()[1])
        for line in source["chrom_sizes"].read_text().splitlines()
        if line.strip()
    }
    genome = TwoBit(source["genome"])
    require(
        all(sizes[c] == genome.data[c][0] for c in CANON),
        "Chromosome size disagreement",
    )
    print("Reading the MM285 v1.0 A2 manifest", flush=True)
    probes, aliases, base = core.load_probes(source["manifest"], sizes)
    require(
        base["manifest_assay_rows"] == 287050 and len(probes) == 261600,
        "Unexpected MM285 A2 manifest",
    )
    loc = {(p["chrom"], p["pos"]) for p in probes.values()}
    require(len(loc) == len(probes), "Duplicate coordinate")
    for ch, pos in loc:
        require(
            genome.seq(ch, pos - 1, pos + 1) == "CG", f"Reference mismatch {ch}:{pos}"
        )

    # Retain the A2 class with a blanket manufacturer flag after sequence verification.
    checked = collections.defaultdict(list)
    for row in core.manifest_rows(source["manifest"]):
        if row["Probe_Type"] != "ch":
            continue
        ch, pos = "chr" + row["CHR"].removeprefix("chr"), int(row["MAPINFO"])
        require(
            row["MFG_Change_Flagged"] == "TRUE"
            and ch in CANON
            and genome.seq(ch, pos - 1, pos + 1) in ("CA", "CC", "CT"),
            "Invalid A2 position for " + row["IlmnID"],
        )
        checked[ch, pos].append(row)
    count = sum(map(len, checked.values()))
    require(len(checked) == 867 and count == 938, "Unexpected A2 manifest revision")
    for xy, rows in sorted(checked.items()):
        require(xy not in loc, "Conflicting position")
        require(
            len({core.cgi_context(row) for row in rows}) == 1,
            "Inconsistent island annotations",
        )
        # This short name denotes two adjacent positions. Preserve the original short-name mapping.
        name = min(
            row["IlmnID"] if row["Name"] == "cg36065940" else row["Name"]
            for row in rows
        )
        require(name not in probes, "Conflicting probe name")
        island, context = core.cgi_context(rows[0])
        probes[name] = dict(
            chrom=xy[0],
            pos=xy[1],
            gene="IGR",
            cgi=island,
            context=context,
            features=set(),
            genes=set(),
        )
        for row in rows:
            for alias in (row["IlmnID"], row["Name"]):
                if alias != "cg36065940":
                    require(
                        aliases.setdefault(alias, name) == name,
                        "Ambiguous probe alias " + alias,
                    )
    require(set(aliases.values()) == set(probes), "Incomplete probe mapping")

    eligible = base["eligible_assay_rows_before_collapse"] + count
    require(
        len(probes) == 262467 and eligible == 263102,
        "Unexpected reference size. Check input versions.",
    )
    c = collections.Counter(
        manifest_assay_rows=base["manifest_assay_rows"],
        eligible_assay_rows=eligible,
        excluded_assay_rows=base["manifest_assay_rows"] - eligible,
        collapsed_assays=eligible - len(probes),
        analysis_universe_loci=len(probes),
        joint_bins=21,
    )
    del loc, checked
    index = core.point_index(probes)
    c.update(core.annotate_genes(probes, index, source["refgene"]))
    print("Resolving 197 atlas memberships", flush=True)
    samples, bits, counts = core.atlas_overlaps(
        probes, index, source["atlas"], sizes, 197
    )
    c.update(counts)
    meta = dict(
        platform="MM285_A2",
        assembly="mm10",
        built_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        gene_priority=core.GENES,
        matching="RefSeq region x island context",
        include_manufacturer_flagged="Only sequence-verified A2 exceptions",
        counts=dict(c),
        inputs={
            k: dict(file=v.name, url=core.SOURCES[k], sha256=core.digest(v))
            for k, v in source.items()
        },
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "reference"
        dest.mkdir()
        core.write_reference(
            dest, probes, aliases, index, samples, bits, meta, args.perl
        )
        dest.rename(out)
    print("Wrote", out, flush=True)


if __name__ == "__main__":
    main()
