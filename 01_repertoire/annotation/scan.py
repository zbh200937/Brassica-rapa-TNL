"""Inventory NLR loci and TNL domain architectures in matched Brassica assemblies."""

import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import re
import shlex
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

PILOT = ("DH40", "ECD04", "Chiifu", "Z1")
CONTROLS = {
    "DH40": ("DH40A08G013380", "A08", 19811094, 19816802),
    "ECD04": ("BraA03g012133E", "A03", 24954360, 24958968),
}
PROFILES = {
    "PF00931.30": "N",
    "PF01582.27": "T",
    "PF05659.18": "R",
    "PF00560.41": "L",
    "PF07725.19": "L",
    "PF13306.14": "L",
    "PF13855.14": "L",
}
RESOURCES = {
    "hmm": "resources/pfam/tnl.hmm",
    "ref": "resources/refplantnlr/RefPlantNLR-481.faa",
    "jar": "resources/nlr-annotator/NLR-Annotator-v2.0.jar",
    "mot": "resources/nlr-annotator/mot.txt",
    "store": "resources/nlr-annotator/store.txt",
}
BLAST_COLUMNS = (
    "qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen stitle"
)
BIOLOGICAL_BLOCKERS = {
    "internal_stop",
    "cds_not_multiple_of_3",
    "ambiguous_cds",
    "translation_length",
    "gene_parent_unresolved",
    "empty_translation",
}


@dataclass(frozen=True)
class Interval:
    chrom: str
    start: int
    end: int
    strand: str

    def bed(self, name):
        return (self.chrom, self.start, self.end, name, 0, self.strand)

    def gff_coordinates(self):
        return (self.chrom, self.start + 1, self.end, self.strand)


@dataclass(frozen=True)
class Domain:
    accession: str
    start: int
    end: int
    hmm_start: int
    hmm_end: int
    hmm_length: int
    sequence_bits: float
    domain_bits: float
    independent_e: float


def tsv_rows(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def write_tsv(path, header, rows):
    with path.open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        if header:
            writer.writerow(header)
        writer.writerows(rows)


def write_json(path, data):
    temporary = path.with_name(path.name + ".part")
    temporary.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    temporary.replace(path)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def inside(root, relative_path):
    path = (root / relative_path).resolve(strict=True)
    if not path.is_relative_to(root) or not path.is_file():
        raise ValueError(f"Expected a project file: {relative_path}")
    return path


def validate_inputs(root, requested, all_annotated):
    rows = tsv_rows(root / "assemblies.tsv")
    pairs = {}
    for row in rows:
        sample = row["sample"]
        if not all_annotated and sample not in (requested or PILOT):
            continue
        if (
            not re.fullmatch(r"[A-Za-z0-9_.-]+", sample)
            or sample in {".", ".."}
            or sample in pairs
        ):
            raise ValueError(f"Invalid or duplicate accession: {sample}")
        pairs[sample] = {}
        for kind in ["genome", "annotation"]:
            path = inside(root, row[kind])
            pairs[sample][kind] = dict(
                sample=sample,
                assembly=row["assembly"],
                kind=kind,
                path=row[kind],
                sha256=sha256(path),
                bytes=path.stat().st_size,
            )
    if not pairs or (requested and set(requested) != set(pairs)):
        raise ValueError("No matching FASTA/GFF pair")
    resources = {key: inside(root, value) for key, value in RESOURCES.items()}
    ledger = {RESOURCES[key]: sha256(path) for key, path in resources.items()}
    check_hmm_profiles(resources["hmm"])
    with resources["ref"].open() as source:
        if sum(line.startswith(">") for line in source) != 481:
            raise ValueError("RefPlantNLR FASTA does not contain the expected 481 records")
    return pairs, resources, {path: ledger[path] for path in RESOURCES.values()}


def check_hmm_profiles(path):
    seen = {}
    for block in path.read_text().split("//"):
        if not block.strip():
            continue
        accessions = re.findall(r"^ACC\s+(\S+)", block, flags=re.MULTILINE)
        scores = re.findall(r"^GA\s+(\S+)\s+([^;\s]+);", block, flags=re.MULTILINE)
        if len(accessions) != 1 or len(scores) != 1 or accessions[0] in seen:
            raise ValueError(f"Expected one accession and two GA scores per Pfam model: {path}")
        seen[accessions[0]] = tuple(map(float, scores[0]))
    if set(seen) != set(PROFILES):
        raise ValueError(f"Unexpected model versions in {path}: {sorted(seen)}")


def open_text(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def fasta_entries(path):
    identifier, fragments = None, []
    with open_text(path) as source:
        for line in source:
            if line.startswith(">"):
                if identifier is not None:
                    yield identifier, "".join(fragments)
                identifier, fragments = line[1:].split()[0], []
            elif line.strip():
                if identifier is None:
                    raise ValueError(f"Sequence precedes FASTA header: {path}")
                fragments.append(line.strip())
    if identifier is not None:
        yield identifier, "".join(fragments)


def read_fasta(path, allow_empty=False):
    records = {}
    for identifier, sequence in fasta_entries(path):
        if (not sequence and not allow_empty) or identifier in records:
            raise ValueError(f"Empty or duplicate FASTA record {identifier}: {path}")
        records[identifier] = sequence.upper()
    if not records:
        raise ValueError(f"No FASTA records in {path}")
    return records


def fasta_lengths(path):
    lengths = {}
    for identifier, sequence in fasta_entries(path):
        if identifier in lengths or not sequence:
            raise ValueError(f"Duplicate or empty assembly sequence: {identifier}")
        lengths[identifier] = len(sequence)
    if not lengths:
        raise ValueError(f"Empty assembly: {path}")
    return lengths


def attributes(value):
    return dict(item.split("=", 1) for item in value.split(";") if "=" in item)


def gff_features(path):
    with path.open() as source:
        for line in source:
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Invalid GFF feature in {path}: {line.rstrip()}")
            yield (
                fields[2],
                Interval(fields[0], int(fields[3]) - 1, int(fields[4]), fields[6]),
                attributes(fields[8]),
            )


def validate_interval(interval, lengths):
    if not (0 <= interval.start < interval.end <= lengths.get(interval.chrom, 0)):
        raise ValueError(f"Interval outside the assembly: {interval}")


def inspect_source_gff(path, lengths):
    ids, cds_parents = {}, set()
    for feature, interval, attrs in gff_features(path):
        validate_interval(interval, lengths)
        if feature == "CDS":
            cds_parents.update(p for p in attrs.get("Parent", "").split(",") if p)
        if feature in {"gene", "mRNA", "transcript"} and attrs.get("ID"):
            key = attrs["ID"]
            if key in ids and ids[key] != (feature, interval):
                raise ValueError(f"GFF gene/transcript ID describes different records: {key}")
            ids[key] = (feature, interval)
    return cds_parents


def load_models(gff, transcripts, lengths):
    genes, locations, parents, cds = {}, {}, {}, defaultdict(list)
    for feature, interval, attrs in gff_features(gff):
        validate_interval(interval, lengths)
        identifier = attrs.get("ID")
        if feature == "gene" and identifier:
            genes[identifier] = interval
        elif feature == "CDS":
            for parent in attrs.get("Parent", "").split(","):
                if parent in transcripts:
                    cds[parent].append(interval)
        elif identifier in transcripts:
            if identifier in locations:
                raise ValueError(f"Duplicate transcript in gffread output: {identifier}")
            locations[identifier] = interval
            parent = attrs.get("Parent") or attrs.get("geneID") or attrs.get("gene_id")
            parents[identifier] = parent if parent and "," not in parent else None

    # Some GFFs put CDS directly under a gene ID. Retain a provisional model.
    for tx in set(transcripts) - set(locations):
        if tx in genes and cds.get(tx):
            locations[tx], parents[tx] = genes[tx], None
    if set(locations) != set(transcripts) or set(cds) != set(transcripts):
        raise ValueError(
            "Transcript IDs differ among gffread protein, transcript and CDS records"
        )
    by_gene = defaultdict(list)
    for tx in transcripts:
        loc = locations[tx]
        parent = parents[tx]
        gene = parent or tx
        if loc.strand not in {"+", "-"}:
            raise ValueError(f"Missing CDS strand for {tx}")
        for exon in cds[tx]:
            if (exon.chrom, exon.strand) != (loc.chrom, loc.strand):
                raise ValueError(f"Inconsistent CDS location for {tx}")
        by_gene[gene].append(tx)

    gene_intervals = {}
    for gene, names in by_gene.items():
        spans = [locations[tx] for tx in names]
        contig_strand = {(span.chrom, span.strand) for span in spans}
        if len(contig_strand) != 1:
            raise ValueError(f"Transcript coordinates disagree for gene {gene}")
        chrom, strand = next(iter(contig_strand))
        span = genes.get(gene) or Interval(
            chrom,
            min(loc.start for loc in spans),
            max(loc.end for loc in spans),
            strand,
        )
        if (span.chrom, span.strand) != (chrom, strand) or any(
            loc.start < span.start or loc.end > span.end for loc in spans
        ):
            raise ValueError(f"Gene does not contain its transcripts: {gene}")
        gene_intervals[gene] = span
    return by_gene, gene_intervals, parents, cds


def clean_translation(raw, cds, parent):
    peptide = raw.replace(".", "*").removesuffix("*")
    flags = set()
    if not peptide:
        flags.add("empty_translation")
    if "*" in peptide:
        flags.add("internal_stop")
    if len(cds) % 3:
        flags.add("cds_not_multiple_of_3")
    if set(cds) - set("ACGT"):
        flags.add("ambiguous_cds")
    if not cds.startswith("ATG"):
        flags.add("start_ATG_not_in_CDS")
    if cds[-3:] not in {"TAA", "TAG", "TGA"}:
        flags.add("terminal_stop_not_in_CDS")
    expected_length = len(cds) // 3 - int(cds[-3:] in {"TAA", "TAG", "TGA"})
    if expected_length != len(peptide):
        flags.add("translation_length")
    if not parent:
        flags.add("gene_parent_unresolved")
    return peptide.replace("*", "X"), flags


def read_domains(path, peptides):
    domains = defaultdict(list)
    completed = False
    for line in path.read_text().splitlines():
        if line.strip() == "# [ok]":
            completed = True
        if line.startswith("#") or not line.strip():
            continue
        row = line.split(maxsplit=22)
        if len(row) < 22 or row[1] not in PROFILES or row[3] not in peptides:
            raise ValueError(f"Invalid hmmscan domtblout row: {line}")
        hit = Domain(
            row[1],
            int(row[17]),
            int(row[18]),
            int(row[15]),
            int(row[16]),
            int(row[2]),
            float(row[7]),
            float(row[13]),
            float(row[12]),
        )
        if not (1 <= hit.start <= hit.end <= len(peptides[row[3]])):
            raise ValueError(f"Invalid protein alignment coordinates: {line}")
        if not (1 <= hit.hmm_start <= hit.hmm_end <= hit.hmm_length):
            raise ValueError(f"Invalid HMM alignment coordinates: {line}")
        domains[row[3]].append(hit)
    if not completed or not any(
        h.accession.startswith("PF00931.") for hs in domains.values() for h in hs
    ):
        raise ValueError(f"Incomplete HMMER output or no NB-ARC matches: {path}")
    return domains


def classify(domains):
    hits = defaultdict(list)
    for hit in domains:
        hits[PROFILES[hit.accession]].append(hit)
    n_hits, t_hits, l_hits, r_hits = (hits[k] for k in "NTLR")
    ordered_tn = [n for n in n_hits if any(t.end < n.start for t in t_hits)]
    if n_hits and t_hits and r_hits:
        return "TIR_NBARC_RPW8_mixed"
    if any(n.end < l.start for n in ordered_tn for l in l_hits):
        return "TNL_three_domains"
    if ordered_tn:
        return "TN_LRR_not_detected" if not l_hits else "TN_LRR_order_needs_review"
    if t_hits and n_hits:
        return "TIR_NBARC_order_needs_review"
    if t_hits:
        if any(t.end < l.start for t in t_hits for l in l_hits):
            return "TL_NBARC_not_detected"
        return "TIR_LRR_order_needs_review" if l_hits else "TIR_NBARC_not_detected"
    if n_hits and r_hits:
        return "RPW8_NBARC"
    if n_hits:
        if any(n.end < l.start for n in n_hits for l in l_hits):
            return "NL_TIR_not_detected"
        return "NBARC_LRR_order_needs_review" if l_hits else "NBARC_only"
    if r_hits:
        return "RPW8_NBARC_not_detected"
    return "LRR_only" if l_hits else "no_panel_domain"


def read_genome_loci(report, gff, lengths):
    loci = {}
    for line in report.read_text().splitlines():
        if not line.strip():
            continue
        chrom, name, domain_string, start, end, strand, motifs = line.split("\t")
        interval = Interval(chrom, int(start), int(end), strand)
        validate_interval(interval, lengths)
        if name in loci or strand not in {"+", "-"} or not motifs:
            raise ValueError(f"Invalid NLR-Annotator locus: {line}")
        loci[name] = (interval, domain_string, motifs)
    from_gff = {
        attrs["name"]: interval
        for feature, interval, attrs in gff_features(gff)
        if feature == "NBSLRR"
    }
    if not loci or from_gff != {name: value[0] for name, value in loci.items()}:
        raise ValueError("NLR-Annotator TSV (0-based) and GFF (1-based) disagree or are empty")
    return loci


def gene_cds_segments(by_gene, cds):
    for gene, transcripts in by_gene.items():
        exons = sorted(
            {exon for tx in transcripts for exon in cds[tx]},
            key=lambda e: (e.start, e.end),
        )
        current = exons[0]
        for exon in exons[1:]:
            if exon.start <= current.end:
                current = Interval(
                    current.chrom, current.start, max(current.end, exon.end), current.strand
                )
            else:
                yield current.bed(gene)
                current = exon
        yield current.bed(gene)


def summarize_overlaps(path):
    overlaps = Counter()
    with path.open() as source:
        for line in source:
            row = line.rstrip("\n").split("\t")
            if len(row) != 13:
                raise ValueError(f"Unexpected BEDTools -wo columns: {line}")
            mode = "same" if row[5] == row[11] else "opposite"
            overlaps[row[3], row[9], mode] += int(row[12])
    same, opposite = defaultdict(set), defaultdict(set)
    for locus, gene, mode in overlaps:
        (same if mode == "same" else opposite)[locus].add(gene)
    return overlaps, same, opposite


def best_blast_hits(path, peptides):
    best = {}
    with path.open() as source:
        for line in source:
            row = line.rstrip("\n").split("\t", maxsplit=12)
            if len(row) != 13 or row[0] not in peptides:
                raise ValueError(f"Unexpected BLASTP row: {line}")
            old = best.get(row[0])
            if old is None or float(row[9]) > float(old[9]):
                best[row[0]] = row
    return best


def genome_review(interval, lengths, n_bases):
    flags = []
    if n_bases:
        flags.append("N_in_span")
    if min(interval.start, lengths[interval.chrom] - interval.end) < 2000:
        flags.append("within_2kb_of_contig_end")
    return ",".join(flags) or "."


def count_ambiguous_spans(path):
    with path.open() as source:
        columns = next(source).rstrip("\n").split("\t")
        n_column = next(
            i for i, label in enumerate(columns) if label.lower().endswith("_num_n")
        )
        return {row[3]: int(row[n_column]) for row in csv.reader(source, delimiter="\t")}


def run_tool(command, directory, log, output=None):
    command = [str(part) for part in command]
    with log.open("a") as stderr:
        stderr.write(f"\n$ {shlex.join(command)}\n")
        stderr.flush()
        if output is None:
            subprocess.run(command, cwd=directory, stdout=stderr, stderr=stderr, check=True)
        else:
            with output.open("w") as stdout:
                subprocess.run(command, cwd=directory, stdout=stdout, stderr=stderr, check=True)


def status(run, sample, stage, result, detail=""):
    with (run / "status.tsv").open("a") as output:
        values = (
            datetime.now().astimezone().isoformat(timespec="seconds"),
            sample,
            stage,
            result,
            detail.replace("\t", " ").replace("\n", " "),
        )
        output.write("\t".join(values) + "\n")
    print(sample, stage, result, detail, flush=True)


def annotate_sample(args, sample, pair, work, run, tools, resources, hmm, blast_db):
    log = work / "commands.log"
    status(run, sample, "input", "running", work.name)
    for rec in pair.values():
        path = args.project / rec["path"]
        if sha256(path) != rec["sha256"]:
            raise ValueError(f"Input SHA-256 differs from the downloaded file: {path}")
    genome = work / "genome.fa"
    source = args.project / pair["genome"]["path"]
    open_binary = gzip.open if source.suffix == ".gz" else open
    with open_binary(source, "rb") as raw, genome.open("wb") as output:
        shutil.copyfileobj(raw, output)
    lengths = fasta_lengths(genome)
    annotation = args.project / pair["annotation"]["path"]
    original_gff = work / "input.gff3"
    with open_text(annotation) as source, original_gff.open("w") as output:
        shutil.copyfileobj(source, output)
    source_cds_parents = inspect_source_gff(original_gff, lengths)

    status(run, sample, "protein", "running")
    run_tool(
        [
            tools["gffread"],
            "-E",
            "-C",
            "-F",
            "--keep-genes",
            "-P",
            "-S",
            "-g",
            genome,
            original_gff,
            "-o",
            work / "models.gff3",
            "-x",
            work / "cds.fa",
            "-y",
            work / "translated.fa",
        ],
        work,
        log,
    )
    raw_peptides = read_fasta(work / "translated.fa", allow_empty=True)
    coding = read_fasta(work / "cds.fa")
    if set(raw_peptides) - set(coding):
        raise ValueError("A translated protein has no corresponding CDS")
    missing_cds_ids = sorted(source_cds_parents - set(coding))
    write_tsv(
        work / "source_cds_parents_without_matching_fasta_id.tsv",
        ("source_cds_parent",),
        ((tx,) for tx in missing_cds_ids),
    )
    by_gene, gene_intervals, parents, cds = load_models(work / "models.gff3", coding, lengths)
    peptides, coding_flags = {}, {}
    with (work / "scan.faa").open("w") as output:
        for tx, sequence in coding.items():
            peptide, flags = clean_translation(raw_peptides.get(tx, ""), sequence, parents[tx])
            coding_flags[tx] = flags
            if peptide:
                peptides[tx] = peptide
                output.write(f">{tx}\n{peptide}\n")
    run_tool(
        [
            tools["hmmscan"],
            "--cpu",
            args.threads,
            "--cut_ga",
            "--noali",
            "--domtblout",
            work / "pfam.domtbl",
            "-o",
            work / "hmmscan.txt",
            hmm,
            work / "scan.faa",
        ],
        work,
        log,
    )
    domains = read_domains(work / "pfam.domtbl", peptides)
    run_tool(
        [
            tools["blastp"],
            "-query",
            work / "scan.faa",
            "-db",
            blast_db,
            "-evalue",
            "1e-5",
            "-seg",
            "yes",
            "-num_threads",
            args.threads,
            "-outfmt",
            "6 " + BLAST_COLUMNS,
            "-out",
            work / "refplantnlr.blast.tsv",
        ],
        work,
        log,
    )
    best = best_blast_hits(work / "refplantnlr.blast.tsv", peptides)

    status(run, sample, "genome", "running")
    java_log = work / "nlr_annotator.log"
    run_tool(
        [
            tools["java"],
            f"-XX:ActiveProcessorCount={args.threads}",
            f"-Xmx{args.java_gb}g",
            "-jar",
            resources["jar"],
            "-i",
            genome,
            "-x",
            resources["mot"],
            "-y",
            resources["store"],
            "-t",
            args.threads,
            "-n",
            1000,
            "-o",
            work / "motif_loci.raw.tsv",
            "-g",
            work / "motif_loci.raw.gff",
            "-m",
            work / "motifs.raw.bed",
        ],
        work,
        java_log,
    )
    if re.search(
        r"^.*(?:multithreading failed:|Exception in thread|OutOfMemoryError:|"
        r"[A-Za-z]+Exception:)",
        java_log.read_text(),
        flags=re.MULTILINE,
    ):
        raise ValueError(f"NLR-Annotator logged an execution error: {java_log.name}")
    if not (work / "motifs.raw.bed").stat().st_size:
        raise ValueError("Empty NLR-Annotator motif BED")
    loci = read_genome_loci(work / "motif_loci.raw.tsv", work / "motif_loci.raw.gff", lengths)
    write_tsv(
        work / "motif_loci.bed", None, (loc.bed(name) for name, (loc, _, _) in loci.items())
    )
    write_tsv(work / "gene_cds.bed", None, gene_cds_segments(by_gene, cds))
    run_tool(
        [
            tools["bedtools"],
            "intersect",
            "-a",
            work / "motif_loci.bed",
            "-b",
            work / "gene_cds.bed",
            "-wo",
        ],
        work,
        log,
        work / "overlap.raw.tsv",
    )
    overlaps, same, opposite = summarize_overlaps(work / "overlap.raw.tsv")
    status(run, sample, "audit", "running")
    summary = build_catalog(
        sample,
        work,
        tools,
        log,
        genome,
        lengths,
        by_gene,
        gene_intervals,
        peptides,
        coding_flags,
        domains,
        best,
        loci,
        overlaps,
        same,
        opposite,
    )
    summary["source_cds_parent_ids"] = len(source_cds_parents)
    summary["source_cds_parents_without_matching_fasta_id"] = len(missing_cds_ids)
    summary["cds_without_nonempty_translation"] = len(coding) - len(peptides)
    write_json(work / "summary.json", summary)
    return summary


def build_catalog(
    sample,
    work,
    tools,
    log,
    genome,
    lengths,
    by_gene,
    intervals,
    peptides,
    flags,
    domains,
    best,
    loci,
    overlaps,
    same,
    opposite,
):
    gene_to_loci = defaultdict(set)
    for name, genes in same.items():
        for gene in genes:
            gene_to_loci[gene].add(name)
    for name in loci:
        if name not in same:
            same[name] = set()

    candidate_genes = {}
    classes, domain_types = {}, {}
    for gene, transcripts in by_gene.items():
        classes.update((tx, classify(domains.get(tx, []))) for tx in transcripts)
        domain_types.update(
            (tx, {PROFILES[hit.accession] for hit in domains.get(tx, [])}) for tx in transcripts
        )
        if gene_to_loci[gene] or any(
            tx in best or domain_types[tx] & {"T", "N", "R"} for tx in transcripts
        ):
            candidate_genes[gene] = transcripts
    if not candidate_genes:
        raise ValueError("No NLR-related gene candidates")

    span_bed = work / "review_spans.bed"
    write_tsv(
        span_bed,
        None,
        (
            [intervals[gene].bed("gene:" + gene) for gene in candidate_genes]
            + [loc.bed("motif:" + name) for name, (loc, _, _) in loci.items()]
        ),
    )
    run_tool(
        [tools["bedtools"], "nuc", "-fi", genome, "-bed", span_bed],
        work,
        log,
        work / "review_spans.nuc.tsv",
    )
    gaps = count_ambiguous_spans(work / "review_spans.nuc.tsv")
    write_tsv(
        work / "domains.tsv",
        (
            "transcript",
            "profile",
            "protein_start1",
            "protein_end1",
            "hmm_start1",
            "hmm_end1",
            "hmm_length",
            "sequence_bits",
            "domain_bits",
            "i_evalue",
        ),
        (
            (
                tx,
                h.accession,
                h.start,
                h.end,
                h.hmm_start,
                h.hmm_end,
                h.hmm_length,
                h.sequence_bits,
                h.domain_bits,
                h.independent_e,
            )
            for tx, hits in domains.items()
            for h in hits
        ),
    )
    write_tsv(
        work / "motif_cds_links.tsv",
        ("motif_locus", "gene", "strand_match", "overlap_cds_union_bp"),
        ((*key, count) for key, count in sorted(overlaps.items())),
    )
    write_tsv(
        work / "genome_loci.tsv",
        (
            "locus",
            "chrom",
            "start1",
            "end1",
            "strand",
            "motif_architecture",
            "same_strand_genes",
            "opposite_strand_genes",
            "link_status",
            "span_flags",
        ),
        (
            (
                name,
                *loc.gff_coordinates(),
                arch,
                ",".join(sorted(same[name])) or ".",
                ",".join(sorted(opposite[name])) or ".",
                "unique_same_strand"
                if len(same[name]) == 1
                else "multiple_same_strand"
                if same[name]
                else "opposite_only"
                if opposite[name]
                else "no_cds_overlap",
                genome_review(loc, lengths, gaps["motif:" + name]),
            )
            for name, (loc, arch, _) in loci.items()
        ),
    )

    transcript_rows, gene_rows, review_rows = [], [], []
    gene_groups = {}
    for gene, transcripts in sorted(candidate_genes.items()):
        motif_names = sorted(gene_to_loci[gene])
        motif_tn = [
            name
            for name in motif_names
            if len(same[name]) == 1 and {"TIR", "NBARC"} <= set(loci[name][1].split("-"))
        ]
        three = [tx for tx in transcripts if classes[tx] == "TNL_three_domains"]
        usable = [tx for tx in three if not (flags[tx] & BIOLOGICAL_BLOCKERS)]
        states = {classes[tx] for tx in transcripts}
        motif_multi = any(len(same[name]) > 1 for name in motif_names)
        if usable:
            group = "TNL_three_domains"
        elif three:
            group = "TNL_three_domains_coding_review"
        elif motif_tn:
            group = "TIR_NBARC_genome_model_review"
        elif any(s.startswith(("TN_", "TL_", "TIR_")) for s in states):
            group = "TIR_architecture_lineage_review"
        elif states & {"NL_TIR_not_detected", "NBARC_only", "NBARC_LRR_order_needs_review"}:
            group = "NBARC_lineage_unresolved"
        elif "RPW8_NBARC" in states:
            group = "RPW8_NBARC"
        else:
            group = "other_candidate_review"
        representative = max(
            transcripts,
            key=lambda tx: (
                tx in usable,
                tx in three,
                len(domain_types[tx] & {"T", "N"}),
                not (flags[tx] & BIOLOGICAL_BLOCKERS),
                len(peptides.get(tx, "")),
                tx,
            ),
        )
        span_flags = genome_review(intervals[gene], lengths, gaps["gene:" + gene])
        reasons = []
        if group != "TNL_three_domains" and group != "RPW8_NBARC":
            reasons.append(group)
        if motif_multi:
            reasons.append("motif_span_multiple_same_strand_genes")
        if len(motif_names) > 1:
            reasons.append("multiple_motif_loci_per_gene")
        if len(states) > 1:
            reasons.append("isoform_architecture_disagreement")
        if flags[representative]:
            reasons.extend(sorted(flags[representative]))
        if not motif_names:
            reasons.append("no_same_strand_motif_overlap")
        if span_flags != ".":
            reasons.append(span_flags)
        gene_groups[gene] = group
        row = (
            gene,
            *intervals[gene].gff_coordinates(),
            group,
            representative,
            len(transcripts),
            ",".join(sorted(states)),
            ",".join(motif_names) or ".",
            ",".join(motif_tn) or ".",
            ",".join(sorted(three)) or ".",
            ",".join(reasons) or ".",
        )
        gene_rows.append(row)
        if reasons:
            review_rows.append(row)
        for tx in sorted(transcripts):
            hit = best.get(tx)
            transcript_rows.append(
                (
                    gene,
                    tx,
                    classes[tx],
                    len(peptides.get(tx, "")),
                    ",".join(sorted(flags[tx])) or ".",
                    ",".join(sorted({h.accession for h in domains.get(tx, [])})) or ".",
                    hit[1] if hit else ".",
                    hit[8] if hit else ".",
                    hit[3] if hit else ".",
                    f"{(int(hit[5]) - int(hit[4]) + 1) / int(hit[10]):.4f}" if hit else ".",
                )
            )
    header = (
        "gene",
        "chrom",
        "start1",
        "end1",
        "strand",
        "evidence_group",
        "representative_transcript",
        "isoform_count",
        "isoform_architectures",
        "same_strand_motif_loci",
        "unique_TIR_NBARC_motif_loci",
        "TNL_three_domain_transcripts",
        "review_reasons",
    )
    write_tsv(work / "gene_candidates.tsv", header, gene_rows)
    write_tsv(
        work / "tnl_three_domain.tsv",
        header,
        (r for r in gene_rows if r[5] == "TNL_three_domains"),
    )
    write_tsv(work / "gene_review.tsv", header, review_rows)
    write_tsv(
        work / "transcript_candidates.tsv",
        (
            "gene",
            "transcript",
            "domain_architecture",
            "peptide_aa",
            "coding_flags",
            "pfam_profiles",
            "best_refplant_id",
            "best_refplant_evalue",
            "best_refplant_alignment_columns",
            "best_refplant_query_span_fraction",
        ),
        transcript_rows,
    )

    control = CONTROLS.get(sample)
    if control:
        gene, chrom, start, end = control
        if (
            gene_groups.get(gene) != "TNL_three_domains"
            or intervals[gene].gff_coordinates() != (chrom, start, end, "-")
            or not any(loci[name][1] == "TIR-NBARC-LRR" for name in gene_to_loci[gene])
        ):
            raise ValueError(
                f"Known positive failed protein, coordinate or DNA motif check: {sample} {gene}"
            )
    return {
        "sample": sample,
        "assembly_sequences": len(lengths),
        "translated_transcripts": len(flags),
        "transcripts_submitted_to_scan": len(peptides),
        "genome_motif_loci": len(loci),
        "genome_motif_architectures": dict(Counter(arch for _, arch, _ in loci.values())),
        "genome_motif_loci_with_NBARC": sum(
            "NBARC" in arch.split("-") for _, arch, _ in loci.values()
        ),
        "motif_loci_without_same_strand_cds": sum(not same[name] for name in loci),
        "motif_loci_with_multiple_same_strand_genes": sum(len(same[name]) > 1 for name in loci),
        "annotated_candidate_genes": len(gene_rows),
        "genes_with_NBARC": sum(
            any("N" in domain_types[tx] for tx in txs) for txs in candidate_genes.values()
        ),
        "gene_evidence_groups": dict(Counter(gene_groups.values())),
        "genes_flagged_for_review": len(review_rows),
        "positive_control": control[0] if control else None,
    }


def prepare_database(run, tools, resources):
    database = Path(tempfile.mkdtemp(prefix="database-", dir=run))
    hmm, blast = database / "tnl.hmm", database / "refplantnlr"
    shutil.copyfile(resources["hmm"], hmm)
    run_tool([tools["hmmpress"], hmm], database, database / "commands.log")
    run_tool(
        [tools["makeblastdb"], "-in", resources["ref"], "-dbtype", "prot", "-out", blast],
        database,
        database / "commands.log",
    )
    return hmm, blast


def verify_completed(path):
    summary = json.loads((path / "summary.json").read_text())
    gene_rows = tsv_rows(path / "gene_candidates.tsv")
    if (
        len({r["gene"] for r in gene_rows}) != len(gene_rows)
        or len(gene_rows) != summary["annotated_candidate_genes"]
        or dict(Counter(r["evidence_group"] for r in gene_rows))
        != summary["gene_evidence_groups"]
        or len(tsv_rows(path / "genome_loci.tsv")) != summary["genome_motif_loci"]
        or len(tsv_rows(path / "gene_review.tsv")) != summary["genes_flagged_for_review"]
    ):
        raise ValueError(f"Candidate catalogue counts disagree: {path}")
    tnl = tsv_rows(path / "tnl_three_domain.tsv")
    expected_tnl = [r for r in gene_rows if r["evidence_group"] == "TNL_three_domains"]
    if tnl != expected_tnl:
        raise ValueError(f"TNL and gene catalogue disagree: {path}")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--run-id", default="reference-panel")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--samples", nargs="+")
    selection.add_argument("--all-annotated", action="store_true")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--java-gb", type=int, default=8)
    parser.add_argument("--bin-dir", type=Path, default=None)
    parser.add_argument("--gffread", type=Path, default=None)
    parser.add_argument(
        "--preflight",
        action="store_true",
        help="Read inputs and verify tools without starting scans",
    )
    args = parser.parse_args()
    args.project = args.project.resolve(strict=True)
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.run_id):
        parser.error("run ID must start with a letter or digit")
    if args.threads < 1 or args.java_gb < 1:
        parser.error("threads and Java heap must be positive")
    pairs, resources, resource_hashes = validate_inputs(
        args.project, args.samples, args.all_annotated
    )
    tools = {
        name: (args.bin_dir / name if args.bin_dir else Path(shutil.which(name) or name))
        for name in (
            "java",
            "hmmscan",
            "hmmpress",
            "blastp",
            "makeblastdb",
            "bedtools",
        )
    }
    tools["gffread"] = args.gffread or Path(shutil.which("gffread") or "gffread")
    tool_hashes = {name: sha256(path.resolve(strict=True)) for name, path in tools.items()}
    for name, path in tools.items():
        if not shutil.which(str(path)):
            raise ValueError(f"Tool is not executable: {name} at {path}")
    for sample, pair in pairs.items():
        print(
            sample,
            pair["genome"]["assembly"],
            pair["genome"]["path"],
            pair["annotation"]["path"],
            sep="\t",
        )
    if args.preflight:
        return

    run = Path("output/annotation").resolve() / args.run_id
    run.mkdir(parents=True, exist_ok=True)
    with (run / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        configuration = {
            "inputs": pairs,
            "sample_order": list(pairs),
            "resource_sha256": resource_hashes,
            "tool_executable_sha256": tool_hashes,
            "script_sha256": sha256(Path(__file__)),
        }
        config_path = run / "run_config.json"
        if config_path.exists() and json.loads(config_path.read_text()) != configuration:
            raise ValueError("Run inputs, software or settings changed. Use a new --run-id")
        if not config_path.exists():
            write_json(config_path, configuration)
        if not (run / "status.tsv").exists():
            write_tsv(run / "status.tsv", ("time", "sample", "stage", "status", "detail"), [])
        database = None
        results = []
        for sample, pair in pairs.items():
            final = run / sample
            if final.exists():
                results.append(verify_completed(final))
                status(run, sample, "sample", "reused")
                continue
            if database is None:
                database = prepare_database(run, tools, resources)
            attempt = Path(tempfile.mkdtemp(prefix=f".{sample}-", dir=run))
            try:
                annotate_sample(args, sample, pair, attempt, run, tools, resources, *database)
                results.append(verify_completed(attempt))
                attempt.rename(final)
            except Exception as error:
                status(run, sample, "sample", "failed", f"{attempt.name}: {error}")
                raise
            status(run, sample, "sample", "complete")
        write_json(run / "panel_summary.json", results)
        status(run, "-", "panel", "complete", f"{len(results)} samples")


if __name__ == "__main__":
    main()
