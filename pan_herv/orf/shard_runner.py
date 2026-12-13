"""Scalable 1-pass slice collation and parallel sharded ORF + HMMER runner for pan_herv.

Eliminates per-locus NFS inode explosions (e.g. 754 haplotypes x 9,500 loci = 7.1M
files) by:
  1. ``collate``: streaming per-assembly multi-FASTA slices (``--slices-fasta``)
     or legacy per-locus slice files in ONE pass into ``N`` disjoint locus shard
     multi-FASTAs (``shard_01.slices.fa .. shard_N.slices.fa``) and matching
     worklists, opening at most ``N + 2`` file descriptors.
  2. ``run-shard``: splitting one shard multi-FASTA inside node-local ``$TMPDIR``,
     running ``pan_herv.orf.orf_caller`` and ``pan_herv.orf.domain_annotator``
     (``hmmsearch`` with protein deduplication) across ``ProcessPoolExecutor``
     workers, and emitting ONE atomic ``shard_XX.orf.tsv`` and ONE atomic
     ``shard_XX.domains.tsv``.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import tempfile
import zlib
from collections import OrderedDict, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from pan_herv.extraction.flank_anchors import FastaReader
from pan_herv.orf.domain_annotator import (
    DEFAULT_MAX_IEVALUE,
    _write_summary_tsv,
    run_hmmer_scan,
    summarize_orf_domains,
)
from pan_herv.orf.orf_caller import (
    main as orf_caller_main,
    reverse_complement,
    write_fasta,
)


def shard_index_for_locus(locus_id: str, num_shards: int) -> int:
    """Return 1-based deterministic shard index in ``1..num_shards``."""
    if num_shards <= 1:
        return 1
    return (zlib.crc32(locus_id.encode("utf-8")) % num_shards) + 1


def _stream_fasta_records(path: Path):
    """Yield ``(header, sequence)`` tuples from a FASTA file without loading all into RAM."""
    header: Optional[str] = None
    chunks: List[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def _write_fasta_record(handle, header: str, seq: str, width: int = 80) -> None:
    handle.write(f">{header}\n")
    for idx in range(0, len(seq), width):
        handle.write(seq[idx : idx + width] + "\n")


def collate_to_shards(
    *,
    catalog_tsv: Path | str,
    manifest_tsv: Path | str,
    ref_build: str,
    out_dir: Path | str,
    num_shards: int = 1,
) -> Dict[str, int]:
    """Collate OK haplotype slices from ``manifest_tsv`` into ``num_shards`` shard FASTAs.

    Supports both:
      - Multi-record per-assembly ``--slices-fasta`` files (each file read ONCE), and
      - Legacy per-locus single-record ``--slices-dir`` files.
    """
    if num_shards < 1:
        raise ValueError(f"num_shards must be >= 1; got {num_shards}")

    out_root = Path(out_dir)
    out_root.mkdir(parents=True, exist_ok=True)

    loci_meta: Dict[str, Dict[str, str]] = {}
    with Path(catalog_tsv).open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("ref_build") == ref_build:
                loci_meta[row["locus_id"]] = row

    # Group OK manifest rows by unique fasta_path so multi-record assembly FASTAs are read ONCE.
    ok_keys_by_file: Dict[str, Set[Tuple[str, str]]] = defaultdict(set)
    loci_with_ok: Set[str] = set()
    with Path(manifest_tsv).open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("extraction_status") != "OK":
                continue
            lid = (row.get("locus_id") or "").strip()
            fpath = (row.get("fasta_path") or "").strip()
            id_full = (row.get("id_full") or "").strip()
            if lid in loci_meta and fpath:
                ok_keys_by_file[fpath].add((lid, id_full))
                loci_with_ok.add(lid)

    # Open N shard FASTA temp files (at most num_shards open FDs)
    tmp_shard_paths: Dict[int, Path] = {}
    final_shard_paths: Dict[int, Path] = {}
    shard_handles: Dict[int, object] = {}
    shard_record_counts: Dict[int, int] = defaultdict(int)
    written_loci: Set[str] = set()

    pid = os.getpid()
    try:
        for s_idx in range(1, num_shards + 1):
            final_p = out_root / f"shard_{s_idx:03d}.slices.fa"
            tmp_p = out_root / f".shard_{s_idx:03d}.slices.fa.{pid}.tmp"
            final_shard_paths[s_idx] = final_p
            tmp_shard_paths[s_idx] = tmp_p
            shard_handles[s_idx] = tmp_p.open("w", encoding="utf-8")

        for fpath_str in sorted(ok_keys_by_file.keys()):
            fpath = Path(fpath_str)
            if not fpath.is_file():
                continue
            wanted_keys = ok_keys_by_file[fpath_str]
            for hdr, seq in _stream_fasta_records(fpath):
                if not seq:
                    continue
                rec_id = hdr.split()[0]
                if "|" not in rec_id:
                    continue
                lid, id_full = rec_id.split("|", 1)
                if (lid, id_full) not in wanted_keys:
                    continue
                s_idx = shard_index_for_locus(lid, num_shards)
                _write_fasta_record(shard_handles[s_idx], hdr, seq)
                shard_record_counts[s_idx] += 1
                written_loci.add(lid)
    except Exception:
        for h in shard_handles.values():
            h.close()
        for tmp_p in tmp_shard_paths.values():
            if tmp_p.exists():
                tmp_p.unlink()
        raise
    else:
        for h in shard_handles.values():
            h.close()
        for s_idx in range(1, num_shards + 1):
            os.replace(tmp_shard_paths[s_idx], final_shard_paths[s_idx])

    # Write per-shard worklists atomically
    loci_by_shard: Dict[int, List[str]] = defaultdict(list)
    for lid in sorted(written_loci):
        loci_by_shard[shard_index_for_locus(lid, num_shards)].append(lid)

    for s_idx in range(1, num_shards + 1):
        wl_final = out_root / f"shard_{s_idx:03d}.worklist.tsv"
        wl_tmp = out_root / f".shard_{s_idx:03d}.worklist.tsv.{pid}.tmp"
        with wl_tmp.open("w", encoding="utf-8", newline="") as wl:
            wl.write("locus_id\tchrom\tstart\tend\tstrand\tref_state\n")
            for lid in loci_by_shard.get(s_idx, []):
                meta = loci_meta[lid]
                wl.write(
                    f"{lid}\t{meta['chrom']}\t{meta['start']}\t{meta['end']}\t"
                    f"{meta.get('strand', '.')}\t{meta.get('ref_state', 'provirus')}\n"
                )
        os.replace(wl_tmp, wl_final)

    return {
        "num_shards": num_shards,
        "loci_collated": len(written_loci),
        "records_collated": sum(shard_record_counts.values()),
    }


def _split_shard_fasta_to_loci(
    shard_fasta: Path,
    dest_dir: Path,
    max_open_fds: int = 64,
) -> Dict[str, Path]:
    """Split one shard multi-FASTA into per-locus FASTAs inside ``dest_dir`` with bounded FDs."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    locus_paths: Dict[str, Path] = {}
    open_lru: "OrderedDict[str, object]" = OrderedDict()

    def _get_handle(lid: str):
        if lid in open_lru:
            open_lru.move_to_end(lid)
            return open_lru[lid]
        if len(open_lru) >= max_open_fds:
            _, old_h = open_lru.popitem(last=False)
            old_h.close()
        p = dest_dir / f"{lid}.haplotypes.fa"
        mode = "a" if lid in locus_paths else "w"
        locus_paths[lid] = p
        h = p.open(mode, encoding="utf-8")
        open_lru[lid] = h
        return h

    try:
        for hdr, seq in _stream_fasta_records(shard_fasta):
            rec_id = hdr.split()[0]
            if "|" not in rec_id:
                continue
            lid = rec_id.split("|", 1)[0]
            h = _get_handle(lid)
            _write_fasta_record(h, hdr, seq)
    finally:
        for h in open_lru.values():
            h.close()

    return locus_paths


def _process_one_locus_worker(task: Tuple[
    str, str, int, int, str, str, str, str, str, str, int, bool, str, str, float
]) -> Tuple[str, Optional[str], Optional[str]]:
    """Worker entrypoint for one locus: ref extract -> orf_caller -> optional HMMER."""
    (
        locus_id,
        chrom,
        start_0,
        end_0,
        strand,
        ref_state,
        hap_fa_str,
        ref_fasta_str,
        work_dir_str,
        orf_mode,
        min_aa_len,
        rescue_frameshift_orfs,
        hmm_db_str,
        hmm_program,
        hmm_max_ievalue,
    ) = task

    work_dir = Path(work_dir_str)
    out_orf_tsv = work_dir / f"{locus_id}.orf.tsv"
    out_orf_faa = work_dir / f"{locus_id}.orf.faa"
    out_dom_tsv = work_dir / f"{locus_id}.domains.tsv"

    ref_fa_path: Optional[Path] = None
    if end_0 > start_0 and ref_fasta_str:
        with FastaReader(ref_fasta_str) as reader:
            if reader.has_chrom(chrom):
                ref_seq = reader.fetch(chrom, start_0, end_0)
                if strand == "-":
                    ref_seq = reverse_complement(ref_seq)
                if ref_seq:
                    ref_fa_path = work_dir / f"{locus_id}.ref.fa"
                    write_fasta(ref_fa_path, [(f"{locus_id}_ref", ref_seq)])

    cli_args = [
        "--hap-fasta", hap_fa_str,
        "--output-tsv", str(out_orf_tsv),
        "--output-faa", str(out_orf_faa),
        "--locus-id", locus_id,
        "--mode", orf_mode,
        "--min-aa-len", str(min_aa_len),
        "--ref-state", ref_state,
        "--strand", "+" if strand in {"+", "-"} else "both",
    ]
    if rescue_frameshift_orfs and orf_mode == "met_to_stop":
        cli_args.append("--rescue-frameshift-orfs")
    if ref_fa_path is not None and ref_fa_path.is_file():
        cli_args.extend(["--ref-fasta", str(ref_fa_path)])

    orf_caller_main(cli_args)

    dom_result: Optional[str] = None
    confirmed_orf_keys: Optional[Set[str]] = None
    if hmm_db_str and out_orf_faa.is_file() and out_orf_faa.stat().st_size > 0:
        resolved = run_hmmer_scan(
            out_orf_faa,
            Path(hmm_db_str),
            program=hmm_program,
            threads=1,
            max_ievalue=hmm_max_ievalue,
        )
        confirmed_orf_keys = set(resolved.keys())
        if resolved:
            summaries = summarize_orf_domains(resolved)
            _write_summary_tsv(summaries, out_dom_tsv)
            dom_result = str(out_dom_tsv)

    # Prune unannotated stop-to-stop frameshift rescue rows when HMMER ran, retaining only
    # genuine HMMER-confirmed retroelement genes/domains (pro/pol/env/rec/RF2/etc.).
    if rescue_frameshift_orfs and hmm_db_str and out_orf_tsv.is_file() and out_orf_tsv.stat().st_size > 0:
        kept_keys = confirmed_orf_keys or set()
        with out_orf_tsv.open("r", encoding="utf-8", newline="") as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            cols = list(rdr.fieldnames or [])
            filtered_rows = []
            for row in rdr:
                if row.get("annotation_source") == "stop_to_stop_frameshift_rescue":
                    rec_key = f"{row.get('seq_id', '')}__{row.get('feature_name', '')}"
                    if rec_key not in kept_keys:
                        continue
                filtered_rows.append(row)
        if cols:
            tmp_filtered = out_orf_tsv.with_suffix(".filtered.tsv")
            with tmp_filtered.open("w", encoding="utf-8", newline="") as out_fh:
                w = csv.DictWriter(out_fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(filtered_rows)
            os.replace(tmp_filtered, out_orf_tsv)

    # Free intermediate ref/faa files inside $TMPDIR immediately to keep disk usage tiny
    if ref_fa_path is not None and ref_fa_path.exists():
        ref_fa_path.unlink()
    if out_orf_faa.exists():
        out_orf_faa.unlink()

    return (
        locus_id,
        str(out_orf_tsv) if out_orf_tsv.is_file() else None,
        dom_result,
    )


def _merge_tsv_files_atomic(input_paths: Sequence[Path], out_path: Path, default_fields: Sequence[str]) -> int:
    """Merge heterogeneous TSVs (taking ordered union of fieldnames) atomically."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: List[str] = []
    valid_paths = [p for p in input_paths if p.is_file() and p.stat().st_size > 0]
    for fp in valid_paths:
        with fp.open("r", encoding="utf-8", newline="") as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            for col in (rdr.fieldnames or []):
                if col not in fieldnames:
                    fieldnames.append(col)
    if not fieldnames:
        fieldnames = list(default_fields)

    tmp_path = out_path.parent / f".{out_path.name}.{os.getpid()}.tmp"
    n_rows = 0
    try:
        with tmp_path.open("w", encoding="utf-8", newline="") as out_fh:
            writer = csv.DictWriter(
                out_fh,
                fieldnames=fieldnames,
                delimiter="\t",
                lineterminator="\n",
                restval="",
                extrasaction="ignore",
            )
            writer.writeheader()
            for fp in valid_paths:
                with fp.open("r", encoding="utf-8", newline="") as fh:
                    for row in csv.DictReader(fh, delimiter="\t"):
                        writer.writerow(row)
                        n_rows += 1
        os.replace(tmp_path, out_path)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise
    return n_rows


def run_orf_shard(
    *,
    shard_fasta: Path | str,
    worklist_tsv: Path | str,
    ref_fasta: Path | str,
    out_orf_tsv: Path | str,
    out_domains_tsv: Path | str,
    orf_mode: str = "met_to_stop",
    min_aa_len: int = 100,
    rescue_frameshift_orfs: bool = False,
    hmm_db: str = "",
    hmm_program: str = "hmmsearch",
    hmm_max_ievalue: float = DEFAULT_MAX_IEVALUE,
    threads: int = 4,
) -> Dict[str, int]:
    """Execute ORF calling and optional HMMER domain annotation for one shard in parallel."""
    tmp_parent = os.environ.get("SLURM_TMPDIR") or os.environ.get("TMPDIR") or None
    work_items: List[Tuple[str, str, int, int, str, str]] = []
    with Path(worklist_tsv).open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            lid = (row.get("locus_id") or "").strip()
            if not lid:
                continue
            work_items.append((
                lid,
                row["chrom"],
                int(row["start"]),
                int(row["end"]),
                row.get("strand", "."),
                row.get("ref_state", "provirus"),
            ))

    default_orf_cols = (
        "locus_id", "id_full", "seq_id", "feature_name", "annotation_source", "orf_status",
        "ref_comparison", "orf_aa_len", "ref_aa_len", "aa_len_ratio", "nt_identity_vs_ref",
        "aa_identity_vs_ref", "nonsyn_count", "premature_stop_count", "frameshift_count",
        "ref_coverage", "max_n_run_bp", "notes",
    )
    default_dom_cols = (
        "orf_id", "primary_feature", "supergroups", "domain_hits",
        "best_profile", "best_ievalue", "taxonomic_hint", "n_domains",
    )

    if not work_items:
        _merge_tsv_files_atomic([], Path(out_orf_tsv), default_orf_cols)
        _merge_tsv_files_atomic([], Path(out_domains_tsv), default_dom_cols)
        return {"loci_processed": 0, "orf_rows": 0, "domain_rows": 0}

    with tempfile.TemporaryDirectory(prefix="pan_herv_shard_", dir=tmp_parent) as tmp_dir:
        tmp_root = Path(tmp_dir)
        loci_dir = tmp_root / "loci"
        out_tmp_dir = tmp_root / "out"
        out_tmp_dir.mkdir(parents=True, exist_ok=True)

        locus_fastas = _split_shard_fasta_to_loci(Path(shard_fasta), loci_dir)

        tasks = []
        for lid, chrom, s0, e0, strand, ref_state in work_items:
            hap_fa = locus_fastas.get(lid)
            if hap_fa is None or not hap_fa.is_file():
                continue
            tasks.append((
                lid, chrom, s0, e0, strand, ref_state,
                str(hap_fa), str(ref_fasta), str(out_tmp_dir),
                orf_mode, min_aa_len, rescue_frameshift_orfs, hmm_db, hmm_program, hmm_max_ievalue,
            ))

        orf_paths: List[Path] = []
        dom_paths: List[Path] = []

        eff_workers = max(1, min(threads, len(tasks)))
        if eff_workers == 1:
            for t in tasks:
                _, orf_p, dom_p = _process_one_locus_worker(t)
                if orf_p:
                    orf_paths.append(Path(orf_p))
                if dom_p:
                    dom_paths.append(Path(dom_p))
        else:
            with ProcessPoolExecutor(max_workers=eff_workers) as pool:
                futs = [pool.submit(_process_one_locus_worker, t) for t in tasks]
                for fut in as_completed(futs):
                    _, orf_p, dom_p = fut.result()
                    if orf_p:
                        orf_paths.append(Path(orf_p))
                    if dom_p:
                        dom_paths.append(Path(dom_p))

        orf_paths.sort()
        dom_paths.sort()
        n_orf = _merge_tsv_files_atomic(orf_paths, Path(out_orf_tsv), default_orf_cols)
        n_dom = _merge_tsv_files_atomic(dom_paths, Path(out_domains_tsv), default_dom_cols)

    return {
        "loci_processed": len(tasks),
        "orf_rows": n_orf,
        "domain_rows": n_dom,
    }


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="1-pass slice collation and parallel sharded ORF+HMMER runner.")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_col = sub.add_parser("collate", help="Collate per-assembly slices into N disjoint shard FASTAs.")
    p_col.add_argument("--catalog", required=True)
    p_col.add_argument("--manifest", required=True)
    p_col.add_argument("--ref-build", required=True)
    p_col.add_argument("--out-dir", required=True)
    p_col.add_argument("--num-shards", type=int, default=1)

    p_run = sub.add_parser("run-shard", help="Run parallel ORF calling + optional HMMER on one shard.")
    p_run.add_argument("--shard-fasta", required=True)
    p_run.add_argument("--worklist", required=True)
    p_run.add_argument("--ref-fasta", required=True)
    p_run.add_argument("--out-orf-tsv", required=True)
    p_run.add_argument("--out-domains-tsv", required=True)
    p_run.add_argument("--orf-mode", choices=["met_to_stop", "stop_to_stop"], default="met_to_stop")
    p_run.add_argument("--min-aa-len", type=int, default=100)
    p_run.add_argument("--rescue-frameshift-orfs", action="store_true")
    p_run.add_argument("--hmm-db", default="")
    p_run.add_argument("--hmm-program", choices=["hmmscan", "hmmsearch"], default="hmmsearch")
    p_run.add_argument("--hmm-max-ievalue", type=float, default=DEFAULT_MAX_IEVALUE)
    p_run.add_argument("--threads", type=int, default=4)
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _build_arg_parser().parse_args(argv)
    if args.cmd == "collate":
        stats = collate_to_shards(
            catalog_tsv=args.catalog,
            manifest_tsv=args.manifest,
            ref_build=args.ref_build,
            out_dir=args.out_dir,
            num_shards=args.num_shards,
        )
        print(
            f"Collated {stats['records_collated']} haplotype slices across "
            f"{stats['loci_collated']} loci into {stats['num_shards']} shard(s)."
        )
        return 0

    if args.cmd == "run-shard":
        stats = run_orf_shard(
            shard_fasta=args.shard_fasta,
            worklist_tsv=args.worklist,
            ref_fasta=args.ref_fasta,
            out_orf_tsv=args.out_orf_tsv,
            out_domains_tsv=args.out_domains_tsv,
            orf_mode=args.orf_mode,
            min_aa_len=args.min_aa_len,
            rescue_frameshift_orfs=args.rescue_frameshift_orfs,
            hmm_db=args.hmm_db,
            hmm_program=args.hmm_program,
            hmm_max_ievalue=args.hmm_max_ievalue,
            threads=args.threads,
        )
        print(
            f"Shard complete: {stats['loci_processed']} loci -> "
            f"{stats['orf_rows']} ORF rows, {stats['domain_rows']} domain rows."
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
