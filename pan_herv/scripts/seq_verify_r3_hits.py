"""Single-base sequence verification of high-priority net-new HPRC R3 SV-ORF insertions.

Streams each carrier haplotype assembly into ephemeral node-local $TMPDIR, maps
20 kb GRCh38 reference windows across each candidate insertion site, extracts
the exact inserted sequence + flanking breakpoints, identifies Target Site
Duplications (TSDs), checks splice-site integrity (e.g. PALS1 exon 8 5' splice
donor), verifies full-length L1HS ORF1p/ORF2p and poly(A) tails, and tests the
NA19307#hap1 chr1:228,249,329 dUTPase insertion against GRCh38 DUT coding
exons, adjacent HERVL-int, and KCON HML-2.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from pan_herv.extraction.assembly_extract import parse_paf_lines
from pan_herv.extraction.flank_anchors import FastaReader
from pan_herv.orf.domain_annotator import run_hmmer_scan
from pan_herv.orf.orf_caller import find_orfs, reverse_complement, translate_dna, write_fasta

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def _stream_fasta(url: str, dest: Path) -> None:
    if url.startswith("s3://human-pangenomics/"):
        url = "https://s3-us-west-2.amazonaws.com/human-pangenomics/" + url[len("s3://human-pangenomics/"):]
    if url.endswith(".gz"):
        gz = dest.with_suffix(".fa.gz")
        subprocess.run(["curl", "-4", "-fsSL", "--retry", "4", "--retry-delay", "5", url, "-o", str(gz)], check=True)
        with dest.open("wb") as out_fh:
            subprocess.run(["gzip", "-dc", str(gz)], stdout=out_fh, check=True)
        gz.unlink(missing_ok=True)
    else:
        subprocess.run(["curl", "-4", "-fsSL", "--retry", "4", "--retry-delay", "5", url, "-o", str(dest)], check=True)
    subprocess.run(["samtools", "faidx", str(dest)], check=True)


def _find_tsd(left_flank: str, ins_seq: str, right_flank: str, min_k: int = 6, max_k: int = 30) -> Dict[str, object]:
    """Check for direct repeat (Target Site Duplication) at insertion junctions."""
    lf = left_flank.upper()
    rf = right_flank.upper()
    ins = ins_seq.upper()
    best: Optional[Tuple[int, str, str]] = None
    for k in range(max_k, min_k - 1, -1):
        # Case A: TSD included at 3' end of ins matching 3' end of left_flank
        if len(lf) >= k and len(ins) >= k and lf[-k:] == ins[-k:]:
            best = (k, lf[-k:], "left_flank_end == ins_end")
            break
        # Case B: TSD included at 5' end of ins matching 5' start of right_flank
        if len(rf) >= k and len(ins) >= k and rf[:k] == ins[:k]:
            best = (k, rf[:k], "ins_start == right_flank_start")
            break
        # Case C: TSD split across boundary (shift up to 15 bp)
        for sh in range(1, 16):
            if len(lf) >= k + sh and len(rf) >= k and lf[-(k + sh):-sh] == rf[:k]:
                best = (k, rf[:k], f"flank_direct_repeat_shift_{sh}")
                break
        if best is not None:
            break
    if best is None:
        return {"found": False, "len": 0, "seq": "", "mode": ""}
    return {"found": True, "len": best[0], "seq": best[1], "mode": best[2]}


def _extract_exact_insertion(
    asm_fa: Path,
    ref_fa: Path,
    chrom: str,
    ref_pos: int,
    tmp_dir: Path,
    threads: int = 4,
    win_bp: int = 12000,
) -> Dict[str, object]:
    """Map left & right 10 kb reference flanks + full 24 kb window against assembly to pinpoint exact breakpoints."""
    with FastaReader(ref_fa) as rdr:
        clen = rdr.get_length(chrom)
        w_start = max(0, ref_pos - win_bp)
        w_end = min(clen, ref_pos + win_bp)
        l_start = max(0, ref_pos - 10000)
        l_end = ref_pos - 50
        r_start = ref_pos + 50
        r_end = min(clen, ref_pos + 10000)
        left_ref = rdr.fetch(chrom, l_start, l_end)
        right_ref = rdr.fetch(chrom, r_start, r_end)
        win_ref = rdr.fetch(chrom, w_start, w_end)

    flanks_fa = tmp_dir / f"{chrom}_{ref_pos}.flanks.fa"
    write_fasta(flanks_fa, [("L_flank", left_ref), ("R_flank", right_ref)])
    paf_proc = subprocess.run(
        ["minimap2", "-x", "asm5", "-c", "--secondary=no", "-t", str(threads), str(asm_fa), str(flanks_fa)],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    hits = parse_paf_lines(paf_proc.stdout.splitlines())
    lhits = sorted([h for h in hits if h.qname == "L_flank"], key=lambda h: (-h.mapq, -h.nmatch))
    rhits = sorted([h for h in hits if h.qname == "R_flank"], key=lambda h: (-h.mapq, -h.nmatch))
    if not lhits or not rhits:
        return {"ok": False, "error": "flank_map_failed", "n_lhits": len(lhits), "n_rhits": len(rhits)}
    lh, rh = lhits[0], rhits[0]
    if lh.ctg != rh.ctg or lh.strand != rh.strand:
        return {"ok": False, "error": f"flank_discordant:{lh.ctg}({lh.strand})_vs_{rh.ctg}({rh.strand})"}

    contig = lh.ctg
    strand = lh.strand
    with FastaReader(asm_fa) as ardr:
        asm_clen = ardr.get_length(contig)
        if strand == "+":
            asm_lo = max(0, lh.ts - 500)
            asm_hi = min(asm_clen, rh.te + 500)
            asm_slice = ardr.fetch(contig, asm_lo, asm_hi)
        else:
            asm_lo = max(0, rh.ts - 500)
            asm_hi = min(asm_clen, lh.te + 500)
            asm_slice = reverse_complement(ardr.fetch(contig, asm_lo, asm_hi))

    # Align asm_slice directly to the 24 kb GRCh38 reference window with -c --eqx to get exact CIGAR insertion!
    ref_win_fa = tmp_dir / f"{chrom}_{ref_pos}.refwin.fa"
    asm_sl_fa = tmp_dir / f"{chrom}_{ref_pos}.asmslice.fa"
    write_fasta(ref_win_fa, [(f"{chrom}:{w_start}-{w_end}", win_ref)])
    write_fasta(asm_sl_fa, [(f"{contig}:{asm_lo}-{asm_hi}({strand})", asm_slice)])
    aln = subprocess.run(
        ["minimap2", "-x", "asm5", "-c", "--eqx", "--secondary=no", "-t", str(threads), str(ref_win_fa), str(asm_sl_fa)],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    paf_lines = [ln for ln in aln.stdout.splitlines() if ln.strip()]
    best_ins: Optional[Dict[str, object]] = None
    # Check both in-CIGAR insertions and split-alignment gaps!
    parsed = []
    for ln in paf_lines:
        cols = ln.split("\t")
        cg = ""
        for tag in cols[12:]:
            if tag.startswith("cg:Z:"):
                cg = tag[5:]
                break
        parsed.append((int(cols[2]), int(cols[3]), cols[4], int(cols[7]), int(cols[8]), int(cols[11]), cg))

    for qs, qe, st, ts, te, mq, cg in parsed:
        if not cg:
            continue
        qpos, tpos = qs, ts
        for m in _CIGAR_RE.finditer(cg):
            clen_op = int(m.group(1))
            op = m.group(2)
            if op in ("M", "=", "X"):
                qpos += clen_op
                tpos += clen_op
            elif op == "I":
                if clen_op >= 1000:
                    cand = {
                        "mode": "cigar_I",
                        "ref_bp_0based": w_start + tpos,
                        "ins_len": clen_op,
                        "asm_qstart": qpos,
                        "asm_qend": qpos + clen_op,
                        "mapq": mq,
                    }
                    if best_ins is None or clen_op > int(best_ins["ins_len"]):
                        best_ins = cand
                qpos += clen_op
            elif op in ("D", "N"):
                tpos += clen_op

    # Also check split alignment gap if minimap2 split around the insertion
    if best_ins is None and len(parsed) >= 2:
        fwd = sorted([x for x in parsed if x[2] == "+"], key=lambda x: x[0])
        for a, b in zip(fwd, fwd[1:]):
            q_gap = b[0] - a[1]
            t_gap = b[3] - a[4]
            if q_gap >= 1000 and abs(t_gap) <= 200:
                best_ins = {
                    "mode": "split_paf",
                    "ref_bp_0based": w_start + a[4],
                    "ref_bp_right_0based": w_start + b[3],
                    "ref_overlap_or_gap_bp": t_gap,
                    "ins_len": q_gap,
                    "asm_qstart": a[1],
                    "asm_qend": b[0],
                    "mapq": min(a[5], b[5]),
                }
                break

    if best_ins is None:
        return {"ok": False, "error": "no_large_ins_found_in_local_realign", "paf_count": len(parsed), "paf_preview": paf_lines[:4]}

    qs = int(best_ins["asm_qstart"])
    qe = int(best_ins["asm_qend"])
    ins_seq = asm_slice[qs:qe]
    left_flank = asm_slice[max(0, qs - 100):qs]
    right_flank = asm_slice[qe:min(len(asm_slice), qe + 100)]
    tsd = _find_tsd(left_flank, ins_seq, right_flank)

    # Check poly(A) / poly(T) ends
    head80 = ins_seq[:80].upper()
    tail80 = ins_seq[-80:].upper()
    poly_a_tail = max((len(m.group(0)) for m in re.finditer(r"A+", tail80)), default=0)
    poly_t_head = max((len(m.group(0)) for m in re.finditer(r"T+", head80)), default=0)

    return {
        "ok": True,
        "contig": contig,
        "asm_strand": strand,
        "asm_window": f"{contig}:{asm_lo}-{asm_hi}",
        **best_ins,
        "tsd": tsd,
        "left_flank_60bp": left_flank[-60:],
        "ins_first_80bp": head80,
        "ins_last_80bp": tail80,
        "right_flank_60bp": right_flank[:60],
        "max_polyA_tail80": poly_a_tail,
        "max_polyT_head80": poly_t_head,
        "ins_seq": ins_seq,
        "asm_slice": asm_slice,
    }


def _extract_dut_cds_from_gtf(ref_fa: Path, gtf_path: Path) -> str:
    """Extract canonical human DUT gene coding sequence from GRCh38 + GENCODE GTF."""
    exons_by_tid: Dict[str, List[Tuple[str, int, int, str]]] = {}
    mane_tid: Optional[str] = None
    with gtf_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or 'gene_name "DUT"' not in line:
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] != "CDS":
                continue
            m_tid = re.search(r'transcript_id "([^"]+)"', p[8])
            if not m_tid:
                continue
            tid = m_tid.group(1)
            exons_by_tid.setdefault(tid, []).append((p[0], int(p[3]) - 1, int(p[4]), p[6]))
            if "MANE_Select" in p[8]:
                mane_tid = tid
    if not exons_by_tid:
        return ""
    tid = mane_tid or max(exons_by_tid.keys(), key=lambda t: sum(e - s for _, s, e, _ in exons_by_tid[t]))
    cds_parts = sorted(exons_by_tid[tid], key=lambda x: x[1])
    with FastaReader(ref_fa) as rdr:
        seq = "".join(rdr.fetch(c, s, e) for c, s, e, _ in cds_parts)
    if cds_parts[0][3] == "-":
        seq = reverse_complement(seq)
    return seq


def _kmer_jaccard_and_containment(seq_a: str, seq_b: str, k: int = 11) -> Dict[str, float]:
    a = seq_a.upper()
    b = seq_b.upper()
    sa = {a[i:i + k] for i in range(max(0, len(a) - k + 1)) if "N" not in a[i:i + k]}
    sb = {b[i:i + k] for i in range(max(0, len(b) - k + 1)) if "N" not in b[i:i + k]}
    if not sa or not sb:
        return {"shared": 0, "a_in_b": 0.0, "b_in_a": 0.0}
    inter = len(sa & sb)
    return {"shared": inter, "a_in_b": round(inter / len(sa), 4), "b_in_a": round(inter / len(sb), 4)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stream-list", required=True)
    ap.add_argument("--ref-fasta", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--hmm-db", required=True)
    ap.add_argument("--kcon-fa", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    urls: Dict[str, str] = {}
    with Path(args.stream_list).open("r", encoding="utf-8") as fh:
        for ln in fh:
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            parts = ln.split("\t")
            if len(parts) >= 2:
                urls[parts[0]] = parts[1]

    cases = [
        ("NA19307_dUTPase_OBSCN", "NA19307_hap1_hprc_r3_v232", "chr1", 228249329),
        ("HG02676_PALS1_exon8_L1HS", "HG02676_hap2_hprc_r3_v232", "chr14", 67303605),
        ("HG04216_TRIM44_3UTR_L1HS", "HG04216_hap2_hprc_r3_v232", "chr11", 35814843),
        ("HG04153_ERN1_UTR_L1HS", "HG04153_hap1_hprc_r3_v232", "chr17", 64094378),
    ]

    ref_fa = Path(args.ref_fasta)
    gtf_path = Path(args.gtf)
    dut_cds = _extract_dut_cds_from_gtf(ref_fa, gtf_path)
    dut_prot = translate_dna(dut_cds) if dut_cds else ""

    with FastaReader(ref_fa) as rdr:
        hervl_adj = rdr.fetch("chr1", 228249329 + 1339, 228249329 + 3761)
        pals1_ex8_ctx = rdr.fetch("chr14", 67303521, 67303635)  # exon8 [67303521..67303599] + 36 bp intron8

    kcon_seq = ""
    with Path(args.kcon_fa).open("r", encoding="utf-8") as fh:
        kcon_seq = "".join(ln.strip() for ln in fh if ln.strip() and not ln.startswith(">"))

    results: Dict[str, object] = {
        "human_DUT_cds_len": len(dut_cds),
        "human_DUT_prot_len": len(dut_prot),
        "PALS1_exon8_end_plus_36bp_intron8_ref": pals1_ex8_ctx[-50:],
        "cases": {},
    }

    with tempfile.TemporaryDirectory(prefix="pan_herv_seqver_") as tmp:
        tdir = Path(tmp)
        for label, stem, chrom, pos in cases:
            url = urls.get(stem, "")
            if not url:
                results["cases"][label] = {"ok": False, "error": f"missing_url:{stem}"}
                continue
            asm_fa = tdir / f"{stem}.fa"
            _stream_fasta(url, asm_fa)
            info = _extract_exact_insertion(asm_fa, ref_fa, chrom, pos, tdir, threads=args.threads)
            asm_fa.unlink(missing_ok=True)
            asm_fa.with_suffix(".fa.fai").unlink(missing_ok=True)

            if not info.get("ok"):
                results["cases"][label] = info
                continue

            ins_seq = str(info.pop("ins_seq"))
            info.pop("asm_slice", None)
            orfs = find_orfs(ins_seq, mode="met_to_stop", min_aa_len=100, strands=("+", "-"))
            orf_map = {f"{label}__orf_{i}": o.protein_seq for i, o in enumerate(orfs, 1)}
            dom_hits = run_hmmer_scan(orf_map, Path(args.hmm_db), program="hmmsearch", threads=args.threads) if orf_map else {}

            orf_summary = []
            for i, o in enumerate(orfs, 1):
                oid = f"{label}__orf_{i}"
                hs = dom_hits.get(oid, [])
                if hs or o.aa_len >= 250:
                    entry = {
                        "orf_id": oid,
                        "strand": o.strand,
                        "nt_start": o.start_nt,
                        "nt_end": o.end_nt,
                        "aa_len": o.aa_len,
                        "domains": [f"{h.profile_name}:{h.ali_from}-{h.ali_to}({h.i_evalue:.1e})" for h in hs],
                    }
                    if label == "NA19307_dUTPase_OBSCN" and hs:
                        entry["aa_seq"] = o.protein_seq
                        entry["aa_5mer_vs_human_DUT"] = _kmer_jaccard_and_containment(o.protein_seq, dut_prot, k=5)
                    orf_summary.append(entry)
            info["orfs"] = orf_summary

            if label == "NA19307_dUTPase_OBSCN":
                # Align insert to GRCh38 primary + DUT CDS + adjacent HERVL-int + KCON
                ins_fa = tdir / "dut_ins.fa"
                write_fasta(ins_fa, [("NA19307_ins", ins_seq)])
                # Check DNA k-mer overlap vs DUT exons, adjacent HERVL, and KCON
                info["dna_11mer_vs_human_DUT_cds_fwd"] = _kmer_jaccard_and_containment(ins_seq, dut_cds, k=11)
                info["dna_11mer_vs_human_DUT_cds_rev"] = _kmer_jaccard_and_containment(reverse_complement(ins_seq), dut_cds, k=11)
                info["dna_11mer_vs_adj_HERVL_fwd"] = _kmer_jaccard_and_containment(ins_seq, hervl_adj, k=11)
                info["dna_11mer_vs_adj_HERVL_rev"] = _kmer_jaccard_and_containment(reverse_complement(ins_seq), hervl_adj, k=11)
                info["dna_11mer_vs_KCON_fwd"] = _kmer_jaccard_and_containment(ins_seq, kcon_seq, k=11)
                info["dna_11mer_vs_KCON_rev"] = _kmer_jaccard_and_containment(reverse_complement(ins_seq), kcon_seq, k=11)
                # Map insert to full hg38.p14.fa to find its exact source locus in the human genome!
                map_ref = subprocess.run(
                    ["minimap2", "-x", "asm20", "-c", "-t", str(args.threads), str(ref_fa), str(ins_fa)],
                    check=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                top_hits = []
                for ln in map_ref.stdout.splitlines():
                    c = ln.split("\t")
                    if len(c) >= 12:
                        top_hits.append({
                            "qstart": int(c[2]), "qend": int(c[3]), "strand": c[4],
                            "ref_chrom": c[5], "ref_start": int(c[7]), "ref_end": int(c[8]),
                            "nmatch": int(c[9]), "alen": int(c[10]), "mapq": int(c[11]),
                        })
                top_hits.sort(key=lambda x: (-x["nmatch"], -x["alen"]))
                info["hg38_minimap2_source_hits"] = top_hits[:10]

            if label == "HG02676_PALS1_exon8_L1HS":
                # Report exact distance relative to PALS1 MANE_Select exon 8 [67303521..67303599] and 5' splice donor [67303599..67303605]
                bp = int(info["ref_bp_0based"])
                info["pals1_exon8_end_0based"] = 67303599
                info["bp_minus_exon8_end"] = bp - 67303599
                info["pals1_intron8_first15bp_ref"] = pals1_ex8_ctx[78:93]

            results["cases"][label] = info

    out_p = Path(args.out_json)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote sequence verification report to {out_p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
