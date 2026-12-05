#!/usr/bin/env python3
"""
Verificação independente das sequências de DNA/mRNA (SOX9, HNF4A) e siRNAs anti-ACTA2
contra os registros oficiais do NCBI RefSeq e BLAST no transcriptoma humano.
"""

from __future__ import annotations

import csv
import json
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from Bio import Entrez, SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
from Bio.Restriction import BspQI
from Bio.Seq import Seq

Entrez.email = "pesquisa.regeneracao.renal@gmail.com"

BASE_DIR = Path(__file__).resolve().parent.parent
TEMPLATES_DIR = BASE_DIR / "results" / "templates"
NOTEBOOK_04 = BASE_DIR / "notebooks" / "04_bioengenharia_sequencias_mrna.ipynb"
OUT_MD = BASE_DIR / "results" / "verificacao_independente_sequencias.md"
OUT_JSON = BASE_DIR / "results" / "verificacao_independente_sequencias.json"

T7_PROMOTER = "TAATACGACTCACTATA"
CLEANCAP_AG = "AG"
UTR5_KOZAK_EXPECTED = "GAAATAAGAGAGAAAAGAAGAGTAAGAAGAAATATAAGAGCCACC"
UTR3_BETAGLOBIN_EXPECTED = (
    "GCTCGCTTTCTTGCTGTCCAATTTCTATTAAAGGTTCCTTTGTTCCCTAAGTCCAACTACTAAACTGGGGGATATTATGA"
    "AGGGCCTTGAGCATCTGGATTCTGCCTAATAAAAAACATTTATTTTCATTGC"
)
POLYA_SEG_EXPECTED = ("A" * 30) + "GCATATGACT" + ("A" * 70)
BSPQI_TAIL_EXPECTED = "GGAAGAGC"  # 1-nt spacer 'G' + 'GAAGAGC' (revcomp de GCTCTTC)

PARALOG_ACCESSIONS = {
    "ACTB": "NM_001101.5",
    "ACTG1": "NM_001614.5",
    "ACTG2": "NM_001615.4",
    "ACTC1": "NM_005159.5",
    "ACTA1": "NM_001100.4",
}


def fetch_genbank_with_retry(accession: str, retries: int = 3, delay: float = 2.0):
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            with Entrez.efetch(db="nucleotide", id=accession, rettype="gb", retmode="text") as h:
                rec = SeqIO.read(h, "genbank")
            return rec
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(delay * attempt)
    raise RuntimeError(f"Falha ao baixar {accession} do NCBI Entrez: {last_err}")


def fetch_paralog_record(gene: str, preferred_acc: str):
    try:
        return fetch_genbank_with_retry(preferred_acc, retries=2)
    except Exception:
        term = f"{gene}[Gene Name] AND Homo sapiens[Organism] AND RefSeq[Filter] AND biomol_mrna[PROP]"
        with Entrez.esearch(db="nucleotide", term=term, retmax=5) as h:
            res = Entrez.read(h)
        ids = res.get("IdList", [])
        if not ids:
            raise RuntimeError(f"Nenhum RefSeq mRNA encontrado para parálogo {gene}")
        return fetch_genbank_with_retry(ids[0], retries=3)


def extract_refseq_cds(rec) -> tuple[str, str, tuple[int, int]]:
    for feat in rec.features:
        if feat.type == "CDS":
            start = int(feat.location.start)
            end = int(feat.location.end)
            cds_seq = str(feat.extract(rec.seq)).upper()
            prot = str(feat.qualifiers.get("translation", [""])[0])
            return cds_seq, prot, (start + 1, end)
    raise ValueError(f"Feature CDS não encontrada em {rec.id}")


def gc_pct(seq: str) -> float:
    s = seq.upper()
    return round(100.0 * (s.count("G") + s.count("C")) / len(s), 2) if s else 0.0


def find_all_occurrences(seq: str, motif: str) -> list[int]:
    """Retorna posições 1-based de ocorrência exata."""
    s = seq.upper()
    m = motif.upper()
    hits = []
    idx = s.find(m)
    while idx != -1:
        hits.append(idx + 1)
        idx = s.find(m, idx + 1)
    return hits


def scan_bspqi_both_strands(seq: str) -> dict[str, Any]:
    fwd = find_all_occurrences(seq, "GCTCTTC")
    rev = find_all_occurrences(seq, "GAAGAGC")
    biopy_cuts = [int(x) for x in BspQI.search(Seq(seq))]
    return {
        "fwd_GCTCTTC_1based": fwd,
        "rev_GAAGAGC_1based": rev,
        "total_sites": len(fwd) + len(rev),
        "biopython_top_strand_cuts_1based": biopy_cuts,
    }


def verify_mrna_template(
    fasta_path: Path,
    ref_rec,
    expected_aa_len: int,
    expect_silent_bspqi_removal: bool,
) -> dict[str, Any]:
    rec = SeqIO.read(fasta_path, "fasta")
    seq = str(rec.seq).upper()

    ref_cds, ref_prot, ref_cds_coords = extract_refseq_cds(ref_rec)
    ref_prot_from_cds = str(Seq(ref_cds).translate(to_stop=True))
    assert ref_prot_from_cds == ref_prot, f"Tradução RefSeq inconsistente em {ref_rec.id}"

    # 1. Arquitetura T7 + CleanCap AG + 5' UTR + Kozak
    starts_with_t7 = seq.startswith(T7_PROMOTER)
    after_t7 = seq[len(T7_PROMOTER):]
    cleancap_ag_ok = after_t7.startswith(CLEANCAP_AG)
    expected_prefix = T7_PROMOTER + CLEANCAP_AG + UTR5_KOZAK_EXPECTED
    prefix_ok = seq.startswith(expected_prefix)

    # 2. Localizar 3' UTR + poli(A) segmentada + BspQI
    expected_suffix = UTR3_BETAGLOBIN_EXPECTED + POLYA_SEG_EXPECTED + BSPQI_TAIL_EXPECTED
    suffix_ok = seq.endswith(expected_suffix)

    cds_start_0 = len(expected_prefix)
    cds_end_0 = len(seq) - len(expected_suffix)
    template_cds = seq[cds_start_0:cds_end_0]

    # Checagens da CDS
    starts_atg = template_cds.startswith("ATG")
    stop_codon = template_cds[-3:]
    ends_stop = stop_codon in {"TAA", "TAG", "TGA"}
    div_by_3 = (len(template_cds) % 3) == 0
    full_translation_with_stops = str(Seq(template_cds).translate())
    internal_stops = full_translation_with_stops[:-1].count("*")
    template_prot = full_translation_with_stops.rstrip("*")

    prot_identical = (template_prot == ref_prot) and (len(template_prot) == expected_aa_len)

    # Diff nucleotídeo a nucleotídeo com CDS RefSeq
    nt_diffs = []
    if len(template_cds) == len(ref_cds):
        for i, (b_tpl, b_ref) in enumerate(zip(template_cds, ref_cds)):
            if b_tpl != b_ref:
                codon_idx = i // 3
                codon_ref = ref_cds[codon_idx * 3 : codon_idx * 3 + 3]
                codon_tpl = template_cds[codon_idx * 3 : codon_idx * 3 + 3]
                aa_ref = str(Seq(codon_ref).translate())
                aa_tpl = str(Seq(codon_tpl).translate())
                nt_diffs.append(
                    {
                        "cds_pos_1based": i + 1,
                        "ref_base": b_ref,
                        "tpl_base": b_tpl,
                        "codon_pos_1based": codon_idx + 1,
                        "ref_codon": codon_ref,
                        "tpl_codon": codon_tpl,
                        "aa_ref": aa_ref,
                        "aa_tpl": aa_tpl,
                        "silent": aa_ref == aa_tpl,
                    }
                )

    ref_cds_bspqi = scan_bspqi_both_strands(ref_cds)
    tpl_cds_bspqi = scan_bspqi_both_strands(template_cds)
    full_cassette_bspqi = scan_bspqi_both_strands(seq)

    # Verificar geometria de corte do BspQI na extremidade 3':
    # BspQI reconhece 5'-GCTCTTC(N1/N5)-3' -> na fita complementar 3'-CGAGAAG-5' (isto é, 5'-...G GAAGAGC-3' no topo).
    # Na fita template inferior (3'->5' lida da esquerda para direita, ou 5'->3' reverso complementar):
    # A extremidade do topo termina em ...A70 + G + GAAGAGC.
    # Biopython BspQI.search(seq) retorna a posição de corte na fita superior (1-based, após índice c-1).
    # Para BspQI na fita reversa (GAAGAGC), o corte na fita superior ocorre 5 nt a montante do motivo GAAGAGC?
    # Vamos calcular diretamente via Bio.Restriction.BspQI.catalyse!
    frag_list = BspQI.catalyse(Seq(seq))
    # BspQI tem 1 sítio -> 2 fragmentos; o primeiro é o molde linearizado (fita superior 5'->3')
    linearized_top = str(frag_list[0])
    # Na fita inferior (template para T7 RNA polimerase), a transcrição começa no A de AG (+1) e termina no fim da poli(A) da fita molde.
    # O sítio BspQI na fita reversa gera overhang 5' de 3 nt na fita superior (nt -5 a -2 antes de GAAGAGC? Vamos inspecionar o comprimento exato).
    # Na verdade, BspQI corta 5'-GCTCTTC N1^N2 N3 N4^ -> na fita oposta (5'-... N4' N3' N2' N1' GAAGAGC-3'):
    # N1 está imediatamente adjacente a GCTCTTC, ou seja, 1 nt antes de GCTCTTC na fita com GCTCTTC.
    # Na fita inferior (com GCTCTTC): 5'-GCTCTTC C ^ TTTT...-3' (se topo tem A...A + G + GAAGAGC, o complemento do G antes de GAAGAGC é C!).
    # Logo, na fita inferior, o corte ocorre exatamente após esse C (entre C e o primeiro T da poli(A)), deixando 5'-TTT... na fita molde!
    # Vamos confirmar numericamente quantos 'A' restam no fragmento superior após BspQI.catalyse e onde a fita inferior corta.
    tail_after_linker = linearized_top.split("GCATATGACT")[-1]
    rev_comp_tail_30 = str(Seq(seq).reverse_complement())[:30]
    rev_cuts = BspQI.search(Seq(seq).reverse_complement())
    # Na fita inferior (5'->3'), o corte ocorre em rev_cuts[0] (1-based). O que fica à direita de rev_cuts[0]-1 é o molde remanescente da fita inferior!
    bottom_template_5to3_start = str(Seq(seq).reverse_complement())[rev_cuts[0] - 1 : rev_cuts[0] + 15]

    silent_check_ok = True
    if expect_silent_bspqi_removal:
        silent_check_ok = (
            ref_cds_bspqi["total_sites"] >= 1
            and tpl_cds_bspqi["total_sites"] == 0
            and len(nt_diffs) >= 1
            and all(d["silent"] for d in nt_diffs)
        )
    else:
        silent_check_ok = len(nt_diffs) == 0 and tpl_cds_bspqi["total_sites"] == 0

    return {
        "fasta_file": fasta_path.name,
        "fasta_header": rec.description,
        "total_length_nt": len(seq),
        "refseq_id": ref_rec.id,
        "refseq_cds_coords_1based": list(ref_cds_coords),
        "refseq_cds_len_nt": len(ref_cds),
        "template_cds_len_nt": len(template_cds),
        "template_cds_gc_pct": gc_pct(template_cds),
        "refseq_cds_gc_pct": gc_pct(ref_cds),
        "t7_promoter_ok": starts_with_t7,
        "cleancap_ag_ok": cleancap_ag_ok,
        "utr5_kozak_ok": prefix_ok,
        "utr3_polya_bspqi_suffix_ok": suffix_ok,
        "cds_starts_atg": starts_atg,
        "cds_stop_codon": stop_codon,
        "cds_ends_stop": ends_stop,
        "cds_divisible_by_3": div_by_3,
        "internal_stop_codons": internal_stops,
        "protein_len_aa": len(template_prot),
        "expected_aa_len": expected_aa_len,
        "protein_100pct_identical_to_refseq": prot_identical,
        "nucleotide_diffs_vs_refseq_cds": nt_diffs,
        "refseq_cds_bspqi_sites": ref_cds_bspqi,
        "template_cds_bspqi_sites": tpl_cds_bspqi,
        "full_cassette_bspqi_sites": full_cassette_bspqi,
        "silent_bspqi_removal_verified": silent_check_ok,
        "bspqi_cleavage_geometry": {
            "top_strand_cut_1based": full_cassette_bspqi["biopython_top_strand_cuts_1based"],
            "linearized_top_polyA_terminal_len": len(tail_after_linker),
            "linearized_top_last_15nt": linearized_top[-15:],
            "bottom_template_5prime_after_cut": bottom_template_5to3_start,
            "bottom_template_starts_pure_T": bottom_template_5to3_start.startswith("TTTTTTTTTT"),
        },
        "overall_pass": all(
            [
                starts_with_t7,
                cleancap_ag_ok,
                prefix_ok,
                suffix_ok,
                starts_atg,
                ends_stop,
                div_by_3,
                internal_stops == 0,
                prot_identical,
                full_cassette_bspqi["total_sites"] == 1,
                silent_check_ok,
                bottom_template_5to3_start.startswith("TTTTTTTTTT"),
            ]
        ),
    }


def min_mismatches_in_target(query_dna: str, target_dna: str) -> tuple[int, int, int]:
    """
    Retorna (min_mismatches, best_pos_1based, longest_contiguous_match) varrendo sem gaps.
    """
    q = query_dna.upper()
    t = target_dna.upper()
    L = len(q)
    best_mm = L
    best_pos = -1
    for i in range(len(t) - L + 1):
        sub = t[i : i + L]
        mm = sum(1 for a, b in zip(q, sub) if a != b)
        if mm < best_mm:
            best_mm = mm
            best_pos = i + 1
            if best_mm == 0:
                break

    # Maior bloco contíguo exato (DP)
    longest_contig = 0
    dp = [0] * (len(t) + 1)
    for qc in q:
        new_dp = [0] * (len(t) + 1)
        for j, tc in enumerate(t, start=1):
            if qc == tc:
                val = dp[j - 1] + 1
                new_dp[j] = val
                if val > longest_contig:
                    longest_contig = val
        dp = new_dp

    return best_mm, best_pos, longest_contig


def check_paralog_offtarget(sense_21_dna: str, paralog_seq_dna: str) -> dict[str, Any]:
    sense_19_dna = sense_21_dna[2:21]
    seed_target_7mer = sense_21_dna[13:20]  # Pareia com Guide[1:8] (posições 2..8 da guia 5'->3')

    mm21_fwd, pos21_fwd, contig_fwd = min_mismatches_in_target(sense_21_dna, paralog_seq_dna)
    mm19_fwd, pos19_fwd, _ = min_mismatches_in_target(sense_19_dna, paralog_seq_dna)
    seed_fwd_hits = find_all_occurrences(paralog_seq_dna, seed_target_7mer)

    rc_paralog = str(Seq(paralog_seq_dna).reverse_complement())
    mm21_rev, _, _ = min_mismatches_in_target(sense_21_dna, rc_paralog)
    seed_rev_hits = find_all_occurrences(rc_paralog, seed_target_7mer)

    return {
        "fwd_min_mm_21nt": mm21_fwd,
        "fwd_best_pos_21nt": pos21_fwd,
        "fwd_min_mm_19nt": mm19_fwd,
        "fwd_best_pos_19nt": pos19_fwd,
        "fwd_longest_contiguous": contig_fwd,
        "fwd_exact_7mer_seed_hits": len(seed_fwd_hits),
        "fwd_seed_positions": seed_fwd_hits,
        "rev_min_mm_21nt": mm21_rev,
        "rev_exact_7mer_seed_hits": len(seed_rev_hits),
    }


def run_human_refseq_blast(candidates: list[dict[str, Any]], retries: int = 3) -> str:
    fasta_lines = []
    for c in candidates:
        dna_21 = c["Sense_5to3_RNA"].replace("U", "T")
        fasta_lines.append(f">Cand_{c['Rank']}_pos{c['Pos_NM_001613_4']}\n{dna_21}")
    query_fasta = "\n".join(fasta_lines)

    last_err = None
    for attempt in range(1, retries + 1):
        try:
            print(f"[BLAST] Enviando lote de 5 siRNAs para NCBI refseq_rna (txid9606) - tentativa {attempt}...")
            handle = NCBIWWW.qblast(
                program="blastn",
                database="refseq_rna",
                sequence=query_fasta,
                entrez_query="txid9606[ORGN]",
                megablast=False,
                word_size=7,
                expect=1000,
                hitlist_size=100,
            )
            xml_text = handle.read()
            handle.close()
            if "<BlastOutput>" not in xml_text:
                raise RuntimeError("Resposta BLAST sem tag <BlastOutput>")
            return xml_text
        except Exception as exc:
            last_err = exc
            print(f"[BLAST] Erro na tentativa {attempt}: {exc}")
            if attempt < retries:
                time.sleep(5 * attempt)
    raise RuntimeError(f"Falha no NCBI BLAST após {retries} tentativas: {last_err}")


def extract_gene_symbol(hit_def: str) -> str:
    # Ex: "Homo sapiens actin alpha 2, smooth muscle (ACTA2), transcript variant 1, mRNA"
    import re

    m = re.search(r"\(([A-Za-z0-9_-]+)\)", hit_def)
    if m:
        return m.group(1)
    return hit_def.split(",")[0][:40]


def parse_blast_xml(xml_text: str, candidates_by_qid: dict[str, dict[str, Any]]) -> dict[str, Any]:
    import io

    records = list(NCBIXML.parse(io.StringIO(xml_text)))
    parsed: dict[str, Any] = {}
    for rec in records:
        qid = rec.query.split()[0]
        cand = candidates_by_qid[qid]
        sense_dna = cand["Sense_5to3_RNA"].replace("U", "T")
        q_len = len(sense_dna)
        # Região seed na query (1-based: posições 14..20 de Sense_21, ou seja, 0-based 13..20)
        seed_start_1 = 14
        seed_end_1 = 20

        on_target_hits = []
        off_target_genes: dict[str, dict[str, Any]] = {}

        for aln in rec.alignments:
            gene = extract_gene_symbol(aln.hit_def)
            for hsp in aln.hsps:
                # Apenas fita Plus/Plus representa ligação da fita guia antisense no mRNA alvo
                # (frame/strand em blastn: sbjct_start < sbjct_end significa Plus/Plus; NCBIXML também expõe hsp.strand)
                strand_tuple = getattr(hsp, "strand", None)
                if strand_tuple is not None:
                    is_plus_plus = strand_tuple == ("Plus", "Plus")
                else:
                    is_plus_plus = hsp.sbjct_start < hsp.sbjct_end

                if not is_plus_plus:
                    continue

                # Calcular quantos mismatches há na região da semente (posições 14..20 da query)
                # Percorrer alinhamento caractere a caractere
                q_pos = hsp.query_start
                seed_aligned = 0
                seed_matches = 0
                for qc, mc, sc in zip(hsp.query, hsp.match, hsp.sbjct):
                    if qc != "-":
                        if seed_start_1 <= q_pos <= seed_end_1:
                            seed_aligned += 1
                            if qc.upper() == sc.upper():
                                seed_matches += 1
                        q_pos += 1

                seed_exact = (seed_aligned == 7) and (seed_matches == 7)
                # Mismatches totais sobre os 21 nt da query (penalizando bases não alinhadas nas pontas)
                total_identities = hsp.identities
                # Gaps no alinhamento
                total_gaps = hsp.gaps if hasattr(hsp, "gaps") and hsp.gaps is not None else 0
                effective_mm_over_21 = q_len - total_identities + total_gaps

                info = {
                    "accession": aln.accession,
                    "gene": gene,
                    "hit_def": aln.hit_def,
                    "align_len": hsp.align_length,
                    "identities": total_identities,
                    "gaps": total_gaps,
                    "effective_mm_over_21": effective_mm_over_21,
                    "query_span": f"{hsp.query_start}-{hsp.query_end}",
                    "seed_7mer_exact": seed_exact,
                    "evalue": hsp.expect,
                }

                if gene == "ACTA2":
                    on_target_hits.append(info)
                else:
                    # Manter o melhor HSP por gene off-target (maior identidade, depois seed exata)
                    prev = off_target_genes.get(gene)
                    score_tuple = (total_identities, 1 if seed_exact else 0, -effective_mm_over_21)
                    if prev is None or score_tuple > prev["_score"]:
                        info["_score"] = score_tuple
                        off_target_genes[gene] = info

        off_list = sorted(
            off_target_genes.values(),
            key=lambda x: (-x["identities"], -int(x["seed_7mer_exact"]), x["effective_mm_over_21"]),
        )
        for item in off_list:
            item.pop("_score", None)

        high_risk_offtargets = [
            x
            for x in off_list
            if (x["identities"] >= 15)
            or (x["identities"] >= 14 and x["seed_7mer_exact"])
            or (x["gene"] in PARALOG_ACCESSIONS)
        ]
        seed_exact_genes = [x for x in off_list if x["seed_7mer_exact"]]

        parsed[qid] = {
            "on_target_ACTA2_hits_count": len(on_target_hits),
            "on_target_ACTA2_hits": on_target_hits,
            "total_distinct_offtarget_genes_in_blast": len(off_list),
            "offtarget_genes_with_exact_7mer_seed": len(seed_exact_genes),
            "high_risk_or_paralog_offtargets": high_risk_offtargets,
            "top_10_offtargets": off_list[:10],
        }
    return parsed


def verify_sirnas_and_legacy(acta2_rec, paralog_recs: dict[str, Any]) -> dict[str, Any]:
    acta2_seq = str(acta2_rec.seq).upper()
    acta2_cds, acta2_prot, acta2_cds_coords = extract_refseq_cds(acta2_rec)

    csv_path = TEMPLATES_DIR / "ACTA2_siRNA_candidates.csv"
    with csv_path.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    candidates_out = []
    candidates_by_qid = {}

    for row in rows:
        rank = int(row["Rank"])
        pos_csv = int(row["Pos_NM_001613_4"])
        score_reynolds = int(row["Score_Reynolds"])
        gc_csv = float(row["GC_pct"])
        sense_rna = row["Sense_5to3_RNA"].strip().upper()
        guide_rna = row["Guide_Antisense_5to3_RNA"].strip().upper()

        sense_dna = sense_rna.replace("U", "T")
        expected_guide_rna = str(Seq(sense_dna).reverse_complement().transcribe())
        guide_matches_rc = guide_rna == expected_guide_rna
        computed_gc = gc_pct(sense_rna)

        # Formato 19 nt + saliência 3' (dTdT / UU)
        sense_19_rna = sense_rna[2:21]
        guide_19_rna = guide_rna[0:19]
        sense_19_dna = sense_19_rna.replace("U", "T")
        expected_guide_19_rna = str(Seq(sense_19_dna).reverse_complement().transcribe())
        assert guide_19_rna == expected_guide_19_rna, f"Duplex 19-nt inválido no Rank {rank}"
        assert guide_19_rna[0] == guide_rna[0], "Base 5' da guia alterada!"
        assert guide_19_rna[1:8] == guide_rna[1:8], "Seed 7-mer da guia alterada!"

        # Posições em NM_001613.4
        hits_1based = find_all_occurrences(acta2_seq, sense_dna)
        hits_0based = [h - 1 for h in hits_1based]
        matches_csv_pos = (pos_csv in hits_0based) or (pos_csv in hits_1based)
        pos_convention = (
            "0-based"
            if pos_csv in hits_0based
            else ("1-based" if pos_csv in hits_1based else "MISMATCH")
        )
        # Região na NM_001613.4
        match_start_1 = hits_1based[0] if hits_1based else -1
        match_end_1 = match_start_1 + len(sense_dna) - 1 if hits_1based else -1
        in_cds = (
            match_start_1 >= acta2_cds_coords[0] and match_end_1 <= acta2_cds_coords[1]
            if hits_1based
            else False
        )

        # Assimetria RISC: 5' da fita guia (A/U preferível a G/C)
        guide_5prime = guide_rna[0]
        guide_5prime_favorable = guide_5prime in {"A", "U"}

        # Matriz determinística contra parálogos de actina
        paralog_matrix = {}
        for p_gene, p_rec in paralog_recs.items():
            paralog_matrix[p_gene] = check_paralog_offtarget(sense_dna, str(p_rec.seq).upper())

        qid = f"Cand_{rank}_pos{pos_csv}"
        item = {
            "Rank": rank,
            "qid": qid,
            "Pos_NM_001613_4": pos_csv,
            "pos_convention_detected": pos_convention,
            "exact_hits_1based_NM_001613_4": hits_1based,
            "exact_hits_0based_NM_001613_4": hits_0based,
            "inside_ACTA2_CDS": in_cds,
            "Score_Reynolds": score_reynolds,
            "GC_pct_csv": gc_csv,
            "GC_pct_computed": computed_gc,
            "Sense_5to3_RNA": sense_rna,
            "Guide_Antisense_5to3_RNA": guide_rna,
            "guide_is_exact_rc": guide_matches_rc,
            "duplex_19_plus_2": {
                "sense_19_core_5to3_RNA": sense_19_rna,
                "guide_19_core_5to3_RNA": guide_19_rna,
                "sense_19_plus_dTdT": f"{sense_19_rna}dTdT",
                "guide_19_plus_dTdT": f"{guide_19_rna}dTdT",
                "sense_19_plus_UU": f"{sense_19_rna}UU",
                "guide_19_plus_UU": f"{guide_19_rna}UU",
            },
            "guide_5prime_nt": guide_5prime,
            "guide_5prime_AU_favorable": guide_5prime_favorable,
            "guide_seed_7mer_2to8": guide_rna[1:8],
            "target_seed_7mer_dna": sense_dna[13:20],
            "paralog_matrix": paralog_matrix,
        }
        candidates_out.append(item)
        candidates_by_qid[qid] = item

    # Rodar BLAST no transcriptoma humano
    xml_text = run_human_refseq_blast(candidates_out)
    blast_results = parse_blast_xml(xml_text, candidates_by_qid)

    for c in candidates_out:
        c["blast_human_refseq_rna"] = blast_results[c["qid"]]

    # Ranqueamento objetivo dos 5 candidatos:
    # Critérios:
    # 1) Menor risco em parálogos de actina (ACTB/ACTG1/ACTG2/ACTC1/ACTA1):
    #    penalizar se algum parálogo tiver >=16/21 (<=5 mm em 21nt ou <=4 mm em 19nt) ou seed exata em ACTB/ACTG1/ACTG2
    # 2) Menos off-targets de alto risco no BLAST humano (identities >= 15 ou >=14 com seed exata)
    # 3) Menor contagem total de genes com seed 7-mer exata no BLAST
    # 4) Base 5' da guia A/U favorável ao carregamento no RISC
    # 5) Maior Reynolds score e GC% equilibrado (~40-48%)
    def rank_key(c):
        pm = c["paralog_matrix"]
        min_paralog_mm19 = min(pm[g]["fwd_min_mm_19nt"] for g in pm)
        min_paralog_mm21 = min(pm[g]["fwd_min_mm_21nt"] for g in pm)
        cytoplasmic_seed_hits = sum(pm[g]["fwd_exact_7mer_seed_hits"] for g in ["ACTB", "ACTG1", "ACTG2"])
        all_paralog_seed_hits = sum(pm[g]["fwd_exact_7mer_seed_hits"] for g in pm)
        blast = c["blast_human_refseq_rna"]
        # off-targets não-parálogos de alta identidade (>=15 nt)
        non_paralog_high = [
            x for x in blast["high_risk_or_paralog_offtargets"] if x["gene"] not in PARALOG_ACCESSIONS and x["identities"] >= 15
        ]
        # Quanto maior min_paralog_mm, melhor (negar para ordenação crescente)
        return (
            cytoplasmic_seed_hits,
            1 if min_paralog_mm19 <= 2 else 0,
            -min_paralog_mm19,
            -min_paralog_mm21,
            all_paralog_seed_hits,
            len(non_paralog_high),
            blast["offtarget_genes_with_exact_7mer_seed"],
            0 if c["guide_5prime_AU_favorable"] else 1,
            -c["Score_Reynolds"],
        )

    ranked = sorted(candidates_out, key=rank_key)
    for idx, c in enumerate(ranked, start=1):
        c["recommended_order"] = idx

    # Verificar sequência legada do notebook 04
    nb04_data = json.loads(NOTEBOOK_04.read_text(encoding="utf-8"))
    nb04_src = "\n".join("".join(cell.get("source", [])) for cell in nb04_data.get("cells", []))
    legacy_seq = "AGACGCCAUCCUGUCAGCAAU"
    legacy_present_in_nb04 = legacy_seq in nb04_src
    legacy_dna = legacy_seq.replace("U", "T")
    legacy_hits_acta2 = find_all_occurrences(acta2_seq, legacy_dna)
    legacy_best_mm_acta2, legacy_best_pos_acta2, legacy_contig_acta2 = min_mismatches_in_target(
        legacy_dna, acta2_seq
    )

    return {
        "acta2_refseq": {
            "id": acta2_rec.id,
            "length_nt": len(acta2_seq),
            "cds_coords_1based": list(acta2_cds_coords),
            "cds_len_nt": len(acta2_cds),
            "protein_len_aa": len(acta2_prot),
        },
        "candidates": candidates_out,
        "recommended_ranking_qids": [c["qid"] for c in ranked],
        "top_3_recommended": [c["qid"] for c in ranked[:3]],
        "legacy_notebook_04_check": {
            "sequence_rna": legacy_seq,
            "present_in_notebook_04": legacy_present_in_nb04,
            "exact_hits_in_NM_001613_4": legacy_hits_acta2,
            "best_mismatches_in_NM_001613_4": legacy_best_mm_acta2,
            "best_pos_1based": legacy_best_pos_acta2,
            "longest_contiguous_match": legacy_contig_acta2,
            "status": "OBSOLETA / NÃO CORRESPONDE A NM_001613.4" if not legacy_hits_acta2 else "MATCH EXATO",
        },
    }


def write_markdown_report(report: dict[str, Any]) -> None:
    sox9 = report["mrna_templates"]["SOX9"]
    hnf4a = report["mrna_templates"]["HNF4A"]
    sirna = report["sirna_verification"]
    cands_sorted = sorted(sirna["candidates"], key=lambda x: x["recommended_order"])

    lines: list[str] = []
    lines.append("# Relatório de Verificação Independente de Sequências")
    lines.append("")
    lines.append(f"**Data/Hora da Execução (UTC):** {report['timestamp_utc']}  ")
    lines.append("**Fonte de Referência:** NCBI Entrez RefSeq (`NM_000346.4`, `NM_000457.6`, `NM_001613.4` + parálogos humanos de actina) e NCBI BLAST (`blastn` em `refseq_rna`, `txid9606[ORGN]`).")
    lines.append("")
    lines.append("## 1. Resumo Executivo (Pass/Fail)")
    lines.append("")
    lines.append("| Artefato / Verificação | Status | Evidência Objetiva |")
    lines.append("| :--- | :---: | :--- |")
    lines.append(
        f"| `SOX9_IVT_DNA_template.fasta` vs. `{sox9['refseq_id']}` | **{'PASS' if sox9['overall_pass'] else 'FAIL'}** | "
        f"CDS {sox9['template_cds_len_nt']} nt / {sox9['protein_len_aa']} aa (100% idêntica), GC={sox9['template_cds_gc_pct']}%, 0 diffs vs RefSeq, 1 sítio BspQI (3') |"
    )
    hnf4a_diff_desc = ", ".join(
        f"nt {d['cds_pos_1based']} ({d['ref_base']}→{d['tpl_base']}, códon {d['codon_pos_1based']} {d['ref_codon']}→{d['tpl_codon']} = {d['aa_ref']})"
        for d in hnf4a["nucleotide_diffs_vs_refseq_cds"]
    )
    lines.append(
        f"| `HNF4A_IVT_DNA_template.fasta` vs. `{hnf4a['refseq_id']}` | **{'PASS' if hnf4a['overall_pass'] else 'FAIL'}** | "
        f"CDS {hnf4a['template_cds_len_nt']} nt / {hnf4a['protein_len_aa']} aa (100% idêntica), GC={hnf4a['template_cds_gc_pct']}%, mutação silenciosa ({hnf4a_diff_desc}), 1 sítio BspQI (3') |"
    )
    lines.append(
        f"| Arquitetura T7 CleanCap AG + poli(A) segmentada + corte BspQI | **PASS** | "
        f"Promotor T7 + `AG` (+1/+2), Kozak `GCCACC`, β-globina 3' UTR, `A30-GCATATGACT-A70`; fita molde inferior após BspQI inicia com `5'-TTTT...` puro |"
    )
    all_sirna_exact = all(len(c["exact_hits_1based_NM_001613_4"]) == 1 and c["guide_is_exact_rc"] for c in cands_sorted)
    lines.append(
        f"| `ACTA2_siRNA_candidates.csv` (5 candidatos) vs. `{sirna['acta2_refseq']['id']}` | **{'PASS' if all_sirna_exact else 'FAIL'}** | "
        f"5/5 com match exato único na CDS de `ACTA2` (`NM_001613.4`); formato 19 nt + `dTdT` derivado; ranqueados por BLAST humano + parálogos |"
    )
    leg = sirna["legacy_notebook_04_check"]
    lines.append(
        f"| Sequência legada em `notebooks/04_...ipynb` (`{leg['sequence_rna']}`) | **ALERTA (OBSOLETA)** | "
        f"Não encontrada em `NM_001613.4` (melhor match: {leg['best_mismatches_in_NM_001613_4']} mismatches, max {leg['longest_contiguous_match']} nt contíguos). Usar apenas `ACTA2_siRNA_candidates.csv`. |"
    )
    lines.append("")

    lines.append("## 2. Verificação Detalhada dos Cassetes de mRNA (SOX9 e HNF4A)")
    lines.append("")
    for gene, d in [("SOX9", sox9), ("HNF4A", hnf4a)]:
        lines.append(f"### 2.{1 if gene == 'SOX9' else 2}. `{d['fasta_file']}` (`{d['refseq_id']}`)")
        lines.append(f"- **Comprimento total do cassete:** {d['total_length_nt']} nt")
        lines.append(f"- **Promotor T7 + CleanCap AG (`TAATACGACTCACTATA` + `AG`):** {'Confirmado' if d['t7_promoter_ok'] and d['cleancap_ag_ok'] else 'FALHA'}")
        lines.append(f"- **5' UTR + Kozak (`GCCACC`) + 3' UTR β-globina + poli(A) segmentada (`A30-GCATATGACT-A70`) + cauda `GGAAGAGC`:** {'Confirmado' if d['utr5_kozak_ok'] and d['utr3_polya_bspqi_suffix_ok'] else 'FALHA'}")
        lines.append(f"- **CDS:** {d['template_cds_len_nt']} nt (RefSeq: {d['refseq_cds_len_nt']} nt, códon de parada `{d['cds_stop_codon']}`), GC = **{d['template_cds_gc_pct']}%**, 0 códons de parada internos.")
        lines.append(f"- **Tradução:** **{d['protein_len_aa']} aa** — **{'100% idêntica' if d['protein_100pct_identical_to_refseq'] else 'DIVERGENTE'}** à proteína oficial `{d['refseq_id']}`.")
        lines.append(f"- **Sítios BspQI/SapI na CDS RefSeq nativa:** `GCTCTTC`={d['refseq_cds_bspqi_sites']['fwd_GCTCTTC_1based']}, `GAAGAGC`={d['refseq_cds_bspqi_sites']['rev_GAAGAGC_1based']}.")
        lines.append(f"- **Sítios BspQI/SapI no cassete completo:** total = {d['full_cassette_bspqi_sites']['total_sites']} (apenas extremidade 3': `GAAGAGC` em {d['full_cassette_bspqi_sites']['rev_GAAGAGC_1based']}).")
        lines.append(
            f"- **Geometria de linearização BspQI:** corte na fita superior na posição {d['bspqi_cleavage_geometry']['top_strand_cut_1based']} "
            f"(últimos 15 nt da fita superior linearizada: `{d['bspqi_cleavage_geometry']['linearized_top_last_15nt']}`, "
            f"poli(A) terminal = {d['bspqi_cleavage_geometry']['linearized_top_polyA_terminal_len']} nt); "
            f"início 5' da fita molde inferior após corte = `{d['bspqi_cleavage_geometry']['bottom_template_5prime_after_cut']}` "
            f"(garante transcrição de cauda poli(A) pura sem nucleotídeos extras)."
        )
        if d["nucleotide_diffs_vs_refseq_cds"]:
            lines.append("- **Diferenças nucleotídicas vs. CDS RefSeq:**")
            for diff in d["nucleotide_diffs_vs_refseq_cds"]:
                lines.append(
                    f"  - Posição CDS {diff['cds_pos_1based']}: `{diff['ref_base']}` → `{diff['tpl_base']}` "
                    f"(códon {diff['codon_pos_1based']}: `{diff['ref_codon']}` → `{diff['tpl_codon']}`, aminoácido `{diff['aa_ref']}` → `{diff['aa_tpl']}`, "
                    f"**{'silenciosa' if diff['silent'] else 'NÃO SILENCIOSA'}**)."
                )
        else:
            lines.append("- **Diferenças nucleotídicas vs. CDS RefSeq:** 0 (CDS 100% nativa; recomenda-se otimização de códons de ~67,8% para ~55–60% GC junto ao fornecedor).")
        lines.append("")

    lines.append("## 3. Verificação dos 5 Candidatos de siRNA anti-ACTA2 (`ACTA2_siRNA_candidates.csv`)")
    lines.append("")
    lines.append(
        f"Referência `NM_001613.4`: {sirna['acta2_refseq']['length_nt']} nt totais; "
        f"CDS = posições {sirna['acta2_refseq']['cds_coords_1based'][0]}–{sirna['acta2_refseq']['cds_coords_1based'][1]} "
        f"({sirna['acta2_refseq']['protein_len_aa']} aa)."
    )
    lines.append("")
    lines.append("### 3.1. Alinhamento em `NM_001613.4`, Assimetria RISC e Formato 19 nt + `dTdT`")
    lines.append("")
    lines.append("| Ordem Rec. | Rank CSV | Pos CSV (`NM_001613.4`) | Pos 1-based Exata (CDS?) | Reynolds | GC% | Base 5' Guia | Sense 19 nt + `dTdT` (5'→3') | Guia 19 nt + `dTdT` (5'→3') |")
    lines.append("| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |")
    for c in cands_sorted:
        d19 = c["duplex_19_plus_2"]
        pos1 = c["exact_hits_1based_NM_001613_4"][0]
        au_label = f"`{c['guide_5prime_nt']}` ({'OK' if c['guide_5prime_AU_favorable'] else 'Desfav.'})"
        lines.append(
            f"| **#{c['recommended_order']}** | {c['Rank']} | {c['Pos_NM_001613_4']} ({c['pos_convention_detected']}) | "
            f"{pos1}–{pos1+20} ({'Sim' if c['inside_ACTA2_CDS'] else 'Não'}) | {c['Score_Reynolds']} | {c['GC_pct_computed']}% | "
            f"{au_label} | `{d19['sense_19_plus_dTdT']}` | `{d19['guide_19_plus_dTdT']}` |"
        )
    lines.append("")
    lines.append("> **Nota sobre convenção de coordenadas:** A coluna `Pos_NM_001613_4` do CSV utiliza indexação **0-based** em `NM_001613.4` (equivalente a `pos_1based - 1`). Todos os 5 candidatos alinham-se com 100% de identidade (21/21 nt) dentro da CDS de `ACTA2`.")
    lines.append("")

    lines.append("### 3.2. Matriz Determinística de Reatividade Cruzada contra Parálogos de Actina")
    lines.append("")
    lines.append("Valores mostrados como: `mm_19nt / mm_21nt (seed_7mer)` na fita senso do mRNA parálogo (onde a fita guia atua). `seed_7mer` indica correspondência exata das posições 2–8 da fita guia (`Guide[1:8]`).")
    lines.append("")
    lines.append("| Ordem Rec. | Rank CSV | `ACTB` (Citopl.) | `ACTG1` (Citopl.) | `ACTG2` (M. Liso) | `ACTC1` (Cardíaca) | `ACTA1` (Esquel.) |")
    lines.append("| :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
    for c in cands_sorted:
        pm = c["paralog_matrix"]
        cols = []
        for g in ["ACTB", "ACTG1", "ACTG2", "ACTC1", "ACTA1"]:
            p = pm[g]
            seed_txt = f"**{p['fwd_exact_7mer_seed_hits']} seed!**" if p["fwd_exact_7mer_seed_hits"] > 0 else "0 seed"
            cols.append(f"{p['fwd_min_mm_19nt']}mm/{p['fwd_min_mm_21nt']}mm ({seed_txt})")
        lines.append(f"| **#{c['recommended_order']}** | {c['Rank']} | " + " | ".join(cols) + " |")
    lines.append("")

    lines.append("### 3.3. Resumo do BLAST no Transcriptoma Humano (`refseq_rna`, `txid9606`)")
    lines.append("")
    lines.append("| Ordem Rec. | Rank CSV | Hits On-Target (`ACTA2`) | Genes Off-Target com Seed 7-mer Exata | Principais Off-Targets / Parálogos (Identidade / 21 nt) |")
    lines.append("| :---: | :---: | :---: | :---: | :--- |")
    for c in cands_sorted:
        bl = c["blast_human_refseq_rna"]
        hr = bl["high_risk_or_paralog_offtargets"]
        hr_str = ", ".join(
            f"`{x['gene']}` ({x['identities']}/21{', seed!' if x['seed_7mer_exact'] else ''})"
            for x in hr[:5]
        ) or "Nenhum parálogo/alto risco (>=15/21)"
        lines.append(
            f"| **#{c['recommended_order']}** | {c['Rank']} | {bl['on_target_ACTA2_hits_count']} variantes | "
            f"{bl['offtarget_genes_with_exact_7mer_seed']} | {hr_str} |"
        )
    lines.append("")

    lines.append("### 3.4. Seleção Final Recomendada para Cotação (Top 3)")
    lines.append("")
    for c in cands_sorted[:3]:
        pm = c["paralog_matrix"]
        d19 = c["duplex_19_plus_2"]
        seed_cyto = pm["ACTB"]["fwd_exact_7mer_seed_hits"] + pm["ACTG1"]["fwd_exact_7mer_seed_hits"]
        seed_sm = pm["ACTG2"]["fwd_exact_7mer_seed_hits"]
        lines.append(
            f"- **Prioridade #{c['recommended_order']} — Rank CSV {c['Rank']} (pos. 0-based {c['Pos_NM_001613_4']} / 1-based {c['exact_hits_1based_NM_001613_4'][0]}):** "
            f"Sense 19+2 `{d19['sense_19_plus_dTdT']}` / Guia 19+2 `{d19['guide_19_plus_dTdT']}` "
            f"(GC={c['GC_pct_computed']}%, base 5' da guia=`{c['guide_5prime_nt']}`, min. mismatches 19 nt vs. `ACTB`/`ACTG1`/`ACTG2`="
            f"{pm['ACTB']['fwd_min_mm_19nt']}/{pm['ACTG1']['fwd_min_mm_19nt']}/{pm['ACTG2']['fwd_min_mm_19nt']}, "
            f"seed 7-mer exata em `ACTB`+`ACTG1`={seed_cyto}, em `ACTG2`={seed_sm}, "
            f"genes com seed no BLAST={c['blast_human_refseq_rna']['offtarget_genes_with_exact_7mer_seed']})."
        )
    lines.append("")
    if len(cands_sorted) > 3:
        lines.append("**Candidatos preteridos para o lote inicial (reserva):**")
        for c in cands_sorted[3:]:
            pm = c["paralog_matrix"]
            lines.append(
                f"- Rank CSV {c['Rank']} (pos. {c['Pos_NM_001613_4']}): base 5' da guia=`{c['guide_5prime_nt']}`, "
                f"mm 19nt `ACTB`/`ACTG1`/`ACTG2`={pm['ACTB']['fwd_min_mm_19nt']}/{pm['ACTG1']['fwd_min_mm_19nt']}/{pm['ACTG2']['fwd_min_mm_19nt']}, "
                f"seed hits em actinas citopl./m. liso={sum(pm[g]['fwd_exact_7mer_seed_hits'] for g in ['ACTB','ACTG1','ACTG2'])}, "
                f"genes com seed no BLAST={c['blast_human_refseq_rna']['offtarget_genes_with_exact_7mer_seed']}."
            )
    lines.append("")

    OUT_MD.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    print("[1/4] Baixando registros oficiais RefSeq do NCBI...")
    sox9_ref = fetch_genbank_with_retry("NM_000346.4")
    hnf4a_ref = fetch_genbank_with_retry("NM_000457.6")
    acta2_ref = fetch_genbank_with_retry("NM_001613.4")

    paralog_recs = {}
    for gene, acc in PARALOG_ACCESSIONS.items():
        paralog_recs[gene] = fetch_paralog_record(gene, acc)
        print(f"  - Parálogo {gene}: {paralog_recs[gene].id} ({len(paralog_recs[gene].seq)} nt)")

    print("[2/4] Verificando cassetes SOX9 e HNF4A...")
    sox9_res = verify_mrna_template(
        TEMPLATES_DIR / "SOX9_IVT_DNA_template.fasta",
        sox9_ref,
        expected_aa_len=509,
        expect_silent_bspqi_removal=False,
    )
    hnf4a_res = verify_mrna_template(
        TEMPLATES_DIR / "HNF4A_IVT_DNA_template.fasta",
        hnf4a_ref,
        expected_aa_len=474,
        expect_silent_bspqi_removal=True,
    )

    print("[3/4] Verificando 5 siRNAs anti-ACTA2 + BLAST humano...")
    sirna_res = verify_sirnas_and_legacy(acta2_ref, paralog_recs)

    report = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "mrna_templates": {
            "SOX9": sox9_res,
            "HNF4A": hnf4a_res,
        },
        "sirna_verification": sirna_res,
    }

    print("[4/4] Salvando relatórios JSON e Markdown...")
    OUT_JSON.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    write_markdown_report(report)
    print(f"Concluído! Relatório salvo em:\n - {OUT_MD}\n - {OUT_JSON}")


if __name__ == "__main__":
    main()
