# Relatório de Verificação Independente de Sequências

**Data/Hora da Execução (UTC):** 2026-12-05T19:25:23.188543+00:00  
**Fonte de Referência:** NCBI Entrez RefSeq (`NM_000346.4`, `NM_000457.6`, `NM_001613.4` + parálogos humanos de actina) e NCBI BLAST (`blastn` em `refseq_rna`, `txid9606[ORGN]`).

## 1. Resumo Executivo (Pass/Fail)

| Artefato / Verificação | Status | Evidência Objetiva |
| :--- | :---: | :--- |
| `SOX9_IVT_DNA_template.fasta` vs. `NM_000346.4` | **PASS** | CDS 1530 nt / 509 aa (100% idêntica), GC=67.78%, 0 diffs vs RefSeq, 1 sítio BspQI (3') |
| `HNF4A_IVT_DNA_template.fasta` vs. `NM_000457.6` | **PASS** | CDS 1425 nt / 474 aa (100% idêntica), GC=59.79%, mutação silenciosa (nt 1083 (C→T, códon 361 TTC→TTT = F)), 1 sítio BspQI (3') |
| Arquitetura T7 CleanCap AG + poli(A) segmentada + corte BspQI | **PASS** | Promotor T7 + `AG` (+1/+2), Kozak `GCCACC`, β-globina 3' UTR, `A30-GCATATGACT-A70`; fita molde inferior após BspQI inicia com `5'-TTTT...` puro |
| `ACTA2_siRNA_candidates.csv` (5 candidatos) vs. `NM_001613.4` | **PASS** | 5/5 com match exato único na CDS de `ACTA2` (`NM_001613.4`); formato 19 nt + `dTdT` derivado; ranqueados por BLAST humano + parálogos |
| Sequência legada em `notebooks/04_...ipynb` (`AGACGCCAUCCUGUCAGCAAU`) | **ALERTA (OBSOLETA)** | Não encontrada em `NM_001613.4` (melhor match: 8 mismatches, max 8 nt contíguos). Usar apenas `ACTA2_siRNA_candidates.csv`. |

## 2. Verificação Detalhada dos Cassetes de mRNA (SOX9 e HNF4A)

### 2.1. `SOX9_IVT_DNA_template.fasta` (`NM_000346.4`)
- **Comprimento total do cassete:** 1844 nt
- **Promotor T7 + CleanCap AG (`TAATACGACTCACTATA` + `AG`):** Confirmado
- **5' UTR + Kozak (`GCCACC`) + 3' UTR β-globina + poli(A) segmentada (`A30-GCATATGACT-A70`) + cauda `GGAAGAGC`:** Confirmado
- **CDS:** 1530 nt (RefSeq: 1530 nt, códon de parada `TGA`), GC = **67.78%**, 0 códons de parada internos.
- **Tradução:** **509 aa** — **100% idêntica** à proteína oficial `NM_000346.4`.
- **Sítios BspQI/SapI na CDS RefSeq nativa:** `GCTCTTC`=[], `GAAGAGC`=[].
- **Sítios BspQI/SapI no cassete completo:** total = 1 (apenas extremidade 3': `GAAGAGC` em [1838]).
- **Geometria de linearização BspQI:** corte na fita superior na posição [1834] (últimos 15 nt da fita superior linearizada: `AAAAAAAAAAAAAAA`, poli(A) terminal = 67 nt); início 5' da fita molde inferior após corte = `TTTTTTTTTTTTTTTT` (garante transcrição de cauda poli(A) pura sem nucleotídeos extras).
- **Diferenças nucleotídicas vs. CDS RefSeq:** 0 (CDS 100% nativa; recomenda-se otimização de códons de ~67,8% para ~55–60% GC junto ao fornecedor).

### 2.2. `HNF4A_IVT_DNA_template.fasta` (`NM_000457.6`)
- **Comprimento total do cassete:** 1739 nt
- **Promotor T7 + CleanCap AG (`TAATACGACTCACTATA` + `AG`):** Confirmado
- **5' UTR + Kozak (`GCCACC`) + 3' UTR β-globina + poli(A) segmentada (`A30-GCATATGACT-A70`) + cauda `GGAAGAGC`:** Confirmado
- **CDS:** 1425 nt (RefSeq: 1425 nt, códon de parada `TAG`), GC = **59.79%**, 0 códons de parada internos.
- **Tradução:** **474 aa** — **100% idêntica** à proteína oficial `NM_000457.6`.
- **Sítios BspQI/SapI na CDS RefSeq nativa:** `GCTCTTC`=[1077], `GAAGAGC`=[].
- **Sítios BspQI/SapI no cassete completo:** total = 1 (apenas extremidade 3': `GAAGAGC` em [1733]).
- **Geometria de linearização BspQI:** corte na fita superior na posição [1729] (últimos 15 nt da fita superior linearizada: `AAAAAAAAAAAAAAA`, poli(A) terminal = 67 nt); início 5' da fita molde inferior após corte = `TTTTTTTTTTTTTTTT` (garante transcrição de cauda poli(A) pura sem nucleotídeos extras).
- **Diferenças nucleotídicas vs. CDS RefSeq:**
  - Posição CDS 1083: `C` → `T` (códon 361: `TTC` → `TTT`, aminoácido `F` → `F`, **silenciosa**).

## 3. Verificação dos 5 Candidatos de siRNA anti-ACTA2 (`ACTA2_siRNA_candidates.csv`)

Referência `NM_001613.4`: 1349 nt totais; CDS = posições 67–1200 (377 aa).

### 3.1. Alinhamento em `NM_001613.4`, Assimetria RISC e Formato 19 nt + `dTdT`

| Ordem Rec. | Rank CSV | Pos CSV (`NM_001613.4`) | Pos 1-based Exata (CDS?) | Reynolds | GC% | Base 5' Guia | Sense 19 nt + `dTdT` (5'→3') | Guia 19 nt + `dTdT` (5'→3') |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| **#1** | 4 | 272 (0-based) | 273–293 (Sim) | 9 | 47.62% | `C` (Desfav.) | `AGUACCCGAUAGAACAUGGdTdT` | `CCAUGUUCUAUCGGGUACUdTdT` |
| **#2** | 5 | 452 (0-based) | 453–473 (Sim) | 9 | 47.62% | `A` (OK) | `AUGUCCCAGCCAUGUAUGUdTdT` | `ACAUACAUGGCUGGGACAUdTdT` |
| **#3** | 2 | 944 (0-based) | 945–965 (Sim) | 10 | 42.86% | `A` (OK) | `ACCUCUAUGCUAACAAUGUdTdT` | `ACAUUGUUAGCAUAGAGGUdTdT` |
| **#4** | 3 | 1042 (0-based) | 1043–1063 (Sim) | 10 | 38.1% | `C` (Desfav.) | `AUGAAGAUCAAGAUCAUUGdTdT` | `CAAUGAUCUUGAUCUUCAUdTdT` |
| **#5** | 1 | 329 (0-based) | 330–350 (Sim) | 10 | 42.86% | `U` (OK) | `ACCACUCUUUCUACAAUGAdTdT` | `UCAUUGUAGAAAGAGUGGUdTdT` |

> **Nota sobre convenção de coordenadas:** A coluna `Pos_NM_001613_4` do CSV utiliza indexação **0-based** em `NM_001613.4` (equivalente a `pos_1based - 1`). Todos os 5 candidatos alinham-se com 100% de identidade (21/21 nt) dentro da CDS de `ACTA2`.

### 3.2. Matriz Determinística de Reatividade Cruzada contra Parálogos de Actina

Valores mostrados como: `mm_19nt / mm_21nt (seed_7mer)` na fita senso do mRNA parálogo (onde a fita guia atua). `seed_7mer` indica correspondência exata das posições 2–8 da fita guia (`Guide[1:8]`).

| Ordem Rec. | Rank CSV | `ACTB` (Citopl.) | `ACTG1` (Citopl.) | `ACTG2` (M. Liso) | `ACTC1` (Cardíaca) | `ACTA1` (Esquel.) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **#1** | 4 | 4mm/4mm (0 seed) | 3mm/3mm (0 seed) | 4mm/5mm (0 seed) | 4mm/4mm (0 seed) | 4mm/4mm (0 seed) |
| **#2** | 5 | 4mm/4mm (**1 seed!**) | 5mm/5mm (0 seed) | 2mm/2mm (0 seed) | 2mm/2mm (0 seed) | 4mm/4mm (0 seed) |
| **#3** | 2 | 5mm/6mm (0 seed) | 5mm/6mm (0 seed) | 3mm/3mm (**1 seed!**) | 2mm/2mm (**1 seed!**) | 3mm/3mm (0 seed) |
| **#4** | 3 | 0mm/1mm (**1 seed!**) | 1mm/1mm (0 seed) | 1mm/1mm (0 seed) | 2mm/2mm (0 seed) | 1mm/1mm (0 seed) |
| **#5** | 1 | 2mm/2mm (**1 seed!**) | 3mm/3mm (0 seed) | 1mm/1mm (**1 seed!**) | 2mm/2mm (**1 seed!**) | 3mm/3mm (0 seed) |

### 3.3. Resumo do BLAST no Transcriptoma Humano (`refseq_rna`, `txid9606`)

| Ordem Rec. | Rank CSV | Hits On-Target (`ACTA2`) | Genes Off-Target com Seed 7-mer Exata | Principais Off-Targets / Parálogos (Identidade / 21 nt) |
| :---: | :---: | :---: | :---: | :--- |
| **#1** | 4 | 8 variantes | 2 | `POTEE` (18/21), `POTEI` (18/21), `SMCO4` (18/21), `POTEJ` (18/21), `POTEF` (18/21) |
| **#2** | 5 | 11 variantes | 1 | `ACTG2` (19/21), `ACTC1` (19/21), `LGR4` (18/21, seed!), `LOC107984373` (18/21), `LOC124907769` (16/21) |
| **#3** | 2 | 11 variantes | 7 | `ACTC1` (19/21, seed!), `LPCAT4` (17/21, seed!), `RXFP2` (17/21), `PRKCA` (16/21, seed!), `ENAH` (15/21, seed!) |
| **#4** | 3 | 11 variantes | 7 | `ACTG2` (20/21), `ACTG1P20` (20/21), `ACTB` (19/21, seed!), `LOC644936` (19/21, seed!), `ACTG1` (19/21) |
| **#5** | 1 | 10 variantes | 10 | `ACTG2` (20/21, seed!), `ACTB` (19/21, seed!), `POTEG` (19/21, seed!), `POTEM` (19/21, seed!), `ACTC1` (19/21, seed!) |

### 3.4. Seleção Final Recomendada para Cotação (Top 3)

- **Prioridade #1 — Rank CSV 4 (pos. 0-based 272 / 1-based 273):** Sense 19+2 `AGUACCCGAUAGAACAUGGdTdT` / Guia 19+2 `CCAUGUUCUAUCGGGUACUdTdT` (GC=47.62%, base 5' da guia=`C`, min. mismatches 19 nt vs. `ACTB`/`ACTG1`/`ACTG2`=4/3/4, seed 7-mer exata em `ACTB`+`ACTG1`=0, em `ACTG2`=0, genes com seed no BLAST=2).
- **Prioridade #2 — Rank CSV 5 (pos. 0-based 452 / 1-based 453):** Sense 19+2 `AUGUCCCAGCCAUGUAUGUdTdT` / Guia 19+2 `ACAUACAUGGCUGGGACAUdTdT` (GC=47.62%, base 5' da guia=`A`, min. mismatches 19 nt vs. `ACTB`/`ACTG1`/`ACTG2`=4/5/2, seed 7-mer exata em `ACTB`+`ACTG1`=1, em `ACTG2`=0, genes com seed no BLAST=1).
- **Prioridade #3 — Rank CSV 2 (pos. 0-based 944 / 1-based 945):** Sense 19+2 `ACCUCUAUGCUAACAAUGUdTdT` / Guia 19+2 `ACAUUGUUAGCAUAGAGGUdTdT` (GC=42.86%, base 5' da guia=`A`, min. mismatches 19 nt vs. `ACTB`/`ACTG1`/`ACTG2`=5/5/3, seed 7-mer exata em `ACTB`+`ACTG1`=0, em `ACTG2`=1, genes com seed no BLAST=7).

**Candidatos preteridos para o lote inicial (reserva):**
- Rank CSV 3 (pos. 1042): base 5' da guia=`C`, mm 19nt `ACTB`/`ACTG1`/`ACTG2`=0/1/1, seed hits em actinas citopl./m. liso=1, genes com seed no BLAST=7.
- Rank CSV 1 (pos. 329): base 5' da guia=`U`, mm 19nt `ACTB`/`ACTG1`/`ACTG2`=2/3/1, seed hits em actinas citopl./m. liso=2, genes com seed no BLAST=10.
