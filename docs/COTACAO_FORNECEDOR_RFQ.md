# Pacote de Solicitação de Cotação (RFQ) — Síntese Gênica, IVT de mRNA e siRNAs

**Projeto:** Regeneração Renal *In Silico* / Prova de Conceito *In Vitro* (`kidney-regeneration-mrna`)  
**Linha de Base:** v1.0 (Decisões fechadas e sequências verificadas em [verificacao_independente_sequencias.md](../results/verificacao_independente_sequencias.md))  
**Data:** 5 de dezembro de 2026

---

## 1. E-mail de Solicitação de Cotação (Português)

> **Assunto:** Solicitação de Cotação (RFQ) — Síntese de Plasmídeos, IVT de mRNA (SOX9, HNF4A, eGFP) e siRNAs anti-ACTA2 (Grau Pesquisa)
>
> Prezados(as),
>
> Gostaria de solicitar uma cotação técnico-comercial para produção em grau pesquisa dos seguintes reagentes de RNA para ensaios *in vitro* em cultura de células humanas (HK-2 / RPTEC):
>
> **1. Lote A — Moldes de DNA (plasmídeos) e Transcrição *In Vitro* (mRNA modificado):**
> - **mRNA 1 (`SOX9`, base `NM_000346.4`, 509 aa):** solicitamos otimização de códons da CDS nativa (atualmente 67,8% GC) para faixa de **~55–60% GC**, preservando 100% da sequência proteica e garantindo ausência de sítios *BspQI*/*SapI* internos. **A CDS otimizada deve ser enviada para nossa aprovação antes da síntese.**
> - **mRNA 2 (`HNF4A`, base `NM_000457.6`, 474 aa):** sequência do cassete pronta em FASTA (`HNF4A_IVT_DNA_template.fasta`, GC 59,79%, já com mutação silenciosa removendo o sítio *BspQI* interno).
> - **mRNA Controle (`eGFP`):** montado no **mesmo cassete** (promotor T7 com início `AG` para CleanCap AG, mesma 5' UTR com Kozak, 3' UTR de β-globina humana, poli(A) segmentada `A30-GCATATGACT-A70` e sítio *BspQI* na extremidade 3') e produzido no mesmo processo de IVT.
> - **Lote piloto com tag (opcional em linha separada):** lote pequeno de `SOX9` e `HNF4A` contendo tag C-terminal (`HA` ou `FLAG` imediatamente antes do códon de parada) para confirmação por Western blot / imunofluorescência.
> - **Especificações de IVT:** 100% N1-metilpseudouridina, Cap1 co-transcricional (**CleanCap AG**), escala de **100 µg a 1 mg** (grau pesquisa, purificação por coluna/sílica). Solicitamos também **linha opcional para remoção de dsRNA por HPLC de fase reversa ou cromatografia de celulose**, informando o método e o limite de detecção (ensaio J2).
>
> **2. Lote B — siRNAs anti-`ACTA2` e Controles:**
> - **3 candidatos validados** (sequências especificadas no Anexo Técnico abaixo), formato **19 nt de pareamento + saliência 3' `dTdT`** (alternativamente `UU`, favor confirmar padrão do fabricante), escala **2–5 nmol** para triagem, purificação dessalinizada (+ opcional HPLC).
> - Solicitamos cotação em **duas versões** para cada um dos 3 candidatos: **(i) duplex simples não modificado** e **(ii) duplex estabilizado (`2'-OMe`/`2'-F`)**.
> - **Controles:** 1 siRNA *scramble* (controle negativo) e 1 siRNA controle positivo validado (ex.: anti-`GAPDH`), na mesma escala.
>
> Por gentileza, incluir na proposta:
> 1. Confirmação por escrito dos itens de controle de qualidade (sequenciamento completo do plasmídeo, ausência de sítios *BspQI*/*SapI* extras no vetor, estabilidade da poli(A) segmentada e cepa de *E. coli*, e CoA completo do mRNA com integridade por Bioanalyzer/TapeStation, capping, comprimento de poli(A), endotoxina LAL, A260/280 e dsRNA).
> 2. Tampão de entrega (água livre de nuclease ou citrato de sódio 1 mM, pH 6,4), condições de aliquotagem e envio em gelo seco (−80 °C).
> 3. Prazo estimado de entrega (etapa de síntese gênica + IVT) e validade da proposta.
>
> Segue em anexo a Especificação Técnica Detalhada com os arquivos FASTA dos cassetes e a tabela de sequências dos siRNAs.
>
> Atenciosamente,  
> Rodrigo Cioletti Vale

---

## 2. Request for Quotation (RFQ) Email (English)

> **Subject:** RFQ — Custom IVT mRNA Synthesis (SOX9, HNF4A, eGFP) & Anti-ACTA2 siRNA Duplexes (Research Grade)
>
> Dear Sales / Technical Support Team,
>
> We would like to request a formal quotation and lead-time estimate for research-grade synthesis of custom IVT mRNAs and siRNA duplexes for *in vitro* studies in human renal tubular cells (HK-2 / RPTEC).
>
> **1. Lot A — DNA Templates (Plasmids) & Modified IVT mRNAs:**
> - **mRNA 1 (`SOX9`, ref. `NM_000346.4`, 509 aa):** Please provide a codon-optimized CDS proposal (reducing GC content from native 67.8% to **~55–60%**, encoding the exact 509-aa protein and free of internal *BspQI*/*SapI* sites) **for our approval prior to gene synthesis**.
> - **mRNA 2 (`HNF4A`, ref. `NM_000457.6`, 474 aa):** Ready-to-synthesize cassette sequence provided (`HNF4A_IVT_DNA_template.fasta`, 59.79% GC, internal *BspQI* site already removed via silent mutation).
> - **Control mRNA (`eGFP`):** Built in the **exact same vector/cassette architecture** (T7 promoter with `+1/+2 AG` CleanCap AG start, identical 5' UTR/Kozak, human β-globin 3' UTR, segmented `A30-GCATATGACT-A70` poly(A) tail, and 3' *BspQI* linearization site) and manufactured via the same IVT workflow.
> - **Optional C-terminal Tagged Pilot Batch (separate line item):** Small-scale aliquot of `SOX9` and `HNF4A` mRNA with a C-terminal `HA` or `FLAG` tag immediately upstream of the stop codon for Western blot / IF confirmation.
> - **IVT & Purification Specs:** 100% N1-methylpseudouridine substitution, co-transcriptional Cap1 (**CleanCap AG**), scale **100 µg – 1 mg** (research grade, silica/column purification). Please also quote an **optional line item for dsRNA removal (RP-HPLC or cellulose chromatography)** and specify your residual dsRNA threshold (e.g., J2 dot-blot/ELISA).
>
> **2. Lot B — Anti-`ACTA2` siRNAs & Controls:**
> - **3 validated candidates** (sequences detailed in the Technical Annex below), formatted as **19-nt duplex + 3' `dTdT` overhangs** (or `UU` overhangs; please confirm your standard format), **2–5 nmol** screening scale, desalted (+ optional HPLC purification).
> - Please quote **both versions** for each of the 3 candidates: **(i) unmodified duplex** and **(ii) chemically stabilized (`2'-OMe`/`2'-F`) duplex**.
> - **Controls:** 1 negative scramble siRNA and 1 validated positive control siRNA (e.g., anti-`GAPDH`) at matching scale.
>
> **Quality Control & Logistics Requirements:**
> - Written confirmation of whole-plasmid sequencing (Sanger or Nanopore report), absence of extra *BspQI*/*SapI* sites across the entire plasmid (backbone + insert), segmented poly(A) stability and recommended *E. coli* host strain, and endotoxin-free plasmid prep/clone storage.
> - Certificate of Analysis (CoA) for IVT mRNA including concentration, integrity (Bioanalyzer/TapeStation/capillary electrophoresis), expected length, capping efficiency, poly(A) tail length, LAL endotoxin, A260/280, residual dsRNA (J2 assay), and functional translation/transfection check.
> - Delivery buffer (nuclease-free water or 1 mM sodium citrate, pH 6.4), aliquoting options, and dry-ice shipping (−80 °C), along with estimated turnaround time and quote validity.
>
> Please find the detailed sequence specifications attached.
>
> Best regards,  
> Rodrigo Cioletti Vale

---

## 3. Especificação Técnica Detalhada (Anexo da Cotação)

### 3.1. Lote A — Cassetes de DNA e mRNAs IVT

#### Arquitetura Padrão do Cassete (obrigatória para `SOX9`, `HNF4A` e controle `eGFP`)
| Elemento (5' → 3') | Sequência / Especificação | Observação |
| :--- | :--- | :--- |
| **Promotor T7 + Início CleanCap AG** | `TAATACGACTCACTATA` + `AG` (`+1/+2`) | Confirmado em ambos os templates FASTA |
| **5' UTR + Kozak** | `GAAATAAGAGAGAAAAGAAGAGTAAGAAGAAATATAAGAGCCACC` | 45 nt imediatamente antes do `ATG` |
| **CDS** | `SOX9` (509 aa), `HNF4A` (474 aa) ou `eGFP` | Sem sítios *BspQI*/*SapI* internos |
| **3' UTR (β-globina humana)** | `GCTCGCTTTCTTGCTGTCCAATTTCTATTAAAGGTTCCTTTGTTCCCTAAGTCCAACTACTAAACTGGGGGATATTATGAAGGGCCTTGAGCATCTGGATTCTGCCTAATAAAAAACATTTATTTTCATTGC` | 132 nt |
| **Cauda Poli(A) Segmentada** | `(A)30` + `GCATATGACT` (linker 10 nt) + `(A)70` | 110 nt totais |
| **Sítio de Linearização 3'** | `GGAAGAGC` (espaçador `G` + `GAAGAGC`, reverso de `GCTCTTC`) | Corte BspQI deixa fita molde iniciando em `5'-TTTT...` puro (sem bases extras pós-poli(A)) |

#### Itens de mRNA a Cotar
1. **`SOX9` mRNA (Sem Tag — Principal):**
   - Base: `NM_000346.4` (509 aa; arquivo de referência [SOX9_IVT_DNA_template.fasta](../results/templates/SOX9_IVT_DNA_template.fasta), 1.844 nt totais, CDS nativa 1.530 nt com GC 67,78%).
   - **Ação solicitada ao fornecedor:** propor CDS otimizada por códons para **GC ~55–60%**, mantendo 100% de identidade nos 509 aa e 0 sítios *BspQI*/*SapI*, para aprovação prévia antes da síntese gênica.
   - Escala: cotar **100 µg** e **500 µg / 1 mg** (grau pesquisa, coluna/sílica) + linha opcional para **purificação adicional por HPLC / celulose**.
2. **`HNF4A` mRNA (Sem Tag — Principal):**
   - Base: `NM_000457.6` (474 aa; arquivo verificado [HNF4A_IVT_DNA_template.fasta](../results/templates/HNF4A_IVT_DNA_template.fasta), 1.739 nt totais, CDS 1.425 nt, GC 59,79%).
   - **Nota técnica:** sítio *BspQI* interno presente na posição 1077 da CDS nativa de `NM_000457.6` já foi removido por mutação silenciosa na posição CDS 1083 (`C→T`, códon 361 `TTC→TTT` = Phe).
   - Escala: cotar **100 µg** e **500 µg / 1 mg** (grau pesquisa, coluna/sílica) + linha opcional para **HPLC / celulose**.
3. **`eGFP` mRNA (Controle de Transfecção):**
   - Mesmo cassete (T7 CleanCap AG, 5' UTR/Kozak, 3' UTR β-globina, `A30-GCATATGACT-A70`, *BspQI* 3') e mesmo processo de IVT (100% N1-metilpseudouridina, Cap1).
   - Escala: **100 µg** (e opcional **500 µg**).
4. **Lote Piloto com Tag C-Terminal (`SOX9-HA/FLAG` e `HNF4A-HA/FLAG` — Opcional em Linha Separada):**
   - Mesmas CDS (`SOX9` otimizada aprovada e `HNF4A`), acrescidas de tag C-terminal (`HA`: `TACCCATACGATGTTCCAGATTACGCT` ou `3xFLAG`/`FLAG`: `GATTACAAGGATGACGACGATAAG`, com linker curto ex. `GGGS` antes do códon de parada).
   - Escala: menor lote padrão disponível (ex.: **50–100 µg** cada).

---

### 3.2. Lote B — siRNAs anti-`ACTA2` e Controles (Top 3 Validados)

Os 3 candidatos abaixo foram selecionados após verificação independente contra `NM_001613.4`, matriz contra os 5 parálogos humanos de actina (`ACTB`, `ACTG1`, `ACTG2`, `ACTC1`, `ACTA1`) e `blastn` no transcriptoma humano (`refseq_rna`, `txid9606`). Os candidatos Rank CSV 1 e Rank CSV 3 foram excluídos por alta proximidade / match de seed com `ACTB` e `ACTG2`.

**Formato a cotar:** **19 nt de pareamento + saliência 3' `dTdT`** *(equivalente a `UU` caso o fabricante padronize ribonucleotídeos na saliência)*, em **duas versões** por candidato:
- **Versão 1:** Duplex simples (RNA padrão)
- **Versão 2:** Duplex quimicamente modificado (`2'-OMe`/`2'-F` padrão do fornecedor para estabilidade/redução de off-target)
- **Escala:** **2–5 nmol** cada (dessalinizado; cotar HPLC opcional).

| ID na Cotação | Origem (`ACTA2_siRNA_candidates.csv`) | Posição em `NM_001613.4` | GC% | Fita Sense (5'→3', 19 nt + `dTdT`) | Fita Guia / Antisense (5'→3', 19 nt + `dTdT`) | Justificativa de Seleção |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| **`siACTA2-1`** *(Prioridade #1)* | Rank 4 | 272 (0-based) / 273–293 (1-based) | 47,62% | `AGUACCCGAUAGAACAUGGdTdT` | `CCAUGUUCUAUCGGGUACUdTdT` | **0 hits de seed** em todos os 5 parálogos de actina; ≥3–4 mismatches contra `ACTB`/`ACTG1`/`ACTG2`; apenas 2 genes com seed no BLAST humano. |
| **`siACTA2-2`** *(Prioridade #2)* | Rank 5 | 452 (0-based) / 453–473 (1-based) | 47,62% | `AUGUCCCAGCCAUGUAUGUdTdT` | `ACAUACAUGGCUGGGACAUdTdT` | Base 5' `A` favorável ao RISC; 4–5 mismatches contra `ACTB`/`ACTG1`; apenas 1 gene com seed exata no BLAST humano. |
| **`siACTA2-3`** *(Prioridade #3)* | Rank 2 | 944 (0-based) / 945–965 (1-based) | 42,86% | `ACCUCUAUGCUAACAAUGUdTdT` | `ACAUUGUUAGCAUAGAGGUdTdT` | Base 5' `A` favorável ao RISC; Reynolds 10; 5–6 mismatches e 0 hits de seed contra `ACTB`/`ACTG1`. |
| **`siCTRL-Neg`** | Controle Negativo | N/A | — | *Scramble* não-alvo humano validado do fornecedor | *Scramble* não-alvo humano validado do fornecedor | Controle de linha de base do siRNA (duplex simples + versão modificada correspondente). |
| **`siCTRL-Pos`** | Controle Positivo | N/A | — | Anti-`GAPDH` humano validado do fornecedor | Anti-`GAPDH` humano validado do fornecedor | Controle de eficiência de transfecção com RNAiMAX em HK-2/RPTEC. |

---

### 3.3. Checklist de Conformidade e Aceite (Para Resposta do Fornecedor)

#### Molde de DNA (Plasmídeo)
- [ ] Sequenciamento completo do plasmídeo (Sanger ou Nanopore de plasmídeo inteiro) com relatório enviado antes/junto da entrega.
- [ ] Confirmação de ausência de sítios *BspQI*/*SapI* em todo o plasmídeo (vetor + inserto), exceto o sítio de linearização na extremidade 3'.
- [ ] Confirmação do início de transcrição T7 compatível com CleanCap AG (`AG` nas posições `+1/+2`).
- [ ] Envio da CDS de `SOX9` otimizada por códons (GC ~55–60%, 509 aa) para aprovação antes da síntese gênica.
- [ ] Confirmação da estabilidade da cauda poli(A) segmentada (`A30-GCATATGACT-A70`) na propagação em *E. coli* e indicação da cepa utilizada.
- [ ] Preparação de plasmídeo livre de endotoxina e armazenamento do clone.

#### IVT, Purificação e Controle de Qualidade (CoA)
- [ ] Substituição de 100% da uridina por N1-metilpseudouridina e Cap1 co-transcricional (CleanCap AG).
- [ ] Especificação do método de remoção de dsRNA (RP-HPLC ou cromatografia de celulose) e limite de aceitação residual (ensaio com anticorpo J2).
- [ ] Certificado de Análise (CoA) contemplando: concentração, integridade (Bioanalyzer, TapeStation ou eletroforese capilar), tamanho esperado, eficiência de *capping*, comprimento da poli(A), endotoxina (LAL) e razão A260/280.
- [ ] Ensaio funcional de tradução *in vitro* ou transfecção em linhagem padrão.
- [ ] Entrega em água livre de nuclease ou citrato 1 mM (pH 6,4), aliquotagem especificada e envio em gelo seco a −80 °C.
