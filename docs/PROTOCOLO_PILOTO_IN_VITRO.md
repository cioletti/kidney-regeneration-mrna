# Protótipo *In Vitro*: SOX9 + HNF4A mRNA e siRNA anti-ACTA2

**Projeto:** Regeneração Renal *In Silico* (`kidney-regeneration-mrna`)  
**DOI Oficial:** [10.5281/zenodo.24520641](https://doi.org/10.5281/zenodo.24520641)  
**Data de Consolidação:** 5 de dezembro de 2026  

---

## 1. Resumo dos Resultados *In Silico* Executados

### 1.1. Análise *scRNA-seq* do Atlas Renal Humano (`kidney_real_data.h5ad`)
- **Amostra analisada:** 11.376 células e 60.606 genes (81,6% células epiteliais renais: 9.278 células; demais compartimentos: linfócitos T/B, macrófagos, células NK, monócitos e células endoteliais).
- **Expressão dos marcadores no epitélio renal (% de células > 0 / expressão média):**
  - `HNF4A`: **51,1%** / 0,556 (enriquecido no epitélio tubular)
  - `PAX2`: **27,9%** / 0,250
  - `SOX9`: **21,7%** / 0,199
  - `HAVCR1` (KIM-1): **9,2%** / 0,075
  - `TGFB1`: **5,7%** / 0,040 (altamente concentrado em compartimentos imunes: NK 67,2%, monócitos 64,8%, macrófagos 58,1%)
  - `ACTA2` ($\alpha$-SMA): **0,8%** / 0,004 (estado basal saudável; endotélio 12,9%)
  - `WNT4`: **0,2%** / 0,001 (praticamente silenciado no rim adulto)
- **Gráficos gerados em `results/`:**
  - `results/umap_cell_types.png`
  - `results/umap_genes_alvo.png`
  - `results/dotplot__comparativo.png`
  - `results/stacked_violin__violino.png`

### 1.2. Artefatos Moleculares Preparados em `results/templates/`
- `results/templates/SOX9_IVT_DNA_template.fasta`: cassete de referência baseado em `NM_000346.4` (CDS 1.530 nt / 509 aa; GC da CDS 67,8%; cassete total 1.844 nt; 1 sítio BspQI na extremidade 3').
- `results/templates/HNF4A_IVT_DNA_template.fasta`: cassete de referência baseado em `NM_000457.6` (CDS 1.425 nt / 474 aa; GC da CDS 59,8%; cassete total 1.739 nt; 1 mutação silenciosa aplicada para remoção de sítio BspQI interno preservando 100% da proteína).
- `results/templates/ACTA2_siRNA_candidates.csv`: 5 candidatos não sobrepostos validados com correspondência exata na região codificadora de `NM_001613.4` (regras de Reynolds, GC entre 38,1% e 47,6%).

---

## 2. Status e Escopo da Prova de Conceito

- **Status:** Verificação independente das sequências concluída e registrada em [verificacao_independente_sequencias.md](../results/verificacao_independente_sequencias.md) (executada por [02_verificacao_independente_sequencias.py](../scripts/02_verificacao_independente_sequencias.py)). As 6 decisões operacionais foram fechadas na linha de base **v1.0 para cotação** (adotando as recomendações iniciais), restando apenas a aprovação da CDS otimizada de `SOX9` proposta pelo fornecedor e a varredura de sítios *BspQI*/*SapI* no plasmídeo completo (incluindo o vetor) antes da assinatura final do pedido.
- **Escopo:** Testar em células tubulares renais humanas (**HK-2**, idealmente validadas em **RPTEC**) desafiadas com TGF-$\beta$1 se a entrega combinada de `SOX9` + `HNF4A` e o silenciamento de `ACTA2` modulam marcadores de fibrose e maturação tubular. Não inclui modelo animal nesta fase.

---

## 3. Decisões Fechadas para Cotação (Linha de Base v1.0)

*Nota: As decisões finais abaixo adotam integralmente as recomendações iniciais como linha de base v1.0 para emissão da cotação ([COTACAO_FORNECEDOR_RFQ.md](./COTACAO_FORNECEDOR_RFQ.md)).*

| Decisão | Opções | Recomendação Inicial | Decisão Final (v1.0) |
| :--- | :--- | :--- | :--- |
| **Otimização de códons do SOX9** | Manter CDS nativa (GC 67,8%) ou otimizar para GC ~55–60% | Otimizar; aprovar CDS antes do pedido confirmando 509 aa | **Adotada: Otimizar para GC ~55–60%** (fornecedor envia CDS para aprovação pré-síntese; confirmar 509 aa e ausência de *BspQI*/*SapI*) |
| **Desenho do siRNA** | 19 nt + saliência 3' (`UU`/`dTdT`) ou 21 nt | 19 nt + saliência (formato padrão dos fornecedores) | **Adotada: 19 nt + saliência 3' `dTdT` (ou `UU`)** para os 3 melhores candidatos validados por BLAST (**Rank 4 / pos. 272**, **Rank 5 / pos. 452** e **Rank 2 / pos. 944**) |
| **Modificações do siRNA** | Duplex simples ou estabilizado (`2'-OMe`/`2'-F`) | Solicitar ambas as versões para os 2–3 melhores candidatos | **Adotada: Solicitar ambas as versões** (duplex simples + estabilizado `2'-OMe`/`2'-F`) dos 3 candidatos selecionados |
| **Tag nas proteínas** | Sem tag ou tag `HA`/`FLAG` em lote piloto | Lote pequeno com tag para confirmar expressão por Western/IF | **Adotada: Lote pequeno piloto com tag C-terminal (`HA` ou `FLAG` antes do códon de parada)** + lote principal sem tag |
| **Escala e pureza** | Grau pesquisa (100 µg–1 mg, coluna/sílica) ou alta pureza (HPLC) | Pesquisa inicialmente; HPLC se houver resposta de interferon | **Adotada: Grau pesquisa (100 µg–1 mg, coluna/sílica)** inicialmente + linha opcional de HPLC na cotação caso haja resposta de interferon no piloto |
| **Entrega e linhagem** | Lipofectamine MessengerMAX/RNAiMAX em HK-2 (validação RPTEC) | Conforme descrito; sem LNP nesta fase *in vitro* | **Adotada: Lipofectamine MessengerMAX (mRNA) e RNAiMAX (siRNA) em HK-2** (validação em RPTEC); RNA nu sem LNP nesta fase |

---

## 4. Checklist para Cotação e Controle de Qualidade do Fornecedor

### 4.1. Molde de DNA (Plasmídeo)
- [ ] Sequenciamento completo do plasmídeo (Sanger ou Nanopore) com relatório anexado.
- [ ] Ausência de sítios de linearização (*BspQI*/*SapI*) no vetor e nas CDS, exceto na extremidade 3'.
- [ ] Início da transcrição compatível com *capping* co-transcricional selecionado.
- [ ] CDS de `SOX9` otimizada por códons (GC ~55–60%) aprovada antes da produção.
- [ ] Estabilidade da cauda poli(A) segmentada na propagação bacteriana confirmada pelo fornecedor.
- [ ] Preparação livre de endotoxina e armazenamento do clone.

### 4.2. Transcrição *In Vitro* (IVT) e Purificação
- [ ] Incorporação de N1-metilpseudouridina e estrutura Cap1 co-transcricional.
- [ ] Método de remoção de dsRNA (HPLC de fase reversa ou cromatografia de celulose) e especificação do limite residual (ex.: ensaio J2).
- [ ] Certificado de Análise (CoA): concentração, integridade (Bioanalyzer/TapeStation), tamanho esperado, eficiência de *capping*, comprimento da poli(A), endotoxina (LAL) e razão A260/280.
- [ ] Ensaio funcional de tradução ou transfecção em linhagem padrão.
- [ ] Tampão de entrega livre de nuclease, aliquotagem e transporte a −80 °C em gelo seco.

### 4.3. Candidatos de siRNA anti-ACTA2 e Controles
- [ ] Formato do duplex confirmado (19 nt + saliência 3' ou 21 nt) e versão modificada (`2'-OMe`/`2'-F`).
- [ ] Checagem de especificidade (BLAST) e região *seed* contra todo o transcriptoma humano (além de *ACTB* e *ACTG2*), selecionando 2–3 candidatos.
- [ ] Controles incluídos: siRNA *scramble* (negativo) e controle positivo validado (ex.: anti-GAPDH).
- [ ] Escala inicial de 2–5 nmol para triagem e grau de purificação definido.
- [ ] mRNA controle (GFP ou Luciferase) produzido no mesmo cassete e processo de IVT.

---

## 5. Desenho Experimental *In Vitro* (Prova de Conceito)

- **Modelo celular:** HK-2 (túbulo proximal humano) e validação em RPTEC (primárias ou hTERT).
- **Indução de lesão:** TGF-$\beta$1 recombinante humano (~5–10 ng/mL por 48–72 h) para indução de EMT parcial e aumento de $\alpha$-SMA e colágeno.
- **Desfecho primário pré-definido:** expressão relativa de `ACTA2` ($\alpha$-SMA) e `COL1A1` por qPCR em 48 h pós-TGF-$\beta$1.
- **Reagentes e pontos de partida:** Lipofectamine MessengerMAX (mRNA, 100–500 ng/poço em placa de 24) e RNAiMAX (siRNA, 10–50 nM), ajustados em curva de dose no piloto.
- **Janela temporal:** coletas em 6 h, 24 h, 48 h e 72 h (definindo previamente protocolo protetor vs. de reversão).
- **Réplicas:** $n \ge 3$ experimentos biológicos independentes, em triplicata técnica.

### Grupos Experimentais

| # | Grupo | Finalidade |
| :-: | :--- | :--- |
| 1 | Sem tratamento | Linha de base saudável |
| 2 | TGF-$\beta$1 | Controle positivo de lesão/fibrose |
| 3 | TGF-$\beta$1 + mRNA GFP | Controle de transfecção e resposta ao mRNA |
| 4 | TGF-$\beta$1 + siRNA *scramble* | Controle negativo do siRNA |
| 5 | TGF-$\beta$1 + mRNA `SOX9` | Efeito isolado de `SOX9` |
| 6 | TGF-$\beta$1 + mRNA `HNF4A` | Efeito isolado de `HNF4A` |
| 7 | TGF-$\beta$1 + `SOX9` + `HNF4A` (1:1 massa) | Efeito do coquetel de mRNA |
| 8 | TGF-$\beta$1 + siRNA anti-`ACTA2` | Efeito isolado do *knockdown* |
| 9 | TGF-$\beta$1 + coquetel mRNA + siRNA anti-`ACTA2` | Intervenção combinada completa |
| 10 | Apenas reagente de transfecção | Controle de toxicidade do veículo |

### Leituras e Critérios de Sucesso

| Dimensão | Medidas Principais |
| :--- | :--- |
| **Expressão do transgene** | qPCR e Western blot / imunofluorescência de `SOX9` e `HNF4A` |
| **Knockdown** | qPCR e Western blot de `ACTA2` |
| **Fibrose e EMT** | $\alpha$-SMA, `COL1A1`, fibronectina, vimentina, E-caderina |
| **Lesão e função tubular** | `HAVCR1` (KIM-1) e marcadores de maturação tubular |
| **Segurança e imunogenicidade** | Viabilidade (CCK-8 ou equivalente); `IFIT1`, `ISG15` e `IFNB1` |
| **Opcional** | RNA-seq dos grupos principais comparado ao atlas renal |

**Critérios de sucesso pré-definidos:**
1. Expressão mensurável dos transgenes (`SOX9` e `HNF4A`).
2. *Knockdown* de `ACTA2` $\ge 70\%$ em nível de mRNA.
3. Redução estatisticamente significativa de marcadores fibróticos vs. TGF-$\beta$1 + controle.
4. Ausência de citotoxicidade relevante ou ativação expressiva de genes de interferon.

---

## 6. Sequência Recomendada de Execução (Piloto Primeiro)

1. **Verificação independente das sequências** (seção 7).
2. **Fechamento das 6 decisões pendentes** com o biomédico pesquisador e envio do pedido de cotação.
3. **Aprovação da CDS otimizada de `SOX9`** e início do trabalho pelo fornecedor.
4. **Conferência dos certificados de análise (CoA)** dos plasmídeos e dos RNAs recebidos.
5. **Execução do experimento piloto em HK-2:**
   - Curva de dose (mRNA e siRNA) + eficiência de transfecção via GFP;
   - Cinética do estímulo com TGF-$\beta$1 (24, 48 e 72 h);
   - Ensaios de viabilidade e interferon para escolha da dose ótima não tóxica;
   - Validação de primers de qPCR e anticorpos.
6. **Execução do experimento completo** com os 10 grupos e réplicas independentes.
7. **Análise estatística** frente aos critérios de sucesso pré-definidos.

---

## 7. Verificação Independente e Riscos Científicos

### Checklist de Verificação Pré-Pedido
- [x] Alinhar as CDS dos arquivos FASTA contra `NM_000346.4` (`SOX9`) e `NM_000457.6` (`HNF4A`) e confirmar tradução exata: **verificado (`SOX9` = 1.530 nt / 509 aa, GC 67,78%; `HNF4A` = 1.425 nt / 474 aa, GC 59,79%; 100% de identidade proteica)**.
- [x] Confirmar que a alteração silenciosa em `HNF4A` removeu o sítio *BspQI* interno sem alterar a sequência proteica: **verificado (`GCTCTTC` na posição 1077 da CDS nativa de `NM_000457.6` removido por mutação silenciosa na posição CDS 1083 `C→T`, códon 361 `TTC→TTT` = Phe; apenas 1 sítio *BspQI* na extremidade 3' do cassete)**.
- [ ] Varrer o plasmídeo completo (inserto + vetor) quanto a sítios *BspQI*/*SapI* extras *(pendente do mapa completo do vetor escolhido pelo fornecedor; os cassetes/insertos FASTA já foram verificados com apenas 1 sítio 3' e geometria de corte validada deixando fita molde `5'-TTTT...` pura)*.
- [x] Confirmar o motivo de início de transcrição no promotor T7: **verificado (`TAATACGACTCACTATA` seguido imediatamente por `AG` nas posições +1/+2 para CleanCap AG, seguido de 5' UTR + Kozak `GCCACC`)**.
- [x] Alinhar os 5 candidatos de `ACTA2_siRNA_candidates.csv` com `NM_001613.4` e realizar BLAST completo no transcriptoma humano: **verificado (`5/5` com match exato 21/21 nt na CDS de `NM_001613.4`; matriz contra parálogos de actina e `blastn` em `refseq_rna` humano executados; Top 3 selecionados: Rank 4 / pos. 272, Rank 5 / pos. 452 e Rank 2 / pos. 944; Rank 3 e Rank 1 descartados por reatividade cruzada com `ACTB`/`ACTG2`; sequência legada do notebook 04 confirmada obsoleta)**.
- [ ] Caso haja otimização de códons, repetir todas as verificações na nova CDS *(obrigatório após recebimento da CDS otimizada de `SOX9` proposta pelo fornecedor, antes da síntese)*.

### Riscos Científicos para Discussão com o Laboratório

| Risco | Impacto | Estratégia de Mitigação |
| :--- | :--- | :--- |
| **Dados basais de rim saudável** | O atlas mostra distribuição basal, não eficácia regenerativa | Validar diretamente no modelo de lesão com TGF-$\beta$1 |
| **Papel contextual do `SOX9`** | Associado ao reparo agudo, mas expressão sustentada pode relacionar-se à fibrose | Avaliar expressão transitória, curva de dose e painel fibrótico |
| **Especificidade celular de `ACTA2`** | Baixa expressão basal no epitélio (0,8%); predominante em miofibroblastos/músculo liso | Testar também em fibroblastos/pericitos renais e considerar `TGFB1` |
| **Entrega seletiva renal (*in vivo*)** | LNPs convencionais acumulam preferencialmente no fígado (onde `HNF4A` é ativo) | Fora do escopo *in vitro*; demandará estratégia de direcionamento renal futura |
| **Diferença entre espécies** | Proteínas humanas podem ser imunogênicas em modelos murinos | Avaliar ortólogos murinos ou imunogenicidade antes da fase animal |

---

## 8. Infraestrutura e Pré-Requisitos Laboratoriais

- [ ] Linhagem HK-2 autenticada e testada negativa para micoplasma (e RPTEC, se aplicável).
- [ ] Reagentes de transfecção (MessengerMAX, RNAiMAX) e TGF-$\beta$1 recombinante humano.
- [ ] Anticorpos validados (`SOX9`, `HNF4A`, $\alpha$-SMA, `COL1A1`) e primers de qPCR validados (alvos, referência e interferon).
- [ ] Acesso a equipamento de integridade de RNA (Bioanalyzer, TapeStation ou eletroforese capilar) e ambiente livre de RNase com armazenamento a −80 °C.
- [ ] Aprovações institucionais de biossegurança e definição formal dos responsáveis técnicos pela execução e análise.
