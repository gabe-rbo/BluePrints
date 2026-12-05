# Sabonete do chuveiro: especificação de compra, preparo e verificação

Esta folha vale para o dosador mecânico do **torso** (configuração 1 pessoa). A memória de cálculo completa está em `memoria_dosador_espuma_limpeza.md`, sec. 8.

Rótulos: [CALC] = calculado no modelo `model/dosing.py` e `model/scenarios.py`; [FONTE] = dado de fonte citada na memória; [HIPÓTESE] = assumido, a confirmar.

## 1. O que comprar

**Sim**: sabonete líquido corporal (body wash) **transparente ou translúcido, sem brilho perolado**, à base de:
- aniônicos: lauril éter sulfato de sódio (SLES), isetionatos, sulfossuccinatos;
- anfóteros: cocamidopropil betaína (CAPB), anfoacetatos;
- não iônicos: glucosídeos.

| Requisito | Limite | Rótulo |
|---|---|---|
| pH do produto | 4,5 a 8,0 (tira de pH) | [HIPÓTESE, pela compatibilidade dos materiais molhados] |
| Fragrância | ≤ 1 % | [HIPÓTESE] |
| Partículas | nenhuma visível; máximo de 60 µm | [CALC: menor passagem da agulha = 178 µm] |

**Não**. Qualquer um destes reprova o produto:
- "2 em 1", condicionante ou hidratante com polyquaternium, guar hidroxipropiltrimônio ou behentrimônio (catiônicos). Precipitam com o sabonete e entopem a agulha [FONTE: relatório 03].
- Sabão de verdade, em barra liquefeita ou "de glicerina/potássio/castela" (sodium cocoate, potassium oleate). Tem pH 9–10 e forma crosta com a água dura [HIPÓTESE].
- Óleo de banho, "shower oil", produto bifásico.
- Esfoliante, glitter, cápsulas.
- **Perolado**: mica, glycol distearate, "pearl". Entope a lâmina de 0,10 mm [CALC].

## 2. Preparo da mistura (1 : 4)

1. Lave as mãos e use um frasco limpo de 0,5 L ou mais.
2. Meça **100 mL de sabonete + 400 mL de água fria da torneira** (proporção 1:4, φ = 0,20; é a calibração de fábrica) [CALC].
3. Misture **invertendo o frasco devagar** (sem sacudir, para não espumar). Deixe descansar 10 min.
4. **Teste rápido de viscosidade (25 °C)**: cronometre o esvaziamento de uma seringa de 60 mL sem agulha com a mistura e depois com água.
   - Se a razão entre os tempos (mistura/água) for **≤ 1,8**, está OK.
   - Se passar de 1,8, a mistura está viscosa demais e os primeiros cliques da alavanca vão subdosar [CALC: μ ≤ 1,6 mPa·s].
5. **Validade: 7 dias** (a diluição enfraquece o conservante do produto) [HIPÓTESE]. Descarte antes se turvar, mudar de cheiro ou formar película.
6. **Volume**: prepare só **0,5 L por semana por pessoa** (≈ 68 mL por banho a 1000 ppm, 2 min) [CALC].

## 3. Checklist de abastecimento

- [ ] Alavanca em **OFF** e chuveiro fechado.
- [ ] Fechar a válvula de isolamento do casco e aliviar a pressão pelo purgador do topo.
- [ ] Abrir a tampa baioneta e retirar o liner. Descartar a mistura antiga; não completar por cima.
- [ ] Liner novo ou lavado, com o **filtro de 50 µm** encaixado no bocal [CALC].
- [ ] Encher com a mistura do item 2, **com data**.
- [ ] Recolocar e fechar a tampa. Abrir a válvula do casco.
- [ ] **Purgar o ar pelo topo** até sair só água. Ar no casco faz gotejar cerca de 7 mL de sabonete depois de fechar o chuveiro [CALC].
- [ ] Abrir o chuveiro e dar 5 s de **FLUSH** (empurrar a alavanca para trás).
- [ ] Mensalmente: fazer a verificação do item 5.

## 4. Condições em que a dose é garantida (erro ≤ 6 %)

Vazão e pressão do torso vêm da **hidráulica real** (`scenarios.design()['torso']`, Anexo T18 da memória hidráulica); a faixa válida é calculada por `dosing.zone_dose_envelope`. O torso tem ramal próprio, e os **reguladores do ramal fixam a vazão** que passa pelo dosador.

<!-- b:dos_faixa -->
| Grandeza | Faixa | Rótulo |
|---|---|---|
| Vazão do torso (1p) | **3,1–12,8 L/min** (dose: erro ≤ 6 % em todos os detentes; limite superior: 2 bar nos bicos). O regulador entrega 7,0 L/min ± 15 % = 5,95–8,05 L/min: dentro da faixa? **sim** | [CALC, `zone_dose_envelope`; vazão e pressão de `scenarios.design()['torso']`] |
| Pressão nos bicos do torso | 0,12–2,00 bar na faixa acima (0,59 bar na vazão regulada; lei p ∝ Q²) | [CALC] |
| Vazão do torso (2p, outro inserto e agulha) | 4,4–20,1 L/min; regulada 11,0 L/min a 0,60 bar; dentro? **sim** | [CALC] |
| Δp do venturi no limite inferior | 2,0 kPa | [CALC] |
<!-- /b -->

| Condição | Faixa | Rótulo |
|---|---|---|
| Água do torso | 30 a 45 °C | erro adicional ≤ 1,1 % [CALC] |
| Sabonete no casco | 15 a 35 °C | erro adicional ≤ 1,7 % [CALC] |

**Fora da faixa:**
- Pressão insuficiente (regulador fora de ativação): a vazão cai e a dose cai junto.
- Acima de 2 bar **nos bicos** (não ocorre com o regulador), a dose continua certa, mas o jato vira spray fino.
- Mistura viscosa: subdose nos primeiros cliques.
- Produto proibido: entupimento, com dose zero ou errática.
- Bolsa vazia: dose zero, sem aviso.
- Se a pressão da rede cair, a alavanca volta sozinha para OFF.

## 5. Verificação (balde graduado, balança ou proveta, cronômetro)

1. **Vazão do torso**: com o **aquecedor desligado** e o registro geral fechado, retire o carretel de CIP do torso, aponte o lado potável para um balde graduado, abra o registro geral por **60 s** e meça o volume. Aceitar <!-- a:dos_band_1p -->5,95–8,05 L/min<!-- /a -->. Feche e recoloque o carretel. (A medição é direta: o regulador do torso fixa a vazão.)
2. Pese o liner com a mistura (balança de cozinha de 1 g), ou encha com volume medido na proveta.
3. Coloque a alavanca no detente, abra o chuveiro no modo micro por **120 s** e volte a OFF.
4. Pese de novo. Compare com a tabela (na vazão regulada); para outra vazão medida, **multiplique por Q/Q_ref**. Tolerância: ±6 %.

<!-- b:dos_campo -->
| Detente | θ | c esperado [ppm de produto] | q [mL/min de diluído] | consumo em 120 s [g] (Q_ref) |
|---|---|---|---|---|
| 1 | 13° | 194 | 6,8 | 13,6 |
| 2 | 18° | 388 | 13,6 | 27,3 |
| 3 | 23° | 581 | 20,4 | 40,9 |
| 4 | 28° | 774 | 27,2 | 54,6 |
| 5 | 33° | 967 | 34,0 | 68,2 |
| 6 | 38° | 1159 | 40,8 | 81,9 |
| 7 | 43° | 1351 | 47,6 | 95,5 |
| 8 | 48° | 1542 | 54,4 | 109,2 |
| 9 | 53° | 1733 | 61,2 | 122,8 |
| 10 | 58° | 1924 | 68,0 | 136,5 |
| máx. | 60° | 2000 | 70,7 | 141,9 |
<!-- /b -->

[CALC; mesma tabela da memória, sec. 8.5.]

**Como ler o resultado:**
- Só o clique 1 abaixo da tabela: mistura viscosa demais; refaça a diluição.
- Todos os cliques com o mesmo desvio: a proporção não é 1:4, ou a vazão está fora da faixa.
- Consumo zero: filtro ou agulha entupidos. Use FLUSH; se não resolver, desmonte.
