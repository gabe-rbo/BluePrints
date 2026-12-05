# 03 - Dosagem de sabonete/aditivos e limpeza automática (CIP) do chuveiro multi-jatos

Escopo: chuveiro residencial, 12-30 bicos, 12-30 L/min, aquecedor de passagem a gás, Belo Horizonte (COPASA).

Legenda de confiança usada no texto:
- [FONTE] = número/afirmação lido numa página buscada nesta sessão (URL ao lado).
- [CALC] = cálculo próprio (premissas explícitas; validar em bancada).
- [GERAL] = conhecimento geral de engenharia NÃO verificado em fonte nesta sessão; conferir antes de construir.
- [NÃO ACHADO] = procurei e não consegui o dado.

Limitações desta pesquisa: a busca devolve só títulos/URLs; li o conteúdo via WebFetch (resumo por modelo pequeno). Uma tentativa de ler o folheto Mazzei (irrigation-mart.com) falhou com erro da ferramenta; PubMed devolveu reCAPTCHA. Dureza da água de BH NÃO foi encontrada (ver seção 5.1).

---

## 1. Métodos de injeção

### 1.1 Venturi (injetor de sucção)

Princípio [FONTE]: a água pressurizada acelera na garganta, a pressão cai e o vácuo succiona o aditivo; a água sai com menos energia do que entrou. Precisa de diferença de pressão entrada-saída; se não houver, recomenda-se linha de bypass com válvula redutora ou bomba de reforço. https://dripdepot.freshdesk.com/support/solutions/articles/11000130649-selecting-a-mazzei-venturi-injector

Dado de fabricante (Mazzei) [FONTE]:
- A sucção começa com diferencial de pressão de 25-30% na maioria dos modelos; a saída deve estar "inundada ou com alguma restrição" para sucção consistente; injetores <= 1,5" trazem check valve na porta de sucção; recomenda-se dispositivo antirrefluxo na linha principal. https://www.oxidationtech.com/downloads/Mazzei/Injector-Installation.pdf
- Tabela de desempenho (modelos 287/384/484, rosca 1/2"; fluxo motriz e pressão de saída com sucção zero) https://www.oxidationtech.com/downloads/Mazzei/Injector-Performance-Table.pdf :

| Entrada (psig) | Modelo | Fluxo motriz | Saída p/ sucção zero |
|---|---|---|---|
| 5 (0,34 bar) | 484 | 1,1 GPM (4,2 L/min) | 4,4 psig (88%) |
| 20 (1,4 bar) | 384 | 1,3 GPM (4,9 L/min) | 16,5 psig (83%) |
| 20 (1,4 bar) | 484 | 2,3 GPM (8,7 L/min) | 17,0 psig (85%) |
| 50 (3,4 bar) | 484 | 3,6 GPM (13,6 L/min) | 41,0 psig (82%) |
| 100 (6,9 bar) | 484 | 5,1 GPM (19,3 L/min) | 82,9 psig (83%) |

(O resumo do fetch avisa que o alinhamento de colunas da tabela é incerto; conferir no PDF original.) Conclusão [CALC]: o maior modelo pequeno da tabela passa 4-19 L/min; para 12-30 L/min seria preciso modelo maior ou injetor em bypass. O número "perda de carga típica 20-35%" do enunciado é consistente com "sucção só abaixo de ~75-80% da pressão de entrada", mas NÃO achei uma fonte que declare literalmente "20-35%".

#### Equações (modelo ideal de ejetor de jato líquido) [CALC, derivado por balanço de energia e de quantidade de movimento]

Definições: p_m = pressão de entrada (motriz), p_s = pressão no ponto de sucção (atm ou menor), p_d = pressão de saída; a = A_bocal / A_garganta; M = Q_s/Q_m (razão de sucção); eta_d = eficiência do difusor (~0,85).

- Bocal: v_j = sqrt(2 (p_m - p_s)/rho);  Q_m = A_n v_j
- Garganta (quantidade de movimento, sem atrito): p_t - p_s = rho v_j^2 [ a - a^2 (1+M)^2 ]
- Difusor: p_d - p_t = eta_d * 0,5 rho v_t^2, com v_t = a v_j (1+M)
- Razão adimensional de carga: **H = (p_d - p_s)/(p_m - p_s) = 2a - (2 - eta_d) a^2 (1+M)^2**
- Logo **M = sqrt( (2a - H) / ((2 - eta_d) a^2) ) - 1**; suction cessa (M=0) em H0 = 2a - (2 - eta_d) a^2.
- Criterio de sucção livre (garganta): p_garganta < p_atm - rho g h_suc - perdas na linha de sucção. Limite físico de cavitação: p_garganta >= p_vapor (~0,04 bar abs a 30 C).
- Em regime laminar na linha de sucção (sabonete viscoso): Q_s = pi d^4 Dp / (128 mu L)  (Hagen-Poiseuille) -> dose cai com 1/mu.

Calibração com Mazzei: H0 ~ 0,83-0,88 => a ~ 0,7-0,75. Com a = 0,74 e eta_d = 0,85: H = 0,75 (25% de perda) -> M ~ 0,08; H = 0,65 (35%) -> M ~ 0,15; H = 0,5 -> M ~ 0,25. (Ilustrativo; o jato real tem atrito de mistura.)

Implicação central para chuveiro: dosagem desejada é M ~ 0,0002-0,0005 (3-8 mL/min de produto em 15 L/min). Um venturi "de prateleira" daria M ~ 0,1 (litros/min de sucção) - ordens de grandeza acima. Ou seja: o venturi só serve com válvula/capilar de medição na linha de sucção, e então a dose passa a depender de pressão de água, temperatura (viscosidade) e entupimento do capilar.

Exemplo laminar [CALC]: capilar d = 2 mm, L = 0,2 m, mu = 1 Pa.s (1000 mPa.s), Dp = 0,5 bar -> Q = 9,8e-8 m3/s = 5,9 mL/min (Re ~ 0,06, laminar). Útil, mas muda ~ 2x entre banheiro frio e quente e com lote de sabonete.

Prós/contras venturi para 10-30 L/min:
- + sem peças móveis, sem eletricidade, barato, "chopeira" mecânica possível (válvula de agulha).
- - perde 20-35% da pressão: com caixa d'água (0,3-1 bar no ponto) inviável; mesmo a 1 bar sobram ~0,65-0,8 bar para aquecedor + 12-30 bicos, e o aquecedor a gás tem vazão/pressão mínima de acionamento (valor por modelo: [NÃO ACHADO], consultar manual do aquecedor).
- - dose varia com vazão, pressão e viscosidade; precisa de calibração; sensível a entupimento.
- - com 1 bar de gravidade a sucção é frágil; flutuações de pressão (outro chuveiro/torneira aberta) mudam a dose.

### 1.2 Bomba dosadora peristáltica (recomendada)

- Deslocamento positivo: vazão ~ rpm x volume por volta; independe (quase) de viscosidade, de pressão (até o limite da bomba) e de vazão da água. Fluxo de 0,1-100 mL/min com micro-bombas 12 V DC [GERAL]. Dose de 3-8 mL/min exige apenas bomba pequena.
- Tubo: Norprene/Pharmed BPT/silicone; vida de milhares de horas [GERAL]; uso estimado: 6 min/dia = ~36 h/ano [CALC] -> troca de tubo a cada 2-3 anos.
- Pressão que a bomba enfrenta: só a do coletor dos bicos enquanto há vazão (fora disso, coletor aberto à atmosfera) [CALC/raciocínio]. Com 12-30 bicos fica tipicamente 0,3-2 bar; bombas pequenas aguentam 1-2 bar. Se a injeção for a montante de restrição maior, escolher bomba >= 4 bar ou usar diafragma.
- Oclusiva quando parada: ajuda contra sifonamento/refluxo (ver 3.2).
- Controle fino: leitura de vazão (turbina Hall tipo YF-S201, ~1-30 L/min [GERAL]) + PWM proporcional à vazão => ppm constante independente de pressão. A alavanca "chopeira" vira potenciômetro/sensor Hall (0-100% do ppm-alvo), com retorno por mola (dose só enquanto puxada).

### 1.3 Bomba solenoide (diafragma/pistão dosador)

- Dosa por pulsos (ex.: 0,05-1 mL/pulso); suporta contrapressão maior (3-10 bar) [GERAL]. Pulsação e ruído (tac-tac) incomodam no banheiro; precisa de amortecedor ou alta frequência. Válvulas de esfera/disco internas entopem/colam com sabonete seco. Boa alternativa se pressão do coletor > 2 bar.

### 1.4 Dosador hidráulico proporcional (tipo Dosatron)

- Acionado pela própria água (pistão), injeta proporcional ao volume que passa (faixa típica 0,2-2%, ajustável) [GERAL]. Requer pressão mínima (~0,3-0,5 bar) e provoca perda de carga ~0,3-1 bar [GERAL; página de especificações não foi lida: o PDF redirecionou para shop.dosatron.com]. Vantagem: sem eletricidade, proporcional de verdade, dose independente da pressão; desvantagem: tamanho, custo, taxa mínima de 0,2% é ALTA para chuveiro (0,2% de 15 L/min = 30 mL/min; sabonete alvo é ~0,02-0,05%) => precisaria de pré-diluição forte do sabonete (ver 2.2). Fontes para conferir: https://hydrobuilder.com/dosatron-water-powered-doser-d25-series.html , https://dilutionsolutions.com/wp-content/uploads/D25_Omanual.pdf , https://pdf.directindustry.com/pdf/dosatron/d25/7613-425217.html

### 1.5 Opção extra: bolsa pressurizada hidraulicamente ("keg" de sabonete)

Conceito [CALC/ideia]: reservatório rígido com bolsa (bag-in-bottle); a água fria a montante do aquecedor pressuriza o exterior da bolsa; o sabonete sai por válvula de agulha/alavanca para a linha a jusante do aquecedor. O diferencial motor = perda de carga do aquecedor + restrição extra (se existir). Sem eletricidade e com aparência de "chopeira" real, mas dose varia com viscosidade e pressão; só funciona com diferencial >= ~0,3 bar. Considerar como plano B mecânico.

### 1.6 Comparação resumida

| Critério | Venturi | Peristáltica | Solenoide | Hidráulico prop. | Keg hidráulico |
|---|---|---|---|---|---|
| Perda de pressão | 20-35% | ~0 | ~0 | 0,3-1 bar (GERAL) | 0,3 bar do dif. |
| Funciona a ~0,5-1 bar | ruim | sim | sim | limite | limite |
| Dose independe de vazão/pressão | não | sim (com sensor) | sim (com sensor) | sim | não |
| Viscosidade alta | ruim | bom | médio | médio | ruim |
| Eletricidade | não | 12 V | 12 V/24 V | não | não |
| Ruído | baixo | baixo-médio | alto | baixo | baixo |

---

## 2. Concentração e viscosidade

### 2.1 Concentração-alvo na água

Não achei fonte que diga "ppm de sabonete na água do chuveiro". Raciocínio [CALC]:
- Dose de uso por banho: ~5 mL de body wash por banho (valor típico; a fonte consultada, wellandgood/theskimm, redirecionou e não foi lida) [GERAL].
- Ativo tensoativo no body wash: ~8-15% [GERAL].
- Banho de 8 min a 15 L/min = 120 L. 5 mL em 120 L = ~42 mg/L de produto (~5 mg/L de ativo) se diluído em TODO o banho: lavagem fraca; na prática a ação limpante vem da espuma concentrada na pele.
- Fase de "ensaboar" dosada: alvo 200-600 ppm de produto (0,02-0,06%, ~25-70 mg/L de ativo). A 15 L/min = 3-9 mL/min; 2-3 min => 6-27 mL por banho (consumo maior que a mão, mas só um pouco; ajustar).
- Faixa de ajuste sugerida para a alavanca: 0-10 mL/min a 15 L/min (0-670 ppm), com resolução ~0,2 mL/min.
- Espuma excessiva: jatos aerados + sulfatos formam muita espuma acima de ~300-500 ppm de ativo [GERAL]; escolher sabonete de baixa espuma (sem SLES) ou limitar dose.
- Irritação: SLS é o tensoativo mais irritante em teste in vivo (ratos, 0,25 M ~ 5-10% p/p, 2x/dia por 3 dias); SLES (lauril éter sulfato) bem mais suave; isetionato de sódio e alquil-etoxilados ainda mais https://library.scconline.org/v026n01/43 [FONTE, mas a dose do estudo (5-10%) é ~100x maior do que a da água de lavagem]. Temperatura mais alta da água agrava irritação por tensoativo (título "Effects of water temperature on surfactant-induced skin irritation", https://pubmed.ncbi.nlm.nih.gov/7758326/, conteúdo não lido: reCAPTCHA). Em 25-70 mg/L de ativo, a margem de segurança de pele é ampla [CALC/GERAL].
- Olhos: o jato multi-bico molha o rosto; sabonete em 0,02-0,06% ainda arde nos olhos. Recomendação: dosar apenas com a alavanca puxada, e pré-enxágue do rosto antes; preferir formulação "sem lágrimas" (anfotérico tipo cocamidopropil betaína + glicosídeos) [GERAL].

### 2.2 Viscosidade e pré-diluição

- Viscosidade típica de sabonete líquido/body wash: ~1.000-10.000 mPa.s; sabonete líquido de mão 200-3.000 mPa.s [GERAL; as patentes encontradas (ex. https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/4312771 , https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/4668422) não foram lidas; conferir]. Água = 1 mPa.s (a 20 C).
- Efeito na dosagem: bomba peristáltica tolera até alguns milhares de mPa.s, mas a ASPIRAÇÃO da bomba (tubo de entrada) fica lenta acima de ~1.000-2.000 mPa.s; venturi/capilar dependem de 1/mu (ver 1.1).
- Pré-diluição: diluir 1 parte de sabonete para 3-5 de água reduz fortemente a viscosidade (curva de sal: abaixo do pico a viscosidade desce rápido) [GERAL] e facilita a dosagem e a mistura. Preço: o reservatório vira água com sabonete, que cresce micróbios (Pseudomonas, Burkholderia) sem conservante => usar sabonete já conservado, não diluir além de 1:3 sem conservante adicional, lotes pequenos (500 mL, trocar/lavar a cada 7-14 dias), ou usar concentrado "puro" com bomba capaz.
- Temperatura: viscosidade varia ~2x entre 15 e 30 C [GERAL]; peristáltica compensa; venturi/capilar não.

### 2.3 Riscos

- Entupimento de bicos: sabonete seco (resíduo/filme de Ca-sabão em água dura) e fragmentos de óleos/aditivos; bicos de silicone/elastômero (anti-calcário) são mais tolerantes; ver CIP (5).
- Biofilme: temperatura do banho (~38-42 C) fica dentro da faixa de crescimento de Legionella (25-45 C; crescimento possível até 20 C) segundo CDC https://www.cdc.gov/control-legionella/php/toolkit/potable-water-systems-module.html [FONTE]; matéria orgânica do sabonete é nutriente => riscos de biofilme dentro do coletor. Mitigação: injetar o mais perto possível dos bicos (menos volume morto molhado de sabonete), desligar o sabonete >= 30 s antes do fim, drenar o coletor (declive), e CIP periódico.
- Aerossóis: 12-30 jatos geram muito aerossol; para Legionella a inalação é a via de risco [GERAL]. CDC lista limpeza regular de chuveiros/mangueiras/misturadores e manutenção; o mesmo documento diz que choque térmico "não é recomendado" (recoloniza), e que desinfecção química deve seguir procedimento técnico específico [FONTE].
- Olhos/pele: ver 2.1; alergênicos (fragrâncias); aditivos fora de especificação cosmética não devem entrar.

---

## 3. Onde injetar e refluxo

### 3.1 Antes ou depois do aquecedor?

Recomendação: **DEPOIS do aquecedor, na linha de água já misturada (morna), logo a montante do coletor de bicos**, por um único ponto de injeção seguido de misturador estático.

Motivos:
- Trocador de calor (serpentina de cobre fina) com surfactante: espuma, filme tensoativo em superfícies quentes (sobre-aquecimento de parede -> carbonização/queima do sabonete), risco de incrustação mista (sabão de Ca + CaCO3) e de interferir em sensor de vazão/chama. Fabricantes não recomendam passar aditivos pelo aquecedor [GERAL; não encontrei manual específico]. Compatibilidade química básica do cobre com tensoativos suaves é boa, o problema é térmico/espuma/depósito, não a corrosão por sabonete [GERAL].
- Antes do aquecedor, a água fria não aquece o produto, mas o aditivo passa pela serpentina de qualquer forma: mesmos riscos.
- Injetar após o misturador (ou após o registro termostático) dá uma concentração uniforme na água morna; injetar só no ramal quente distorce a dose pela razão de mistura.
- Distância de mistura: pipa 20 mm a 0,8 m/s, Re ~ 2e4 (turbulento) [CALC]; reta de ~20-50 diâmetros (0,4-1 m) ou misturador estático de 6-10 elementos antes do coletor para que todos os 12-30 bicos recebam a mesma ppm.
- Aditivos sensíveis à temperatura (vitamina C, óleos) também preferem a linha morna (<45 C).

### 3.2 Prevenção de refluxo

Contexto: NBR 5626 (instalação predial de água fria) trata do risco de refluxo e prevê dispositivos de proteção (separação atmosférica, quebra-vácuo, retenção) https://cesan.com.br/wp-content/uploads/2013/03/nbr_05626_-_1998_-_instalacao_predial_de_agua_fria1.pdf (listado nos resultados; não li o trecho). Norma europeia EN 1717 classifica fluidos em 5 categorias de perigo; "enchimento de caldeira com aditivos" = categoria 4, "máquina de lavar doméstica" = categoria 3; chuveiro de mão em pia = categoria 2; BA (disconector zona de pressão reduzida) cobre cat. 1-4; EA (retenção controlável) só 1-2; "disconector mecânico GA" cat. 1-3 [FONTE: https://www.caleffi.com/sites/default/files/media/file/03195_pt.pdf]. Sabonete de pele = fluido de baixa toxicidade => categoria 2-3 [GERAL/CALC: inferência].

Camadas de proteção recomendadas [CALC/GERAL]:
1. Bomba peristáltica oclusiva (fecha a linha quando parada).
2. Válvula de retenção com mola (pressão de abertura ~0,1-0,3 bar), de preferência DUPLA em série (ou uma de dupla vedação) no ponto de injeção.
3. Ponto de injeção em "ponto alto" (laço invertido acima do nível do reservatório) ou quebra-vácuo atmosférico (anti-sifão) na linha de sucção, de modo que o reservatório nunca possa esvaziar por gravidade na linha de água.
4. Reservatório posicionado abaixo ou ao lado do ponto de injeção, com respiro (entrada de ar com filtro hidrofóbico) e SEM conexão direta com a rede.
5. Air gap natural: os bicos fixos descarregam para a atmosfera; manter o coletor sem bico/mangueira submersível.
6. Retenção/válvula também na linha do CIP (acidez e água de lavagem).
7. Na entrada geral do banheiro (opcional): retenção EA ou BA conforme exigência local; consultar COPASA para exigências de ligação.

---

## 4. Aditivos alternativos

### 4.1 Vitamina C (descloração)
- Estequiometria [FONTE]: ~2,5 g de ácido ascórbico por g de cloro (2,8 g para ascorbato de sódio); 1 g neutraliza 1 mg/L de cloro em 100 galões (~380 L). Ácido ascórbico reduz pH em água de baixa alcalinidade (pH 8,0 -> 6,2 no teste com ~48 mg/L de cloro); ascorbato de sódio é praticamente neutro (8,1 -> 7,0) https://www.fs.usda.gov/t-d/pubs/html/05231301/05231301.html . Teste USFS é em cloro MUITO maior que o da torneira. Cloraminas: página não menciona.
- Residual em BH: Portaria GM/MS 888/2021 exige cloro residual livre >= 0,2 mg/L e o máximo é 5 mg/L; cloraminas totais até 4 mg/L [FONTE: https://cecol.fsp.usp.br/dcms/app/webroot/fck/file/PORTARIA%20GM-MS-888%20DE%204%20DE%20MAIO%20DE%202021-Vigil%c3%a2ncia%20%c3%81gua.pdf]. Cloro real da torneira na casa: medir com tira/kit (tipicamente 0,5-1,5 mg/L [GERAL]).
- Dose [CALC]: 1 mg/L de cloro x 15 L/min = 15 mg/min => 37,5 mg/min de ascórbico (42 mg/min de ascorbato) => 8 min = 0,3-0,34 g por banho. Estoque de 10 g/L (ascorbato) = 4 mL/min. Bem menor que o "250 g/filtro" de produtos comerciais, https://www.livonlabs.com/blog/vitamin-c-showers-stop-chlorine-damage (blog de vendedor; benefícios cutâneos não comprovados na página; "reviews are mixed").
- Usar ascorbato de sódio (pH neutro, importante porque água de baixa dureza/alcalinidade + ácido favorece corrosão do cobre/latão). Estoque oxida em dias: lotes de 1 L, protegido da luz, trocar semanalmente; canal de dosagem separado do sabonete.
- Reage com cloro imediatamente? Rápido em segundos [GERAL]; injetar >= 0,5 m a montante dos bicos. Remove o desinfetante residual no ramal final: deve ser usado só no último trecho (após o aquecedor), o que aumenta risco microbiológico no coletor (o cloro residual deixa de proteger) => dosar APENAS durante o uso, nunca estocar água descolorada no coletor.

### 4.2 Óleos essenciais
- Imiscíveis em água: sem solubilizante formam gotas/filme que aderem às paredes e entopem; precisam de solubilizante (ex.: polisorbato 20 em 4-8:1, ou glicosídeo) [GERAL].
- Terpenos (limoneno) incham EPDM e silicone e fissuram policarbonato/acrílico [GERAL]; preferir FKM (Viton)/PP/PTFE nos contatos.
- Dose segura: poucos mg/L; sensibilização e asma (aerossol dos 12-30 jatos); evitar.

### 4.3 Condicionador
- Catiônico (behentrimônio) + sabonete aniônico = complexo insolúvel; NUNCA no mesmo reservatório/canal; só em fase separada, após enxágue do sabonete. Catiônicos aderem a PPR/PVC e alimentam biofilme; enxágue prolongado e CIP mais frequente [GERAL].

### 4.4 Outros
- Vitamina C + sabonete: não misturar (oxida, escurece).
- Sal/minerais, shampoo, aroma: viscosidade e conservação como no item 2.
- Ácido cítrico muito diluído (0,01-0,05%) como anticrostas de bicos: possível [GERAL], mas aumenta cuprosolvência.

---

## 5. Limpeza automática (CIP)

### 5.1 Dureza da água em BH/COPASA
- [NÃO ACHADO] valor numérico de dureza total do tratamento de BH nesta sessão. Páginas de resultado: PBH/COPASA (https://prefeitura.pbh.gov.br/sites/default/files/estrutura-de-governo/obras-e-infraestrutura/2018-05_copasa_contrqualidadeagua.pdf) só traz normas e conformidade 99%; teses da UFMG no repositório não trazem dureza.
- Limite legal [FONTE]: dureza total VMP 300 mg/L (como CaCO3), sulfato 250 mg/L, cloreto 250 mg/L (Portaria 888/2021).
- Percepção geral [GERAL, NÃO VERIFICADA]: água da RMBH vem de mananciais pouco mineralizados (Rio das Velhas, Serra Azul, Vargem das Flores, Paraopeba), portanto mole a moderada (< ~60-100 mg/L CaCO3). Se confirmada, a incrustação de CaCO3 é um problema menor que a corrosão/entupimento por sabão, e a água mole com baixa alcalinidade tende a ser mais agressiva ao cobre/latão (pH baixo, Langelier negativo) [GERAL].
- Como obter: Relatório Anual de Qualidade da Água COPASA (por sistema/ETA), e-mail dvqa@copasa.com.br (indicado na página PBH), ou medir com kit de dureza (titulação EDTA ou tiras): custo baixo e vale a pena.
- Se dureza for D mg/L: massa de CaCO3 que entra por dia [CALC] = D x litros/dia. Ex.: 60 mg/L x 240 L/dia = 14,4 g/dia (5,3 kg/ano) se TUDO precipitasse; na prática uma fração pequena precipita (só onde há aquecimento forte, i.e. no trocador).

### 5.2 Corrosão em cobre/latão/inox com água quente [GERAL, verificar]
- Cobre: pite tipo I (água fria dura, sulfato) e tipo II (água quente mole, pH < 7,2) ; erosão-corrosão em velocidades altas (> ~1,5-2 m/s em linha quente). Água mole e baixa alcalinidade aumentam liberação de cobre.
- Latão: dezincificação. Latões com > 15% Zn são suscetíveis, tipo duplex (35-50% Zn) mais ainda; Sn/As/Sb/P melhoram resistência; ocorre em soluções levemente ácidas ou alcalinas, cloretos, resíduos de produtos de limpeza ácidos https://www.canada.ca/en/conservation-institute/services/conservation-preservation-publications/canadian-conservation-institute-notes/dezincification-brass.html [FONTE]. Descalcificação (ácidos) pode causar erosão e dezincificação do latão e liberar chumbo na água potável https://en.wikipedia.org/wiki/Descale [FONTE]. Usar latão DZR/CW602N (resistente) onde latão for inevitável, ou evitar.
- Inox 316/304: excelente em ácido cítrico e tensoativos; cloreto alto + estagnação pode causar pite em 304; preferir 316L [GERAL].
- Tubos que ficam cheios de água estagnada com cloro residual e oxigênio aceleram oxidação sob depósito; autodrenagem do coletor (declive, ponto de drenagem) reduz.

### 5.3 Descalcificação com ácido cítrico
Dados encontrados:
- Aquecedor de passagem: vinagre branco (ácido acético ~5% [GERAL]) 3-4 galões (11-15 L), circulado por >= 1 h (trocando a solução depois de 30 min para melhor resultado), seguido de enxágue com >= 5 min ou ~20 galões (~76 L) de água fresca [FONTE: https://noritz.com/post/how-to-descale-a-noritz-tankless-water-heater]. Não cita cítrico nem temperatura.
- Ácido cítrico "pode ser aquecido para acelerar sem ameaça severa de corrosão", mais suave com cobre que HCl; enxágue com grande volume; completar com solução alcalina diluída e enxaguar até o pH do efluente igualar o da entrada; inspecionar cobre quanto a corrosão [FONTE: https://alliancechemical.com/blogs/articles/acid-cleaning-copper-coils-heat-exchangers-guide]; sem concentração específica na página.
- Wikipedia: ácido cítrico/acético "podem ser preferidos" quando o dano ao substrato precisa ser minimizado [FONTE].
- [NÃO ACHADO] receita quantitativa de cítrico para cobre/latão em fonte verificada. Valores abaixo são de conhecimento geral:
  - Descalcificação doméstica: 2-5% p/v (20-50 g/L), 40-50 C, 20-60 min.
  - Passivação de inox (ASTM A967, cítrico 4-10% p/p, ~38-70 C, 4-20 min conforme método) [GERAL, verificar].
  - Citrato de cálcio tem solubilidade retrógrada e baixa (~1 g/L): em > 60 C pode precipitar, reincrustando. Manter <= 50 C e solução ainda "fresca" (não saturada em Ca); em água mole a carga de Ca é baixa e não é problema.
  - Capacidade [CALC]: 3 CaCO3 + 2 H3Cit -> Ca3Cit2: 1,28 g de cítrico por g de CaCO3 (estequiométrico; usar 2x). 5 L a 3% = 150 g de cítrico = ~60-117 g de CaCO3 removível.
  - Cítrico a 3%: pH ~2 [CALC/GERAL]; irritante para olhos; biodegradável, descarte no esgoto OK.
  - Cítrico quela Cu e Zn: aumenta lixiviação de cobre e dezincificação do latão => limitar tempo (<= 20-30 min) e temperatura (<= 40 C) nas partes com latão; sem inibidores de corrosão de uso proibido em água potável (BTA não aprovado).
  - NUNCA misturar ácido com hipoclorito (cloro gás).

### 5.4 Compatibilidade de materiais (conhecimento geral; conferir tabelas de fabricante)
Fontes de tabela para consultar (não lidas): https://www.coleparmer.com/chemical-resistance , https://www.walchem.com/chemical-resistance (Precisa de navegador).

| Material | Tensoativos (sabonete) | Ácido cítrico 3-5% | Óleos essenciais | Observação |
|---|---|---|---|---|
| Cobre | ok | ok curto (quela) | ok | lixivia Cu se ácido prolongado |
| Latão comum | ok | evitar >30 min | ok | dezincifica; usar DZR |
| Inox 316L | excelente | excelente | excelente | ideal para CIP |
| PPR/PEX/PVC | ok | ok | PVC amolece com terpenos | PPR bom até 70-95 C |
| PP/HDPE | ok (HDPE: fissura sob tensão com tensoativos conc.) | ok | PP médio | reservatório: PP ou HDPE ESCR |
| EPDM | bom | bom | ruim (incha) | NÃO para óleos |
| Silicone | bom | bom | médio-ruim (incha) | tubos peristálticos silicone ok p/ sabonete |
| Viton/FKM | bom | bom | bom | para linhas com óleos |
| PTFE | excelente | excelente | excelente | |
| Policarbonato/acrílico/ABS | fissura sob tensão | ok | ruim | evitar |
| Alumínio/zinco | ruim | ruim | | evitar |

### 5.5 Ciclo CIP residencial seguro (proposta) [CALC/projeto]

Volume do sistema: tubo 20 mm ID x 10 m = 3,1 L + coletor/bicos ~1-2 L => V_sist ~ 4-5 L [CALC; ajustar].

Gatilho: manual (botão com confirmação) mensal (ou trimestral se água mole); intertravado: só roda com registro do chuveiro fechado, aquecedor DESLIGADO (gás fechado/ignição bloqueada), aviso luminoso "limpeza em andamento", bloqueio de abertura do registro (válvula solenóide de bloqueio da água do chuveiro enquanto o CIP está ativo).

Montagem: tanque de CIP (PP, 6-8 L, tampa, respiro), bomba de circulação 12 V (diafragma, 3-6 L/min), válvula de 3 vias/solenoides (inox 316 ou PP/EPDM), retornando pelo coletor e dreno; aquecedor FORA do laço (isolado por válvulas), salvo se o manual do aquecedor autorizar descalcificação.

Sequência (temperatura da água <= 40 C):
1. Pré-enxágue água fria: 60 s a 15 L/min = ~15 L (>= 3x V_sist).
2. Passo alcalino/surfactante opcional (remoção de resíduo de sabonete): solução 0,5% sabonete neutro ou 0,1-0,2% bicarbonato/citrato, 10 min, circulação 3-6 L/min. (Opcional; só se houver filme visível.)
3. Enxágue 30 s (~8 L).
4. Ácido: cítrico 3% p/v (30 g/L), 5 L, 25-40 C, circulação 20-30 min (bicos com ocupação de depósitos: parada de 10 min com solução parada e circulação de novo).
5. Drenar ácido ao esgoto.
6. Enxágue triplo: 3 x 60 s a 15 L/min (~45 L total, ~10x V_sist). Critério de aprovação: pH do efluente final = pH da água de entrada +/- 0,3 (tira ou sonda) e condutividade < +10% da entrada.
7. Desinfecção opcional (depois do enxágue): peróxido de hidrogênio 0,5-1% 15 min ou ácido peracético ~100-200 mg/L 15 min [GERAL; verificar, não dei fonte], depois enxágue 60 s. CDC: choque térmico não recomendado; procedimentos químicos de desinfecção devem seguir orientação técnica [FONTE].
8. Registro do estado: contador de ciclos, última limpeza, nível de ácido.

Flush por uso (curto, automático): ao soltar a alavanca do sabonete a dosagem para; o chuveiro continua com água limpa. Meta: >= 30 s de água sem aditivo antes de fechar o registro, = ~7,5 L a 15 L/min (>= 1,5x V_sist) ou 5x o volume do coletor. Como o fim do banho é imprevisível, usar sensor de vazão: se houve dosagem nos últimos 60 s, acionar um pulso final (ex.: 20-30 s) de água morna com válvula de fechamento retardado; ou aceitar que o próprio usuário enxágua porque a dosagem exige alavanca puxada (retorno por mola).

Volumes de reagente por mês [CALC]: 150 g de ácido cítrico (5 L a 3%), ~0,3-0,6 kg/ano em água mole.

Segurança: acido cítrico 3% = irritante ocular; manter tanque fora de alcance; sem mistura com cloro; tampa e etiqueta; interlock de registro; descartar efluente ao esgoto doméstico; luvas e óculos ao manipular pó.

---

## 6. Materiais para reservatório e alavanca

Reservatório de sabonete (e de aditivos):
- PP (polipropileno) opaco ou HDPE de alto ESCR (resistente a fissura sob tensão); evitar policarbonato, acrílico, ABS (fissuram com tensoativos/óleos). Garrafa PET ok para sabonete sem óleos.
- Opaco (luz oxida vitamina C e fragrâncias), tampa com respiro + filtro hidrofóbico (0,2-1 um), filtro de sucção de inox 316 (malha 100-200 um) com válvula de pé; volume 1-2 L para uso familiar.
- Sem metais ativos (latão, alumínio, zinco) em contato com sabonete/ácido; conexões em PP, PVDF, PTFE ou inox 316.
- Reservatório do ácido separado e rotulado; ácido cítrico dissolvido na hora (solução estoque 20-30% decai por bolor).

Alavanca ("chopeira"):
- Corpo e eixo: inox 316/304 ou POM (acetal)/PA66 (nylon) com mancal de PTFE; mola inox; vedação FKM/silicone; sensor Hall sem contato (isolado do fluido) para ler o ângulo; evitar latão cromado e peças de zinco (cítrico + sabão atacam).
- Alternativa mecânica: válvula de agulha em inox ou PP acionada por came (tipo torneira de chope), com retorno por mola.

---

## Fontes consultadas (resumo de URLs)

- Venturi/Mazzei: https://dripdepot.freshdesk.com/support/solutions/articles/11000130649-selecting-a-mazzei-venturi-injector ; https://www.oxidationtech.com/downloads/Mazzei/Injector-Installation.pdf ; https://www.oxidationtech.com/downloads/Mazzei/Injector-Performance-Table.pdf
- Vitamina C: https://www.fs.usda.gov/t-d/pubs/html/05231301/05231301.html ; https://www.livonlabs.com/blog/vitamin-c-showers-stop-chlorine-damage
- Descalcificação: https://noritz.com/post/how-to-descale-a-noritz-tankless-water-heater ; https://alliancechemical.com/blogs/articles/acid-cleaning-copper-coils-heat-exchangers-guide ; https://en.wikipedia.org/wiki/Descale
- Dezincificação: https://www.canada.ca/en/conservation-institute/services/conservation-preservation-publications/canadian-conservation-institute-notes/dezincification-brass.html
- Legionella/biofilme: https://www.cdc.gov/control-legionella/php/toolkit/potable-water-systems-module.html
- Refluxo: https://www.caleffi.com/sites/default/files/media/file/03195_pt.pdf
- Portaria 888/2021: https://cecol.fsp.usp.br/dcms/app/webroot/fck/file/PORTARIA%20GM-MS-888%20DE%204%20DE%20MAIO%20DE%202021-Vigil%c3%a2ncia%20%c3%81gua.pdf
- Irritação por tensoativo: https://library.scconline.org/v026n01/43

---

## Precisa de navegador (páginas bloqueadas/não lidas)

1. PubMed, efeito da temperatura da água em irritação por tensoativo: https://pubmed.ncbi.nlm.nih.gov/7758326/ (reCAPTCHA).
2. Folheto Mazzei (equações/perdas): https://irrigation-mart.com/images/spec_sheets/SPECSHEET_MAZ-Injector-Ag-Brochure.pdf (falha na ferramenta de fetch). Também as tabelas completas: https://www.oxidationtech.com/Downloads/Mazzei/Mazzei_Venturi-Injector_complete_performance_table.pdf ; https://www.dripworks.com/content/how20the20mazzei20fertilizer20injector20works.pdf
3. Dosatron (faixa de vazão, pressão mínima, perda): https://dilutionsolutions.com/wp-content/uploads/D25RE2_spec.pdf (redirecionou), https://dilutionsolutions.com/wp-content/uploads/D25_Omanual.pdf , https://shop.dosatron.com/en-us
4. Dureza da água COPASA em BH: Relatório Anual de Qualidade da Água no site da COPASA (portal/ "Qualidade da água"); relatórios de 2024-2025 em https://www.copasa.com.br ; e-mails: dvqa@copasa.com.br ; PDF do SGB/UFMG com dureza por ETA.
5. NBR 5626:2020 (texto da norma, ABNT Catalogo) sobre refluxo; slides citados: https://pt.slideshare.net/slideshow/nbr5626/257926356 ; livro https://storage.blucher.com.br/book/pdf_preview/PDF_prediais.pdf
6. Viscosidade/uso de sabonete (patentes): https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/4312771 ; https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/4668422 ; guia de dose por banho: https://www.theskimm.com/beauty/skin-care/how-much-body-wash-to-use
7. Tabelas de compatibilidade química: Cole-Parmer, Walchem, Parker O-Ring (EPDM/FKM/silicone vs. terpenos, tensoativos, ácido cítrico).
8. Receitas de ácido cítrico em cobre/inox: ASTM A967 (passivação cítrica), fabricantes de aquecedor a gás no Brasil (Rinnai, Lorenzetti, Orbis, Komeco) para procedimento oficial de descalcificação e vazão/pressão mínima de acendimento.
9. Fonte para NAO ACHADO "20-35% de perda": curvas completas Mazzei (H x M) no manual de projeto.

---

## Recomendação de arquitetura

Bomba peristáltica 12 V (tubo Norprene/Pharmed/silicone) + sensor de vazão + alavanca com retorno por mola e sensor Hall, injetando após o aquecedor/misturador, perto do coletor, com retenção dupla + ponto alto + misturador estático. Canais independentes: sabonete (principal), ascorbato de sódio (opcional), condicionador (opcional, fase separada). CIP semi-automático mensal com cítrico 3%, 25-40 C, 20-30 min, aquecedor fora do laço, e enxágue triplo com critério de pH.
