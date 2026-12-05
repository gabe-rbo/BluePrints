# 01 - Normas e requisitos: chuveiro cilíndrico/espiral com aquecedor a gás de passagem (BH, Brasil)

Data da pesquisa: 2026-12-05. Convenções de confiança:
- **[F]** = número lido numa fonte (URL na linha ou na seção de fontes).
- **[S]** = número de resumo secundário / norma antiga (NBR 5626:1998) - confirmar na norma vigente.
- **[C]** = cálculo meu (físico/aritmético), não vem de fonte.
- **[I]** = inferência/recomendação de engenharia minha, não exigência normativa verificada.

As normas ABNT são pagas e o texto integral não foi acessível. Vários números abaixo vêm da NBR 5626:1998 (via resumos) e **a NBR 5626:2020 mudou alguns** (ver 1.2). Antes de qualquer projeto executivo, comprar/consultar as normas ABNT NBR 5626:2020, 13103, 15526, 8130 (ABNT Catálogo / Target GEDWeb / CBIC).

---

## 1. NBR 5626 (água fria e quente, edição 2020)

### 1.1 Fatos confirmados sobre a edição 2020
- A revisão **incluiu instalações prediais de água quente** no escopo (antes tratadas na NBR 7198), ampliou operação e manutenção, e foca em desempenho, uso racional de água/energia e preservação da potabilidade. Não vale para projetos protocolados antes da publicação + 180 dias. [F] https://sindusconpr.com.br/publicada-a-norma-nbr-5626-que-trata-de-sistemas-prediais-de-agua-fria-e-agua-quente/
- Pressão dinâmica mínima na rede de distribuição: 5 kPa (0,5 mca), com exceções. [F] https://core.ac.uk/download/479739091.pdf
- **O limite de velocidade de 3 m/s foi removido como regra geral** na edição 2020 (não se aplica quando a tubulação não sofre golpe de aríete e está isolada acusticamente). [F] https://core.ac.uk/download/479739091.pdf
- Com base na NBR 5626:2020, "deve ser previsto dispositivo de proteção contra o refluxo, o mais próximo possível do ponto de utilização ou de suprimento". [F] https://storage.blucher.com.br/book/pdf_preview/PDF_prediais.pdf
- Temperatura da água quente: a NBR 7198:1993 limitava a 70 °C; o valor na NBR 5626:2020 **não foi confirmado**. [F/lacuna] https://core.ac.uk/download/479739091.pdf

### 1.2 Números (NBR 5626:1998, via resumo; conferir na 2020)
| Parâmetro | Valor | Confiança / fonte |
|---|---|---|
| Vazão de projeto, chuveiro (misturador) | 0,20 L/s = 12 L/min | [S] 1998 Tab. 1, §5.3.2 - https://pt.slideshare.net/slideshow/nbr5626/257926356 |
| Vazão de projeto, chuveiro elétrico | 0,10 L/s = 6 L/min | [S] idem |
| Pressão dinâmica mín. no ponto de utilização | 10 kPa (1 mca); caixa de descarga 5 kPa; bacia c/ válvula 15 kPa | [S] §5.3.5.1 idem |
| Pressão dinâmica mín. em qualquer ponto da rede | 5 kPa | [S]/[F 2020] |
| Pressão estática máxima em qualquer ponto | 400 kPa (40 mca) | [S] §5.3.5.3 idem |
| Sobrepressão transitória admitida (golpe) | até 200 kPa acima | [S] §5.3.5.4 idem |
| Velocidade máx. | 3 m/s (1998); **flexibilizada na 2020** | [S]/[F] |
| Distância livre de separação atmosférica (1998) | mínimo 20 mm para d <= 14 mm; 2d para d > 41 mm (intermediário na norma); distância mínima de obstáculos 3d | [S] §5.4.3.2 / Fig. 1 |

Observação de projeto [I]: o aquecedor a gás de passagem exige vazão e pressão mínimas próprias (ver seção 3). Uma cabine com jatos múltiplos (topo + laterais + diagonais) somando, por exemplo, 20-30 L/min já ultrapassa a vazão de projeto da norma para um chuveiro (12 L/min) e a capacidade de aquecedores de 15-20 L/min. A rede e o aquecedor precisam ser dimensionados para a **vazão total de jatos simultâneos**, ou os jatos devem ser sequenciados/limitados por válvulas.

### 1.3 Refluxo / retrossifonagem e injeção de sabonete (ponto crítico)
O que a norma exige (confirmado):
- A NBR 5626 exige **dispositivo de prevenção de refluxo no ponto de utilização/suprimento**. [F 2020] (Blucher, acima)
- Dispositivos aceitos (edição 1998): **separação atmosférica** (o mais eficaz, §5.4.3.2), separação atmosférica não padronizada, **quebrador de vácuo** (§5.4.3.2), **válvula de retenção + quebrador de vácuo** no ponto de suprimento em alimentação direta (§5.4.3.5), ventilação de coluna (§5.4.3.3/6). [S] https://pt.slideshare.net/slideshow/nbr5626/257926356
- Classificação EN 1717 (referência europeia usada como boa prática; a NBR 5626:2020 adota abordagem equivalente de risco, **não verificada**): categoria 1 água da rede; categoria 3 = "alguma ameaça à saúde por substâncias nocivas"; categoria 4 = tóxicos/carcinogênicos. Tabela de dispositivos: BA (zona de pressão reduzida controlável) cobre categorias 1-4; CA cobre 1-3; EA/EC (retenção controlável) só categorias 1-2; AA/AB/AD (**separação atmosférica livre**) cobrem 2-5. Em chuveiros, a EN 1717 sugere proteção categoria 2 mínimo para o próprio chuveiro. [F] https://www.caleffi.com/sites/default/files/media/file/03195_pt.pdf (alinhamento de colunas da tabela é duvidoso no texto extraído; conferir original).

Recomendação [I] (não é exigência normativa verificada):
1. **Não conectar o reservatório/bomba de sabonete diretamente à tubulação de água potável.** Uma válvula de retenção simples não é considerada proteção suficiente contra refluxo para produtos químicos.
2. Opção mais segura: **injetar o sabonete fora da rede pressurizada de água**, num ponto onde haja **separação atmosférica** (espaço de ar livre, tipo AA/AB) entre o ponto de entrada da água e a mistura; por exemplo, água entra no mixer/câmara de mistura por cima de um funil aberto, e a bomba dosadora injeta o sabonete na câmara, a jusante do ponto onde a água passa pelo ar. Ou aplicar o sabonete por um bico/jato próprio (linha de sabonete totalmente separada, nunca em contato com a água de rede).
3. Opção alternativa: quebrador de vácuo atmosférico + retenção a montante do ponto de injeção, no ponto mais alto da linha, mais registro dedicado; ou dispositivo BA (zona de pressão reduzida) a montante, conforme classificação do fluido (sabonete líquido de uso corporal tende a categoria 2-3, a confirmar).
4. Garantir injeção **desligável** (bomba + válvula de bloqueio) e retenção na saída da bomba para o sabonete não retornar ao reservatório.

---

## 2. Gás: NBR 15526, NBR 13103, NBR 8130 / Inmetro

### 2.1 NBR 15526 (redes internas de gás, residencial/comercial)
| Item | Valor | Fonte |
|---|---|---|
| Pressão máxima da rede interna | 150 kPa (1,53 kgf/cm2) | [S] https://pt.slideshare.net/slideshow/instalao-de-sistema-de-distribuio-de-gas-em-edificaes/78467971 |
| Pressão máxima dentro da unidade habitacional | 7,5 kPa | [S] idem |
| Materiais permitidos | aço carbono (NBR 5580/5590, mín. SCH40), cobre rígido (NBR 13206), cobre flexível (NBR 14745), PE80/PE100 (NBR 14462, só enterrado fora da projeção da edificação) | [S] idem |
| Perda de carga máxima | 10% da pressão de operação no ramal de aparelho; 30% no ramal para regulador | [S] idem |
| Velocidade máxima do gás | 20 m/s | [S] idem |
| Diâmetros sugeridos | 22 mm distribuição; 15 mm pontos de uso | [S] idem |
| Estanqueidade | laudo de ensaio e registro de liberação em carga exigidos (pressão/tempo de ensaio não obtidos) | [S] idem |
| Em MG (Corpo de Bombeiros, IT 24, só GN) | proibida a instalação de qualquer aparelho a gás em banheiros ou lavabos (item 5.1.1 n); verificar ventilação permanente e volume mínimo (5.1.1 o); ART para instalação e estanqueidade (5.1.6); a IT cita NBR 13103, 15526, 15923, 15903 | [F] https://www.bombeiros.mg.gov.br/storage/files/shares/intrucoestecnicas/IT_24_2_ed_Portaria_13.pdf |

Pressões de alimentação dos aparelhos (fabricantes): GLP 280 mmca (~2,7 kPa), GN 200 mmca (~2,0 kPa), tolerância +/-25% [F] manuais Rinnai/Komeco (seção 3).

### 2.2 NBR 13103 (instalação de aparelhos a gás residenciais)
| Requisito | Detalhe | Fonte |
|---|---|---|
| Banheiro e dormitório | **Proibido** instalar aquecedor a gás (tipo aberto/exaustão natural ou forçada) em banheiro ou ambiente de permanência prolongada | [F] Rinnai manual https://www.rinnai.com.br/content/uploads/manual/136.pdf ; [F] Komeco KO 26 Home (proíbe em gabinetes, banheiros, quartos) https://www.komeco.com.br/arquivos/manuais/aquecimento-gas/home/manual-aquecimento-gas-linha-home-26.pdf |
| **Exceção** | permitido em banheiro/dormitório apenas se for o único aparelho a gás do cômodo e de **circuito fechado, fluxo balanceado** (ar de combustão e exaustão por duto externo, tipo C) | [F] https://www.sindiconet.com.br/informese/aquecedor-de-agua-a-gas-quais-as-regras-para-instalacao-e-uso-para-moradores-manutencao |
| Ventilação permanente (aparelho Rinnai B23) | abertura >= área da seção da chaminé ou 100 cm2 (o maior); dispensável se volume do ambiente >= 9 m3/kW de potência somada; tabela de exemplo cita volume mín. 6 m3 e 20 cm laterais | [F] Rinnai REU-2402 manual (acima) |
| Ventilação (Komeco KO 26 Home) | inferior >= 200 cm2 e superior >= 400 cm2 (exigência do fabricante) | [F] Komeco KO 26 Home |
| Chaminé | obrigatória para exaustão forçada; duto estanque resistente >= 200 C; declive 2 graus no horizontal; terminal sem entrada de água; não acoplar a duto de fogão/churrasqueira; 40 cm entre saída e topo de janela | [F] Rinnai e Komeco (seção 3) |
| Local recomendado | área de serviço/varanda com circulação de ar | [F] Sindiconet |
| Documentação | checklist, teste de funcionamento, ART de instalação, certificado; instalador qualificado | [F] Sindiconet |

**Consequência de projeto [I]:** o aquecedor **não pode ficar dentro da cabine nem do banheiro** (aberto, B22/B23). Duas rotas: (a) aquecedor em área de serviço/externa, com tubulação de água quente até a cabine (perda térmica e tempo de espera); (b) aquecedor de **fluxo balanceado (tipo C)** dentro/adjacente ao banheiro, que a NBR 13103 admite como exceção - **verificar disponibilidade e certificação de modelos tipo C no Brasil** (não encontrei modelo Rinnai/Komeco/Bosch/Lorenzetti tipo C de passagem nas fichas consultadas; todos eram B22/B23 ou natural).

### 2.3 NBR 8130 e Inmetro
- NBR 8130 = "Aquecedor de água a gás tipo instantâneo - requisitos e métodos de ensaio". NBR 10542 = acumulação. [F] https://normas.com.br/visualizar/abnt-nbr-nm/535/abnt-nbr8130-aquecedor-de-agua-a-gas-tipo-instantaneo-requisitos-e-metodos-de-ensaio (título; página restrita) e https://atlaspublico.com.br/regulacao/dou/consulta-publica-n-33-de-14-de-outubro-de-2025-254957
- Certificação compulsória: Portaria Inmetro nº 89/2022 (regulamento técnico Mercosul de segurança e eficiência). Alterações: **Consulta Pública nº 33/2025** (14/10/2025) e **Portaria Inmetro nº 222 de 07/04/2026**, com prazos de **31/12/2028** (venda só de fabricantes/importadores conformes) e **31/12/2030** (varejo/atacado). Normas adotadas: ABNT NBR 8130, NBR 10542, NBR 13103, IEC 60335-1/-2-102. Rótulo em português com exigência de duto de exaustão e ventilação permanente. [F] https://atlaspublico.com.br/noticias/inmetro-altera-regras-para-comercializacao-de-aquecedores-29034 ; https://atlaspublico.com.br/regulacao/dou/consulta-publica-n-33-de-14-de-outubro-de-2025-254957
- Tabelas de eficiência (PBE): https://www.gov.br/inmetro/pt-br/assuntos/avaliacao-da-conformidade/programa-brasileiro-de-etiquetagem/tabelas-de-eficiencia-energetica/aquecedores-de-agua-a-gas/aquecedor-de-agua-a-gas-instantaneo.pdf (WebFetch retornou "Conteúdo Restrito" - ver "Precisa de navegador").
- Limites de CO e demais ensaios da NBR 8130 **não obtidos** (texto da norma pago).
- Regra prática de fabricantes: classificação por exaustão: A (natural/sem duto), B22/B23 (usa ar do ambiente, exaustão forçada por duto), C (fluxo balanceado).

---

## 3. Aquecedores de passagem comerciais (2025-2026)

Método: a coluna "Vazão ΔT 25" é **[C]**: vazão(25) = vazão(20) x 20/25 = 0,8 x vazão(20), pois a potência útil é constante (Q = m_dot x 4,186 x ΔT). Nenhum fabricante consultado publicou ΔT 25 na ficha. Os preços são os da página da loja na data da consulta (fim 2026), valores de varejo online (podem variar por vendedor/Pix).

| Modelo | L/min @ΔT20 [F] | L/min @ΔT25 [C] | Potência nominal [F] | Pressão água mín. func. / acionam. / ideal / máx. (mca) [F] | Exaustão / chaminé [F] | Preço (R$) |
|---|---|---|---|---|---|---|
| Rinnai REU-E150/E151 FEH (15 L) | 15,0 | 12,0 | 24,4 kW (21.000 kcal/h) | 1 mín. / vaz. mín. 3,5 L/min / ideal 7-40 / máx 60 | B22 forçada, 60 mm, 5 m + 3 curvas | 2.299,90-2.549,90 (Telhanorte) |
| Komeco KO 15M Slim (15 L) | 15 | 12 | 24,4 kW GLP / 24,6 kW GN | 6 mín. / ignição 4 L/min / ideal >10 / máx 60 | **natural** (aberto) | 1.183,99 (GLP) - 1.317,71 (GN) (Magalu) |
| Lorenzetti LZ 1600DEI (15 L) | 15,0 | 12,0 | n/d | n/d | forçada | 2.149,90 (Telhanorte) |
| Bosch GWH 300 Plus (15 L) | 15 | 12 | n/d | n/d | forçada | indisponível na loja |
| Rinnai REU-E211 FEH (21 L) | 21 | 16,8 | n/d | n/d | forçada | 3.199,90 |
| Komeco KO 21 Home/Digital | 21 (rótulo) | 16,8 | n/d | n/d | n/d | 1.548,41-1.799,10 |
| Lorenzetti LZ 2000DE-I (20 L) | 20 | 16 | 473 kcal/min (~33 kW [C]) | acionamento 1,5 | forçada | 2.859,90 (Casas Bahia) |
| Komeco KO 20 D/DI (20 L) | 19 GLP / 20,5 GN | 15,2 / 16,4 | 31,5 kW GLP / 34,4 kW GN (27.090 / 29.600 kcal/h) | 1 mín. / vaz. ignição 3 L/min / ideal >10 / máx 60 | forçada, 80 mm, 3 m + 2 curvas | n/d |
| Rinnai REU-E271 FEH (27 L) | 27 | 21,6 | 43,8 kW (37.700 kcal/h) | 4 mín. (uso) / 3 acionam. / ideal 7-30 / máx 60 | B23 forçada, 80 mm (100 c/ adaptador), 7 m + 3 curvas | 4.399,90 (GN, Telhanorte) |
| Komeco KO 26 Home/Digital (26 L) | >10 (rótulo "ΔT20", texto ambíguo) | n/d | 42,8 kW (36.800 kcal/h), rend. 85% | máx 60; ref. 1 mín. | forçada, 80 mm, 3,5 m | 2.417,91-2.499,00 (Magalu) |
| Komeco KO 31 D/DI (31 L) | 30,0 GLP / 31,0 GN | 24,0 / 24,8 | 49,5 kW GLP / 51,6 kW GN | 1 mín. / ideal >10 / máx 60; ignição 3,3 L/min GLP | forçada, 100 mm, 4,5 m + 2 curvas | n/d |
| Rinnai REU-E331 FEH (32,5 L) | 32,5-33 | 26-26,4 | 52,7 kW (45.300 kcal/h) | 4 mín. / 3 acionam. / ideal 7-30 / máx 60 | B23 forçada, 80 mm, 7 m + 3 curvas | 4.654,05 (GN, Madeira) - 5.599,90 (Telhanorte) |
| Rinnai REU-E351 FEA (35 L) | 35 | 28 | 57,1 kW (49.130 kcal/h) | 4 mín. / 3 acionam. / ideal 7-30 / máx 60 | B23 forçada, 80 mm, 7 m + 3 curvas | 5.889,90-6.449,90 (Telhanorte/Rinnai; GN 6.199,90) |
| Komeco KO 36 Home (36 L) | 36 | 28,8 | 58 kW GLP / 59,3 kW GN | 1 mín. / ideal >10 / máx 60; ignição 3 L/min | forçada | 3.674,77 (Magalu) |
| Rinnai REU-E430 FER (43 L) | n/d | n/d | n/d | n/d | n/d | 12.499,90 |

Fontes dos dados da tabela:
- Rinnai E150/E151: https://www.rezendeconstrucao.com.br/image/catalog/manual/rinnai/reu-e150-feh.pdf ; https://product-hub-prd.madeiramadeira.com.br/983435/documents/16afb59c-106b-4977-bcbf-9d228f6d67de2770807250.pdf
- Rinnai E27/E33: https://product-hub-prd.madeiramadeira.com.br/925124/documents/ea63868a-e655-4d20-8695-b59d43015d56ManualFinal925124.pdf ; https://www.aecweb.com.br/produto/aquecedor-a-gas-e27/61163 ; https://www.madeiramadeira.com.br/-2856939.html
- Rinnai E35: https://product-hub-prd.madeiramadeira.com.br/983431/documents/952bd9ab-a81b-43d3-812c-2396949de561ManualFinal983431.pdf
- Rinnai preços: https://www.telhanorte.com.br/rinnai?map=b ; https://www.telhanorte.com.br/aquecedor-a-gas-digital-reue271feh-27-litros-gn-prata-rinnai-2400073/p ; https://www.telhanorte.com.br/aquecedor-a-gas-digital-reue351-fea-e35-35-litros-prata-gn-rinnai-2610086/p
- Rinnai REU-2402 FEC (comercial, 32,5 L, 53,7 kW, 7 mca mín. de uso, acionamento 1 mca, 100 mm): https://www.rinnai.com.br/content/uploads/manual/136.pdf
- Komeco: https://www.komeco.com.br/arquivos/manuais/aquecimento-gas/digital/manual-aquecimento-gas-linha-digital-20.pdf ; https://www.komeco.com.br/arquivos/manuais/aquecimento-gas/digital/manual-aquecimento-gas-linha-digital-31.pdf ; https://www.komeco.com.br/arquivos/manuais/aquecimento-gas/home/manual-aquecimento-gas-linha-home-26.pdf ; https://komeco.com.br/arquivos/datasheet/aquecimento-gas/slim/datasheet-aquecedor-gas-slim-15m.pdf ; https://komeco.com.br/arquivos/datasheet/aquecimento-gas/home/datasheet-aquecedor-gas-home-36bk-wh.pdf ; preços https://www.magazineluiza.com.br/busca/komeco
- Lorenzetti: https://www.telhanorte.com.br/aquecedor-de-agua-a-gas-natural-15-0-lmin-lz1600dei-lorenzetti-2333716/p ; https://www.casasbahia.com.br/aquecedor-de-agua-a-gas-lz-2000de-i-digital-lorenzetti-gn/p/1582582812
- Bosch GWH 300 Plus 15 L: https://www.telhanorte.com.br/aquecedor-de-passagem-a-gas-gn-15-litros-gwh-300-plus-branco-bosch-1300261/p (sem potência/pressão). O catálogo Bosch encontrado (https://www.bosch-homecomfort.com/ocsmedia/optimized/full/o615005v272_Catalogo_Esquentadores_gas_Therm_Bosch_0725.pdf) é do mercado **português**, não brasileiro - não usar.

Notas de leitura:
- "Vazão @ΔT20 (com misturador)" no catálogo Rinnai é a vazão máxima com 20 C de elevação; com ΔT maior (inverno, água fria a 15-18 C e banho a 40 C => ΔT 22-25 C) a vazão disponível cai proporcionalmente. [C]
- Com 8-12 L/min por ducha (Rinnai recomenda 8-12 L/min por ducha; conforme manual REU-2402), um aquecedor de 27 L serve ~2-3 duchas a ΔT20; para uma cabine com 4-6 jatos a 4-5 L/min cada (20-30 L/min total), faixa 33-36 L ou **limitar vazão por jato** [I].
- Pressão mínima de funcionamento varia muito: de 1 mca (Komeco/Rinnai 15 L) a 6-7 mca (Komeco KO15M, Rinnai REU-2402 uso). Acionamento (vazão mínima): 3-4 L/min. Pressão máxima de uso: 60 mca (100 mca nos comerciais FEC). Pressão ideal: 7-40 mca (Rinnai), >10 mca (Komeco).
- A **vazão mínima de acendimento** (3-4 L/min) importa para a cabine: jatos em modo "só um jato fraco" podem apagar o aquecedor. Rinnai REU-2402: apaga abaixo de 2,7 L/min.
- Eficiência Inmetro classe A (84-86%).

---

## 4. Temperatura máxima segura no ponto de uso (escaldamento)

| Dado | Valor | Fonte |
|---|---|---|
| Queimadura de 3º grau em adulto | 60 C: ~5 s (criança ~1 s); 50 C: ~5 min | [F] https://www.sa.gov.au/topics/energy-and-environment/safe-energy-use/hot-water-safety |
| Queimadura parcial (Caleffi) | 55 C: ~30 s; 60 C: ~5 s | [F] https://www.caleffi.com/sites/default/files/media/external-file/01256_BR.pdf |
| Limite legal na Austrália (SA) em chuveiros | **50 C** (45 C em creches, escolas, asilos, hospitais) | [F] SA gov (acima) |
| Prevenção de Legionella | armazenamento >= 55-60 C, misturar no ponto de uso | [F] Caleffi 01256; ANTAC https://eventos.antac.org.br/index.php/sispred/article/download/1576/1381/4736 |
| Faixa de regulagem de misturador termostático Caleffi | 35-65 C, precisão +/-2 C; pos. 4 = 47 C, pos. 6 = 54 C | [F] Caleffi 01256 |
| Vazão mínima p/ estabilidade do misturador termostático Caleffi | 3/4": 10 L/min; 1": 13,3 L/min; 1 1/4": 16,6 L/min; 1 1/2": 25 L/min | [F] Caleffi 01256 |
| Regra brasileira específica de limite máx. no ponto de uso | **Não encontrada**; a NBR 15575-6 cita "temperatura de utilização da água" sem valor no resumo; a ABNT revisava para incluir "requisitos de segurança" | [F/lacuna] Blucher, ANTAC |

Recomendação [I]: **regular o aquecedor para 38-42 C na saída** (ajuste digital Rinnai/Komeco; Rinnai oferece 60 C padrão/75 C no comercial) e, por segurança em cabine fechada (usuário não consegue sair rápido), **adicionar válvula misturadora termostática ou limite mecânico em 46-48 C**, com válvula anti-escaldo (corta ao falhar fria). Teto de projeto de 50 C no ponto de uso (benchmark AS/NZS), 43-45 C se houver crianças/idosos. Misturadores termostáticos precisam de vazão mínima (10 L/min em 3/4") - **conflito com jatos individuais de baixa vazão**: colocar o misturador no tronco, antes da divisão em jatos.

---

## 5. Tubulação para água quente

| Material | Norma BR | Temp. serviço | Pressão de trabalho | Fonte |
|---|---|---|---|---|
| **CPVC (Aquatherm / Super CPVC)** | NBR 15884 (+ASTM D2846) | 70 C (NBR 5626/15884); 80 C Tigre; 82 C ASTM | SDR11: 27,6 kgf/cm2 @20-27 C; 15,7 @60 C; **12,1 @70 C**; 8,6 @82 C. Tigre: 60 mca @80 C (50 anos) e 240 mca @20 C | [F] https://mediahub.wavin.com/m/7ffe656fe6279228/original/FT-Super-CPVC.pdf ; https://tigresite.s3.amazonaws.com/2024/06/TG-396-23-CAT_AGUA-QUENTE-2023_ING_BAIXA.pdf |
| **PPR (PN20 / PN25)** | NBR 15813 | **70 C máx.** (PN12 só fria, 40 C) | PN20: 6 kgf/cm2 @70 C (20 @20 C); PN25: 8 kgf/cm2 @70 C (25 @20 C). **Restrições:** sem recirculação de água quente, cloro livre residual > 1,5 mg/L e hipercloração/ClO2 incompatíveis (fabricante Wavin/Tigre) | [F] https://mediahub.wavin.com/asset/80b9cca8-3aa7-4451-b466-fd348f17deac/FT-PPR.pdf |
| **PEX (PE-Xb)** | NBR 15939 | pressão em 70 C; teto 80 C (desinfecção) | DN16: 0,88 MPa @70 C (1,90 @20 C); DN20-32: 0,70 MPa @70 C (1,52 @20 C); conexões 6 bar @70 C. PE-RT tipo II (ISO 22391): 0,84 / 0,67 MPa @70 C | [F] https://mediahub.wavin.com/m/3ed0280a9782fb30/original/FT-PEX.pdf |
| **Cobre** | NBR 13206 (tubo); NBR 15345 (conexões, solda) | até ~100 C+ em instalações prediais | n/d na pesquisa | **[não pesquisado - lacuna]** |

Notas [I]:
- Aquecedor a gás regulado em 40 C está bem abaixo do limite de 70 C de qualquer plástico; porém, falha do termostato pode entregar 60-75 C momentâneos (Rinnai: ajuste até 75 C). PPR/CPVC/PEX suportam esse pico se curto.
- Pressão estática máxima 400 kPa (40 mca) na rede, bem abaixo da capacidade dos tubos @70 C (>= 60-120 mca).
- Para cabine com jatos a 4-5 L/min e DN 20: velocidades baixas (< 1 m/s), sem problema com o limite de 3 m/s histórico.

---

## 6. Produtos químicos na água de uso humano (Portaria GM/MS 888/2021, ANVISA)

- A Portaria GM/MS nº 888/2021 (altera o Anexo XX da PRC GM/MS nº 5/2017) trata da **qualidade da água fornecida pelo sistema de abastecimento** (prestador). Não regula uma cabine de banho residencial nem dosagem em ponto de uso, mas define o quadro de contato com materiais e químicos. [F] https://www.saaesorocaba.com.br/arquivos/direitos-do-consumidor/portaria_GMMS_888_2021.pdf
  - Art. 14, VII-IX: materiais e químicos em contato com a água precisam de comprovação de não alterar a qualidade: certificação **ANSI/NSF 61** ou OCP reconhecido pelo Inmetro; para químicos de tratamento, laudo de requisitos de saúde (LARS) e comprovação de baixo risco (CBRS) conforme **ABNT NBR 15784**.
  - Art. 32: cloro residual livre >= 0,2 mg/L; Anexo 9: máximo 5 mg/L de cloro residual livre na água distribuída.
  - Art. 26: edificação não pode ter supri-mento misturado com outras fontes sem controle.
  - Art. 5, X: "instalação hidráulica predial" = da ligação até o reservatório do usuário (a responsabilidade interna do usuário não é atribuída ali).
- Implicação [I]: uma vez o sabonete misturado, o fluido deixa de ser "água potável". Isso reforça a necessidade de **separação física**: nenhuma possibilidade de o sabonete retornar à rede predial; e que os materiais em contato (bomba, mangueira, conexões) sejam aptos para água potável quente (materiais NBR 15784 / NSF 61 quando em contato com água de rede).
- Produtos de higiene pessoal (sabonete líquido) são regulados pela **ANVISA como cosméticos/produtos de higiene pessoal** (registro/notificação, RDC 752/2022 - **não verificada nesta pesquisa**); saneantes (limpadores/descalcificantes) seguem a RDC 59/2010 e RDC 184/2001 etc. (**não verificadas**). Para a limpeza/descalcificação das tubulações, usar ácido (cítrico/sulfâmico) de baixo risco e **enxaguar** antes de voltar ao uso; produtos de descalcificação com ácido não devem circular por PPR/CPVC acima das concentrações do fabricante [I].
- Separação física (air gap): ver 1.3. A base normativa é a NBR 5626 (separação atmosférica; 20 mm mínimo p/ d <= 14 mm na edição 1998) e a EN 1717 (tipos AA/AB/AD para categorias 2-5).
- Resumo ANVISA saneantes (referência de contexto): https://www.gov.br/anvisa/pt-br/assuntos/educacaoepesquisa/webinar/saneantes/arquivos/perguntas-e-respostas-registro-de-produtos-saneantes.pdf (não lido em detalhe).

---

## 7. Lacunas e riscos para o projeto
1. **Texto integral NBR 5626:2020, 13103, 15526, 8130 não obtido** (pagas). Números de 5626 são de 1998 e a 2020 flexibilizou velocidade e pode ter mudado outros limites.
2. **Não há aquecedor tipo C (fluxo balanceado) de passagem nos modelos consultados**; aquecedor B22/B23 não pode ficar no banheiro/cabine. Decidir arquitetura: aquecedor remoto (área de serviço) vs. tipo C.
3. Vazão total dos jatos x capacidade do aquecedor; vazão mínima de acendimento 3-4 L/min; pressão mínima 1-7 mca conforme modelo.
4. Misturador termostático precisa de vazão mínima (>= 10 L/min em 3/4").
5. Injeção de sabonete exige separação atmosférica ou BA; retenção simples não basta.
6. Prazos Inmetro (2028/2030) podem afetar a oferta de modelos; só usar modelos com selo Inmetro/PBE.
7. Cobre: sem dados coletados.

---

## 8. Precisa de navegador (bloqueadas/restritas para WebFetch)
- https://www.normas.com.br/visualizar/artigo-tecnico/1088/nbr-13103-os-requisitos-para-a-instalacao-de-aparelhos-a-gas-em-residencias (artigo técnico da NBR 13103, falhou)
- https://www.normas.com.br/visualizar/abnt-nbr-nm/26611/abnt-nbr15526-redes-de-distribuicao-interna-para-gases-combustiveis-em-instalacoes-residenciais-projeto-e-execucao (falhou)
- https://www.normas.com.br/visualizar/artigo-tecnico/3209/o-projeto-e-a-execucao-de-redes-de-distribuicao-interna-para-gases-combustiveis (falhou)
- https://www.komeco.com.br/catalogos/catalogo-aquecedor-gas-komeco-web.pdf (catálogo Komeco completo - falhou; tentar no navegador para ΔT e pressões por modelo)
- https://www.gov.br/inmetro/pt-br/assuntos/avaliacao-da-conformidade/programa-brasileiro-de-etiquetagem/tabelas-de-eficiencia-energetica/aquecedores-de-agua-a-gas/aquecedor-de-agua-a-gas-instantaneo.pdf (tabela PBE: retornou "Conteúdo Restrito")
- https://documentoscbmsc.cbm.sc.gov.br/uploads/4b6e180173da70d2eb45e693659776bc.pdf (403, rede interna do CBMSC)
- CBIC normas da construção (texto NBR 5626:2020): https://cbic.org.br/normasdaconstrucao/ (portal; não acessado)
- Catálogo Rinnai/Komeco/Lorenzetti/Bosch BR atualizados (JS/dinâmicos); preços online mudam
- Páginas Telhanorte/Madeira/Casas Bahia retornaram preços mas sem ficha técnica completa (potência/pressão ausentes em Bosch GWH 300 Plus e Lorenzetti LZ 1600DEI)
