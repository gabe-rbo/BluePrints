# Chuveiro em espiral / cilindro de microjatos

Projeto (modelo de cálculo, desenhos, lista de materiais e memórias) de um chuveiro de **microjatos** em arcos de inox atrás de uma parede em espiral ou cilindro, com **modo híbrido** (teto, ombros, diagonais), **aquecedor a gás** fora do banheiro **travado em 45 °C** (sem misturador termostático) e **cortes termoativados ASSE 1062** por ramal, **dosador mecânico de sabonete** no torso (ramal próprio) e **CIP** cítrico por unidade de serviço desconectada da rede. Quatro configurações: `espiral_1p`, `espiral_2p`, `cilindro_porta_1p`, `cilindro_porta_2p`.

Os números das memórias de cálculo (tabelas e valores em prosa entre marcadores `<!-- a:... -->`), o `results.json`, a BOM e os esquemas hidráulicos são **gerados pelo código**, a partir do `config.toml`. `tests/test_published_numbers.py` falha se algum número publicado divergir do código.

**Resumo dos cenários padrão** (espiral, caixa + pressurizador, inverno; gerado):

<!-- b:tabela_cenarios -->
| cenario | aquecedor(es) | pressurizador | P req [kW] | gas/banho (inverno) | custo |
|---|---|---|---|---|---|
| 1p-micro-gravidade-GLP-inverno | 1x Rinnai REU-E271 FEH @ 41 °C | 1x Schneider Subdrive Inline 1100 @ 2,1 bar | 29,9 | 0,428 kg | R$ 4,24 |
| 1p-hibrido-gravidade-GLP-inverno | 2x Rinnai REU-E271 FEH @ 41 °C | 1x Schneider Subdrive Inline 1100 @ 1,9 bar | 53,9 | 0,777 kg | R$ 7,69 |
| 2p-micro-gravidade-GLP-inverno | 2x Rinnai REU-E271 FEH @ 41 °C | 1x Schneider Subdrive Inline 1100 @ 2,3 bar | 46,5 | 0,667 kg | R$ 6,60 |
| 2p-hibrido-gravidade-GLP-inverno | 2x Rinnai REU-E351 FEA @ 41 °C | 1x Schneider Subdrive Inline 1100 @ 2,2 bar | 89,6 | 1,290 kg | R$ 12,77 |
<!-- /b -->

## Estrutura

| pasta | conteúdo |
|---|---|
| `model/` | módulos Python: `props`, `hydraulics` (rede, bombas de pressão constante, VRP, **reguladores de vazão**, perdas localizadas), `thermal`, `geometry`, `scenarios` (ramais pernas/torso, dosador no grafo, misturador, purga e CIP), `dosing`, `foam`, `report`, `bom`, `draw_hidraulico`, `draw_dosador`, `make_drawings`, `chuveiro_cli` |
| `config.toml` | parâmetros de instalação (altura da caixa, pressão da rede, GLP/GN, comprimento da linha, água fria, configuração, raio, reguladores) |
| `docs/` | memórias de cálculo (`memoria_hidraulica_termica.md`, `memoria_dosador_espuma_limpeza.md`), `geometria.md`, `especificacao_sabonete.md` |
| `bom/` | `bom.csv`, `bom.json`, `bom_<configuração>.csv` |
| `drawings/` | geometria (`<cfg>_planta/corte/...svg`), dosador e `hidraulico_<cfg>.svg` |
| `tests/`, `model/tests/` | testes (pytest) |

## Instalação no macOS (Apple Silicon, M1) com Python 3.11+

```bash
brew install python@3.12            # qualquer 3.11 ou mais novo serve
cd blueprint
python3.12 -m venv .venv && source .venv/bin/activate
pip install -e .                    # numpy, scipy, matplotlib, CoolProp, pytest
```

Todas as dependências têm wheels nativas para `arm64`. O `config.toml` é lido com `tomllib` (biblioteca padrão do 3.11), então não há dependência de YAML.

## Como gerar tudo

```bash
make all          # testes -> results.json -> tabelas da memória -> BOM -> desenhos
```

Etapas separadas: `make test`, `make results`, `make tables`, `make bom`, `make drawings`. Equivalente sem make: `chuveiro all` (após `pip install -e .`) ou `python model/chuveiro_cli.py all`. Para outro arquivo de parâmetros: `chuveiro all --config meu.toml`. `--skip-tests` pula o pytest.

O que cada etapa grava:
- `model/results.json`: todos os cenários da espiral (1p/2p × micro/híbrido × gravidade/rede × GLP/GN, inverno e verão); `model/results_configs.json`: as 4 configurações, micro e híbrido.
- `docs/*.md` e `README.md`: o Anexo A da memória hidráulica e todos os marcadores `<!-- a:... -->`/`<!-- b:... -->` são regenerados por `model/report.py --inject` (cerca de 1 min).
- `bom/`: BOM por configuração, com totais por cenário calculados em `model/bom.py`.
- `drawings/hidraulico_<config>.svg`: caixa → pressurizador de pressão constante → VRP → aquecedor(es) → misturador → registro geral → DIST → ramais pernas/torso (reguladores, carretel de CIP; no torso, registro de serviço, EC, venturi, misturador estático, AVB) e zonas; unidade de CIP desconectada; rede de gás. `drawings/dosador/*.svg`: dosador e arranjo do ramal do torso.

## Parâmetros (`config.toml`)

| chave | efeito |
|---|---|
| `[instalacao] configuracao` | configuração das saídas "principais" |
| `raio_m` | raio R da geometria (0 = automático; com valor, os desenhos de geometria não são regenerados) |
| `alimentacao`, `altura_caixa_m`, `pressao_rede_mca` | caixa + pressurizador ou rede direta |
| `combustivel`, `comprimento_linha_m` | GLP/GN; distância aquecedor → misturador |
| `[clima] t_agua_fria_inverno_C / verao_C` | água fria de projeto |
| `[hidraulica] reguladores` | **estado padrão: `true`**. Reguladores de vazão no início de cada ramal de microjatos (pernas, torso), a montante do carretel de CIP. `false` = sem reguladores |
| `tipo_regulador` | `E-LP` (0,2 bar) ou `E-NT` (1,0 bar, conservador) |

## Arquitetura (resumo da revisão de 2026-12-05)

- **Uma** bomba pressurizadora com inversor (pressão constante) com curva Q–H publicada por pontos (Schneider Subdrive Inline 1100), VRP a 3,0 bar e válvula de alívio, como exige a ficha da VRP. Seção 3.7 da memória hidráulica.
- Torso com **ramal próprio** (registro de serviço multivoltas, retenção EC, reguladores, carretel de CIP, venturi do dosador, misturador estático, AVB no ponto alto), tudo **dentro do grafo hidráulico**. Pernas com ramal e reguladores próprios.
- **Sem misturador termostático**: o aquecedor Rinnai fica **travado em 45 °C** no próprio aparelho (menu H1 ou chave DIP, conforme o manual de cada modelo) e opera no menor ajuste da lista do fabricante que entrega 40 °C no corpo. A trava limita o **ajuste**, não o transitório que o manual descreve ao reduzir a vazão. Por isso cada ramal tem um **corte termoativado ASSE 1062** (proteção mecânica independente, ~47 °C) e o painel do aquecedor fica sob tampa, fora do alcance do usuário. Procedimento: abrir a água e esperar a temperatura estabilizar antes de entrar. Só entram modelos com trava documentada.
- **CIP** sem ligação possível com a rede: carretel removível por ramo, lado potável em rosca G1/2 e lado do ramo em engate chaveado; a mangueira de ácido só tem o plugue chaveado (com retenção). Os reguladores (cartucho de POM) ficam a montante, nunca veem cítrico e são trocados a cada 12 meses.
- Registro do lote de correções: `docs/CHANGELOG_revisao.md`.

## Avisos

- Preços da BOM: só os que têm URL em `preco_fonte` foram lidos em loja; os demais são **estimativa** a cotar.
- Dados de catálogo incompletos (curvas completas e faixa de setpoint das bombas de pressão constante, vazões E-LP, AVB sem POM, tarifa de GN) estão listados como pendências nas memórias.
- Gás, golpe de aríete e normas: o projeto não substitui o projeto executivo e a ART de instalador habilitado.

Licença: MIT (`LICENSE`).
