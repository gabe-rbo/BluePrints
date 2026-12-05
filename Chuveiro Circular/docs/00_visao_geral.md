# Visão geral do projeto

## O que é

Projeto de um **chuveiro de microjatos**: arcos de inox 316L atrás de uma parede em **espiral** ou em **cilindro com porta**, que lançam jatos finos (Ø ≈ 1,5 mm) sobre o corpo de quem toma banho. O conjunto inclui **aquecedor a gás** instalado fora do banheiro, com o ajuste **travado em 45 °C** no próprio aparelho e operação a ~41 °C (sem misturador termostático, excluído na revisão N1), **cortes termoativados ASSE 1062** na entrada de cada ramal como proteção independente contra escaldamento, ramais separados para pernas e torso com **reguladores de vazão**, um **dosador mecânico de sabonete** (venturi + agulha ranhurada) no ramal do torso e limpeza **CIP** cítrica feita por uma unidade de serviço desconectada da rede.

Todos os números publicados (memórias, BOM, desenhos hidráulicos) saem do código em `model/`, a partir de `config.toml`. Nada é digitado à mão nos relatórios.

## As quatro configurações

| configuração | geometria | ocupantes |
|---|---|---|
| `espiral_1p` | parede em espiral | 1 pessoa |
| `espiral_2p` | parede em espiral | 2 pessoas |
| `cilindro_porta_1p` | cilindro com porta | 1 pessoa |
| `cilindro_porta_2p` | cilindro com porta | 2 pessoas |

## Os dois modos de uso

- **Micro**: só os microjatos de parede (ramais das pernas e do torso). É o menor modo de uso e dimensiona o aquecedor mínimo e confere o acionamento (e o desligamento a 2,7 L/min) do aquecedor.
- **Híbrido**: microjatos mais as zonas de teto (chuva e anel), ombros e diagonais. Dimensiona bomba, tubulação e a potência máxima dos aquecedores.

## Como regenerar tudo

```bash
make all      # testes, results.json, tabelas das memórias, BOM, desenhos, 3D e PDFs/XLSX
make pdf      # só os entregáveis documentais (pdf/pranchas.pdf, pdf/memoria_de_calculo.pdf, bom/BOM_Chuveiro_Circular.xlsx)
```

Dependências dos entregáveis: `pandoc` + `xelatex`, `rsvg-convert` (librsvg), e os pacotes Python `reportlab`, `pypdf`, `openpyxl`, `pillow`. Para mudar o projeto, edite `config.toml` (ou `model/`), rode `make all` e os PDFs e a planilha se refazem.

## Mapa dos arquivos

| caminho | conteúdo |
|---|---|
| `config.toml` | parâmetros da instalação (caixa, rede, combustível, clima, reguladores) |
| `model/` | cálculo (`geometry`, `hydraulics`, `thermal`, `scenarios`, `dosing`, `foam`, `bom`), desenhos (`make_drawings`, `draw_hidraulico`, `draw_dosador`), 3D (`viz3d`) e montagem dos PDFs/XLSX (`build_pranchas.py`, `build_memoria.py`, `build_bom_xlsx.py`) |
| `model/results.json`, `model/results_configs.json` | resultados de todos os cenários e das 4 configurações |
| `docs/` | memórias de cálculo em Markdown (este arquivo, geometria, hidráulica/térmica, dosador/espuma/limpeza, sabonete, 3D, CHANGELOG da revisão) |
| `bom/` | `bom.csv`, `bom.json`, `bom_<config>.csv` e a planilha `BOM_Chuveiro_Circular.xlsx` |
| `drawings/` | plantas, cortes, planificadas e coberturas (`<config>_*.svg`), esquemas hidráulicos, `dosador/`, `3d/` |
| `pdf/` | `pranchas.pdf` (A3 paisagem, carimbo padronizado) e `memoria_de_calculo.pdf` |
| `tests/`, `model/tests/` | testes automáticos |
