# Registro de correções da revisão independente (2026-12-05)

Uma linha por achado: **ID → o que mudou → arquivos.** Os números atuais estão nas memórias (marcadores gerados) e no Anexo A; nenhum foi digitado aqui.

## Críticos

- **C1** → O código vira a única fonte dos números publicados: `report.py --inject` regenera o Anexo A e todos os números em prosa (marcadores `<!-- a:… -->`/`<!-- b:… -->`) nas memórias, na especificação do sabonete e no README; a BOM sai de `bom.py`. O novo teste de regressão recalcula os cenários a partir do `config.toml` e compara com o T7 (aquecedor, bomba, setpoint, potência, vazões, misturador, gás), a BOM (projeto e totais), a faixa do dosador, a purga, todos os marcadores e o Anexo inteiro → `model/report.py`, `model/chuveiro_cli.py`, `tests/test_published_numbers.py`, `docs/*.md`, `README.md`, `bom/*`.
- **C2** → O torso ganha ramal, registro multivoltas, retenção EC e reguladores próprios, separados das pernas. Venturi do dosador, misturador estático, AVB, EC e carretel entram como arestas com perda no grafo (`KLoss`). O venturi é projetado para a vazão regulada do torso, e a purga usa a geometria real (2 arcos alimentados pelo centro, pescoço até o AVB) → `model/scenarios.py` (`build_network`, `torso_doser_venturi`, `_torso_stats`, `torso_purge`), `model/hydraulics.py` (`KLoss`), `docs/memoria_dosador_espuma_limpeza.md` §0/§1.3/§3/§4.1, `drawings/hidraulico_*.svg`, `drawings/dosador/arranjo_hidraulico.svg`.
- **C3** → Módulo T removido (não há mais cítrico a 40 % na linha principal). O CIP passa a ser feito por uma unidade de serviço (balde + bomba portátil) ligada ao **carretel removível** de cada ramo, e o engate só entra com o carretel retirado e o lado potável tampado: separação física, sem ligação com a rede. RPZ e air gap fixo foram avaliados e rejeitados (justificativa no §3) → `model/dosing.py` (`CIPPlan`), `model/scenarios.py` (`cip_plan`, carretéis no grafo), `model/bom.py` (C01–C10), `docs/memoria_dosador_espuma_limpeza.md` §1.7/§3/§4.3/§6.2.
- **C4** → `mixer_minflow_ok` (vazão do menor modo de uso × (1 − tolerância do regulador)), `mixer_dT_ok`, `mixer_Thot_ok` e `mixer_cold_ok` passam a ser critérios de aceitação em `verify`. Há catálogo de misturadores com seleção automática (Caleffi **5231** 3/4" e 1", Reliance Heatguard Dual com vazão mínima de 4 L/min, reprovado pela água fria de 25 °C), aquecedor ajustado em 58 °C e acionamento do aquecedor conferido no menor modo, inverno e verão. "Só pernas", zonas sequenciais e CIP com água quente deixam de ser modos de uso, e o registro do torso fica como registro de serviço. O modelo foi corrigido de "5213" para 5231 → `model/scenarios.py` (`MIXERS`, `mixer_checks`, `select_mixer`, `verify`, `_thermal_state`), `docs/memoria_hidraulica_termica.md` §4.2, `docs/geometria.md` §8.7.

## Importantes

- **I1** → O registro do ramal do torso passa a ser de gaveta multivoltas (fechamento ≥ 1 s) e está no BOM (D21). O critério `hammer_ok` usa fechamento em 1 s → `model/bom.py`, `model/scenarios.py`, memória do dosador §6.1, memória hidráulica §3.5.
- **I2** → Perdas da EC, do venturi, do misturador estático, do AVB, do carretel e da VRP entram no grafo; o setpoint da bomba é calculado com elas (Anexo T8b/T18) → `model/hydraulics.py`, `model/scenarios.py`.
- **I3** → Pressão e vazão do dosador vêm da hidráulica (`design()['torso']`), e a faixa válida é conferida contra Q_regulada ± tolerância → `model/report.py` (`doser_envelope`, T18, blocos 1.3/8.3/8.5), `docs/especificacao_sabonete.md`.
- **I4** → Teto separado em chuva (0,5 L/min) e anel (0,8 L/min), com furos próprios no código (`Group.sub`, `d_zone`) e na BOM (E06/E06b) → `model/scenarios.py`, `model/bom.py`, T7c.
- **I5** → `geometria.md` cita o CU da coluna "girando (nominal)" como o valor do projeto entregue e marca o "balanceado" como condicional, porque os λ não foram transferidos → `docs/geometria.md` §8.6.
- **I6** → Purga refeita: caminho real com vazão por trecho, fator discreto exato $H_{N-1}+1/2N$ (o contínuo é $\ln 2N$), dispersão de Taylor somada por trecho com cauda exata para tubo uniforme, trecho cego depois do último furo (com tampão rente; o caso só-difusão é mostrado) e cota laminar. A dupla contagem (Q/2 × 2) foi removida → `model/dosing.py` (`manifold_plug_factor`, `path_flush_time`, `front_time`, `stub_washout_time`, `flush_plan`), `model/scenarios.py` (`branch_flush_paths`, `torso_purge`), memória do dosador §4.1.
- **I7** → Nada de POM nem de latão comum a jusante dos carretéis (inclusive no AVB). Os reguladores (cartucho de POM) ficam a montante do carretel, de modo que o espaçador de CIP deixa de existir. O alojamento é de latão DZR e as conexões dos ramais de zona são de PPSU/inox → `model/bom.py`, `model/scenarios.py`, memória hidráulica §3.8/§6, memória do dosador §4.4.
- **I8** → "tronco" renomeado para **torso** (zona) e **linha principal** (tubulação) em código (`geometry.ZONES`, `scenarios`, `dosing`, desenhos), documentos e BOM; um teste impede o termo de voltar → `model/geometry.py`, `model/make_drawings.py`, `model/draw_*.py`, `docs/*`, `bom/*`, `tests/test_architecture.py`.
- **I9** → A verificação de V ≤ 2 m/s inclui as linhas quente e fria dentro do misturador, em todos os modos e nas duas estações. Os tubos são dimensionados com a fração quente das duas estações e 3 % de margem → `model/scenarios.py` (`verify`, `size_pipes`).
- **I10** → Edições das normas declaradas (NBR 5626:2020 vigente; limites de 1998 marcados [S]; NBR 13103/15526/8130 com edição a confirmar; IT 24, 2ª ed., só GN; EN 1717:2000). "Sem aquecedor tipo C" virou H-AQ-3, e as hipóteses que decidem escolhas estão listadas → memória hidráulica cabeçalho, §1, §9, §10.
- **Orquestrador 4** → UMA bomba de pressão constante com inversor (Komeco Smartpress 37 ou Grundfos SCALA2 3-45, curvas de ficha) e VRP de segurança Resideo D06F (estática ≤ 40 mca mesmo com falha do inversor). O setpoint é calculado pelas cotas lineares de pressão com vazões impostas e verificado no fundo da banda de controle → `model/hydraulics.py` (`ConstantPressurePump`, `CP_PUMPS`, `PRV_MODELS`), `model/scenarios.py` (`_requirements`, `_design_with`), memória hidráulica §3.6/§3.7, T14c.
- **Orquestrador 6 (§4.4/§4.5)** → Os números em prosa das seções 4.4 e 4.5 da memória hidráulica passaram a ser marcadores gerados → `docs/memoria_hidraulica_termica.md`.

## Menores

- **M1** → Desvio entre arcos recalculado na rede real com os reguladores nos extremos da tolerância (`arc_split_sensitivity`, marcador `arc_split_pct`) → `model/scenarios.py`, memória hidráulica §3.2.
- **M2** → Razão anel/série comparada na mesma grandeza (entre bicos e a partir da alimentação), com as duas teorias → `model/scenarios.py` (`manifold_study`), `model/report.py` (T3), memória §3.4.
- **M3** → PCS/PCI do GLP agora é gerado (marcador `pcs_pci_glp`), no lugar do valor implícito errado → memória §4.6.
- **M4** → Correlação turbulenta atribuída a Sallam et al. (2002), com Grant & Middleman para a laminar → `model/thermal.py`, `model/report.py` (T6), memória §4.5.
- **M5** → ρ_ar calculado com $p_{atm}$ de BH a 25 °C no `foam.py`; a tabela 2.3 é gerada → `model/foam.py`, memória do dosador §2.3.
- **M6** → Teste determinístico da reta crítica (livre a 0,99 Λ*, bloqueada a 1,01 Λ*) → `model/tests/test_geometry.py`, `docs/geometria.md` §5.
- **M7** → Estatura renomeada para $H_s$ na fórmula da altura da parede → `docs/geometria.md` §6.3.
- **M8** → A contagem de testes deixou de ser digitada (remete ao `pytest --collect-only`) → memória do dosador §5.
- **M9** → "5213" corrigido para série 5231 → memória hidráulica §1/§4.2, `model/scenarios.py`.
- **M10** → O limite de ajuste a 45 °C durante o uso (manual Rinnai) foi registrado como pendência P-13 → memória hidráulica §4.2/§11.

## Regeneração

- `python model/chuveiro_cli.py all` regenerou `model/results*.json`, o Anexo A e os marcadores, `bom/*`, `drawings/hidraulico_*.svg`, `drawings/dosador/*.svg` e os desenhos de geometria. A suíte inteira foi rodada em seguida (resultado no relatório da revisão).

---

# Revisão R2 (achados de `review/REVIEW_2.md`)

## Críticos

- **N1** → O misturador termostático central saiu. Toda a água passa pelo aquecedor, que o técnico trava em 45 °C no próprio aparelho: E271/E331 pelo menu H0 → H1 (manual Rinnai 925124, §8) e E351 FEA por chave DIP (manual 983431, §8a). Os manuais não têm página numerada, por isso a citação é por seção. O ajuste é o menor valor da lista discreta de cada modelo que fica ≥ T exigida e ≤ 45 °C. Só modelos com trava documentada entram na seleção (Komeco e Rinnai E151/E211 ficam fora). Os balanços, a seleção, o critério de acionamento (vazão total do menor modo, com a tolerância dos reguladores) e os critérios `heater_lock_ok` e `T_skin_ok` foram refeitos. A justificativa anti-escaldo usa os tempos CPSC/Moritz & Henriques (A.O. Smith Bulletin 34). A margem da fria a 25 °C, o critério de vazão mínima do misturador e a P-10/P-13 deixaram de se aplicar → `model/scenarios.py` (`HeaterModel.setpoints/lock45/setpoint_for`, `_thermal_state`, `verify`), `model/report.py` (T7, T7b, T14b, T14d, T11/T12), `model/bom.py` (A01/A03), desenhos, memória hidráulica §1/§3.3/§4.2/§5/§10/§11, README.

## Importantes

- **N2** → Engates de CIP não intercambiáveis: o carretel do lado de serviço tem engate com perfil chaveado próprio e o lado potável é rosca G1/2. O plugue chaveado tem retenção e etiqueta. `CIP_INTERFACES` e `cip_mates` demonstram (e um teste confirma) que a mangueira de ácido não acopla ao lado potável → `model/scenarios.py`, `model/bom.py` (C01/C03), memória do dosador §3(b)/§4.3/§6.2.
- **N3** → VRP D06F ajustada em 3,0 bar, mais válvula de alívio a 3,8 bar (ficha Resideo: alívio obrigatório e VRP ≥ 20 % abaixo dele; queda mínima de 1 bar). A estática foi recalculada em falha sem VRP, com VRP + lock-up e com alívio → `model/hydraulics.py` (`PRV_*`), `scenarios.verify`, T8, BOM P01b/P01c (modelo da alívio pendente: P-PRV-2).
- **N4** → Bomba trocada pela Schneider Subdrive Inline 1100 (tabela Q–H publicada, 1,2 cv, 40 °C), que entra como `TabulatedPumpCurve`. Shut-off, vazão mínima, faixa de setpoint e rendimento ficam marcados [H] (H-PUMP-3/5/6). A checagem de potência P_hid/η ≤ P2 foi incluída. SCALA2 e Smartpress ficam só como referência → `model/hydraulics.py`, T14c/T16, memória §3.7.
- **N5** → A purga do torso é publicada como faixa nominal–conservadora (vazão do regulador × 0,85, κ = 0,01, D × 20 nos trechos laminares). O enxágue do procedimento é dimensionado pelo limite conservador → `scenarios.torso_purge_range`, T18, memória do dosador §0/§4.1/§8.5.
- **N6** → Foi escolhido um plano de manutenção, e não um regulador de outro material: os alternativos avaliados (Maric, Griswold) não atendem à faixa de pressão ou ao porte. Verificação de vazão trimestral e troca anual dos cartuchos de POM (H-REG-4, justificada por cloro, temperatura ≤ 45 °C e dureza) → memória §3.8, BOM R95.

## Menores e correções de ferramenta

- **M-a** → Os `.whl` saíram da raiz e `*.whl` foi incluído no `.gitignore`.
- **M-b** → "tronco" virou "torso" em `model/viz3d.py` (zonas, rótulos e cores). A isenção correspondente saiu do teste de arquitetura.
- **M-c** → A margem da fria a 25 °C não se aplica mais (não há misturador). Isso está registrado na memória §4.2.
- **M-d** → `report.inject` agora calcula o anexo e os marcadores antes de abrir o arquivo para escrita. Antes, uma exceção truncava a memória.
- **M-e** → `results_configs.json` mantém a chave `mixer` só por compatibilidade com o gerador de pranchas (valor "nenhum").
- **Testes** → `tests/test_architecture.py` (trava e lista discreta, margem de queimadura, engates, acionamento com tolerância, faixa de purga, curva tabelada, alívio/VRP/potência) e `tests/test_published_numbers.py` (faixa de purga, tempo do procedimento, tabela T14d, novas chaves da BOM).

---

# Revisão R3 (achados de `review/REVIEW_3.md`)

## Crítico

- **C-1** → A garantia "nenhuma água acima de 45 °C" foi retirada. A memória agora diz que a trava limita o **ajuste**, não o transitório que o manual 925124 descreve ("poderá sair água com alta temperatura por alguns instantes"; estabilização em ~9 s). Diz também que no E27/E33 a trava é reversível pelo painel, sem senha, e que o corte do aparelho fica em 97 °C (erro 16).
  - **Proteção independente:** corte termoativado **ASSE 1062** (Cash Acme/RWC Heatguard ShowerSafe 24718: 47 ± 1 °C, 4,0 gpm, 1/2" NPT, latão sem chumbo) na entrada de **cada ramal**, a montante dos reguladores e do carretel de CIP. Cada corte é uma aresta `tafr_<ramal>` no grafo. A perda não é publicada: foram adotados 0,5 bar a 4,0 gpm [H-TAFR-1]. O setpoint e a bomba foram recalculados (T7, T8, T14c). Novo critério `tafr_ok`.
  - **Transitório:** limite conservador `scald_transient` [H-T-6], com T de pico e volume por cenário (T14e). Os picos passam do disparo, e o corte atua.
  - **Painel:** tampa com parafuso de segurança e instrução ao instalador (BOM A03b).
  - **Procedimento de uso:** esperar a estabilização antes de entrar e não fechar zonas sob o jato.
  - **Golpe:** o amortecedor de golpe passou a ser obrigatório, porque o disparo dos cortes é um fechamento rápido.
  - Arquivos: `model/hydraulics.py` (`TAFR_MODELS`, `tafr_element`, `tafr_count`), `model/scenarios.py` (`build_network`, `verify`, `scald_transient`), `model/report.py` (T14e e marcadores), `model/bom.py` (A03, A03b, A06, A07xx), `model/draw_hidraulico.py`, `model/draw_dosador.py`, memória hidráulica §1/§3.5/§4.2/§8/§10/§11, README.

## Importantes

- **I-1** → `docs/00_visao_geral.md`: sem misturador (excluído em N1), trava de 45 °C, cortes ASSE 1062 e "agulha ranhurada".
- **I-2** → A ressalva de Michaud foi restaurada (desaceleração concentrada no fim do curso, margem de 5×). `hammer_ok` agora usa $t_{ef} = 0{,}2\,t_c$ com o tempo **especificado** de fechamento, que passou a ser ≥ 2 s [H-GOLPE-1/2]. Com 1 s a margem fica no limite. O tempo exigido aparece na T8 → `scenarios.verify`, memória §3.5, BOM A04/A05.
- **2,7 L/min** → O dado de fonte foi restaurado: "Se o fluxo de água diminuir para menos de 2,7 L/min, o aquecedor desligará automaticamente" (manual 925124 §11b). Novo critério `heater_off_ok`, aplicado em todos os modos, inclusive o de serviço só pernas. Nenhum modo fica abaixo disso → memória §5.
- **Alívio (M-4)** → VRP em 2,9 bar e alívio em 3,5 bar (2,9 ≤ 3,5/1,2). A estática com a alívio totalmente aberta (+10 % [H-PRV-3]) fica ≤ 40 mca → `Params`, `verify`, T8, BOM P01b/P01c.

## Menores

- **M-1** → BOM A06: o texto "junto ao misturador" saiu; o item agora é obrigatório e fica no nicho técnico.
- **M-2** → Rótulo de revisão "R3" em `build_pranchas.py` e `build_memoria.py`. O orquestrador pediu "R2", mas o conteúdo publicado já inclui a R3. A tabela de equipamentos das pranchas ganhou a coluna de cortes ASSE 1062.
- **M-3** → "pernas pernas" corrigido na §3.8.
- **M-5** → `make all` foi rodado por último (testes, desenhos, 3D, PDF e XLSX mais novos que os `.md`).
- **M-6** → As menções restantes a "misturador termostático" são só exclusão explícita ou histórico. A chave de compatibilidade `mixer` saiu do `results_configs.json`.
- **Testes** → `test_independent_thermal_cutoff_in_every_branch_and_in_graph`, `test_no_absolute_45C_guarantee_in_docs` e asserções novas de golpe, alívio e desligamento em `tests/test_architecture.py`. Em `tests/test_published_numbers.py`: `test_r3_scald_protection_hammer_and_relief_published` e a chave `cortes_termicos` na BOM.
