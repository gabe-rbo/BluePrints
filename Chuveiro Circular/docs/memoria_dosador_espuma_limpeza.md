# Memória de cálculo: dosador mecânico, espuma/névoa e limpeza (purga + CIP)

Chuveiro espiral/cilíndrico com microjatos. Esta memória cobre o **dosador de aditivos 100 % mecânico** (sabonete e, como opção, ascorbato), a **análise de espuma e névoa**, a **proteção contra refluxo** e a **limpeza** (purga após o uso de sabonete e CIP com ácido cítrico).

**Rótulos usados em todo o texto**
- **[FONTE+URL]**: dado lido numa fonte nesta sessão ou nos relatórios 01–03, com a URL ao lado.
- **[CALC]**: derivação ou número calculado aqui. Reproduzível em `model/dosing.py` e `model/foam.py`.
- **[HIPÓTESE]**: valor assumido. Inclui correlações clássicas de livro que **não** reconsultei nesta sessão. Validar em bancada.

**Arquivos**
- `model/dosing.py`: dosador, purga (modelos de referência) e CIP.
- `model/foam.py`: tensão superficial, jatos e espuma.
- `model/scenarios.py`: ramal do torso com o dosador **dentro do grafo hidráulico** (`build_network`), purga na geometria real (`torso_purge`, `branch_flush_paths`) e CIP por ramal (`cip_plan`).
- Testes: `model/tests/test_dosing.py`, `model/tests/test_foam.py`, `tests/test_architecture.py` e `tests/test_published_numbers.py`. Rodar com `python -m pytest` na raiz.
- `model/draw_dosador.py`: SVGs em `drawings/dosador/`.

**Números.** Os números que dependem da hidráulica ou do `config.toml` (vazão e pressão do torso, faixa válida, purga, CIP, tabelas 1.3, 1.4, 2.3, 8.3 e 8.5) ficam entre marcadores e são regenerados por `python model/report.py --inject docs/memoria_hidraulica_termica.md`. As tabelas 2.1, 2.6 e a seção 4.4 são saídas de `foam.py`/`dosing.py` que não dependem da instalação.

**Nomenclatura.** **Torso** = zona de bicos entre o quadril e 0,80 H; **linha principal** = tubulação SPLIT → aquecedor (travado em 45 °C) → linha quente → DIST. ("Tronco" não é mais usado.)

**Contexto geométrico e hidráulico.** `model/geometry.py`, configuração `espiral_1p`: o torso tem <!-- a:n_torso_1p -->7<!-- /a --> bicos × 1 L/min em <!-- a:torso_narcs_1p -->2<!-- /a --> arcos (z = <!-- a:torso_z_1p -->1,14–1,39 m<!-- /a -->), alimentados pelo centro por um **ramal próprio** com reguladores que impõem <!-- a:Q_torso_1p -->7,0<!-- /a --> L/min (2p: <!-- a:Q_torso_2p -->11,0<!-- /a --> L/min). Vazões totais: micro <!-- a:Q_micro_1p -->18,0<!-- /a --> L/min, tudo aberto <!-- a:Q_all_1p -->32,5<!-- /a --> L/min (1p).

---

## 0. Decisões, em uma página

| Item | Decisão | Motivo principal |
|---|---|---|
| Arquitetura | **(d) Keg de bolsa + venturi de Herschel + orifício variável de aresta viva (agulha com ranhura em V perfilada)**, acionado por came e alavanca de chopeira | Dose proporcional à vazão, independente da temperatura, nenhuma eletricidade |
| Onde sai o sabonete | **Só no torso**, por um **ramal próprio** (registro de serviço, retenção EC, reguladores, carretel de CIP, venturi, misturador estático, AVB). Nunca no teto, ombros, diagonais ou pernas | Concentração maior com o mesmo consumo; longe do rosto; o venturi vê só a vazão do torso, **imposta pelos reguladores** (revisão C2) |
| Concentração | **0 a 2000 ppm (v/v) de produto na água do torso**, alavanca linear, padrão ~1000 ppm | Ver 1.1 |
| Espuma/névoa | **Não há "nuvem de espuma".** Espuma rala na pele, leve ou nula no ralo; névoa ensaboada inalada < 1 µg por banho | Ver sec. 2 |
| Refluxo do sabonete | AVB no ponto alto do ramal do torso, a jusante da última válvula; retenção dupla EC no ramal (a montante dos reguladores); retenção dupla de esfera na injeção; retenção na entrada do casco; obturador OFF com vedação positiva; separação atmosférica natural nos bicos | Sabonete diluído ≈ categoria 3 (EN 1717:2000) |
| Purga | Na geometria **real** do ramal do torso, de 2000 a 1 ppm: **faixa <!-- a:purga_faixa_1p -->1,7–3,3 L<!-- /a -->** em 1p (<!-- a:purga_faixa_2p -->3,1–5,6 L<!-- /a --> em 2p), do nominal ao limite conservador (reguladores −15 %, κ = 0,01, dispersão ×20 na transição). Procedimento dimensionado pelo limite conservador: **enxágue de <!-- a:purga_tproc_1p -->35<!-- /a --> s** com água limpa após o sabonete (1p; <!-- a:purga_tproc_2p -->40<!-- /a --> s em 2p) | Ver 4.1 (revisões I6 e N5) |
| CIP | **Unidade de serviço DESCONECTADA da rede**: balde com cítrico 0,5 % m/v + bomba portátil. O plugue da mangueira tem **perfil chaveado e retenção** e só acopla no **soquete do lado do ramo**, que fica exposto quando o carretel sai; o lado potável é **rosca G1/2** e não aceita o plugue. Trimestral; <!-- a:cip_V_1p -->65<!-- /a --> L de solução e <!-- a:cip_m_1p -->325<!-- /a --> g de ácido por ciclo (1p híbrido) | Separação **geométrica**, não só procedimental (revisões C3 e N2). O Módulo T foi **removido** |
| Materiais a jusante do carretel de CIP | Inox 316L, PP, PFA/PTFE, FKM, EPDM, silicone, PEX-b, PPSU; latão só **DZR CW602N**; **nada de POM** (inclusive no AVB) | Ver 4.4 (revisão I7). Os cartuchos de POM dos reguladores ficam **a montante** do carretel |

---

## 1. Dosador mecânico

### 1.1 Concentração-alvo (revisão do relatório 03)

O relatório 03 propôs de 200 a 600 ppm de produto em **toda** a vazão, ou seja, 3 a 9 mL/min a 15 L/min. Revisão:

- **Dados de CMC.** CAPB em água: CMC = 0,28 mM. Com NaCl 0,01 M, a CMC sobe para 0,89 mM [FONTE: Staszak et al., Tab. 1, https://pmc.ncbi.nlm.nih.gov/articles/PMC4331618]. SLES-2EO: CMC = 3 mM; SLES-3EO: 1,3 mM [FONTE: Zumpano et al., Colloids Surf. A 686 (2024) 133375, https://iris.uniroma1.it/retrieve/38bffa23-c7d3-43b3-bc04-80714602fa12/Zumpano_Sodium-lauryl-ether_2024.pdf].
- **Produto típico** [HIPÓTESE]: 10 % de SLES e 3 % de CAPB. Para 1000 ppm de produto, isso dá $c_\text{tot} = 0{,}36$ mM.
- **CMC da mistura** (Rubingh, $\beta=-3$ [HIPÓTESE]): 0,90 mM [CALC]. A faixa plausível vai de 0,28 a 1,9 mM ($\beta$ de 0 a −6; CMC do SLES de 1,3 a 3 mM). Ver a tabela 2.1.
- **Conclusão** [CALC]. Os 200–600 ppm na vazão total deixam a água a c/CMC ≈ 0,08–0,25, com γ ≈ 44–50 mN/m: limpeza fraca. Se o **mesmo fluxo de produto** (≈ 7 mL/min) for só para o torso (<!-- a:Q_torso_1p -->7,0<!-- /a --> L/min em 1p), o torso fica com **1000 ppm**, c/CMC ≈ 0,4 (0,19–1,3 conforme os parâmetros) e γ_eq ≈ 36 mN/m.
- **Faixa adotada**: 0 a 2000 ppm na zona, com padrão perto de 1000 ppm. Consumo de 7 mL/min × 2 min = 14 mL de produto por banho, o que é comparável ao uso manual [HIPÓTESE: 5–15 mL]. A bolsa de 1,5 L de sabonete 1:4 dura cerca de 21 banhos a 1000 ppm, 43 a 500 ppm e 14 a 1500 ppm.

### 1.2 Comparação das arquiteturas

Notação: $Q$ é a vazão da zona; $q$ é a vazão do aditivo pré-diluído; $\varphi$ é a fração volumétrica de produto no aditivo; $c=\varphi q/(Q+q)$ é a concentração em ppm v/v de produto. Os bicos são orifícios, logo $p_\text{bico}=K_nQ^2$.

#### (a) Venturi com reservatório aberto e válvula-agulha ou capilar

Com garganta a $p_t = p_\text{jus} - (1-\lambda)\Delta p_v$, onde $\lambda$ é a perda permanente e $\Delta p_v = c_vQ^2$, a pressão disponível para succionar é

$$\Delta p_s = \rho_a g h_r + \big[(1-\lambda)c_v - K_n\big]Q^2 .$$

São dois defeitos [CALC]:

1. **Mau condicionamento.** $\Delta p_s$ é a diferença de dois termos grandes, ambos proporcionais a $Q^2$. O número de condição em relação ao estado dos bicos é

$$\kappa=\left|\frac{\partial\ln\Delta p_s}{\partial\ln K_n}\right|=\frac{K_nQ^2}{(1-\lambda)\Delta p_v-K_nQ^2}.$$

Com 20 % de folga, $\kappa=5$. Assim, 10 % de calcário nos bicos ($dK/K\approx+0{,}2$) mudam a dose em cerca de 50 %. O teste `test_venturi_open_reservoir_ill_conditioned` verifica que $\kappa=9$ com 10 % de folga.

2. **Custo de pressão.** Para que a garganta fique abaixo da atmosfera com bicos a 0,3 bar, é preciso $\Delta p_v\gtrsim 42$ kPa, com perda permanente de 6,4 kPa e garganta de Ø4,0 mm [CALC]. O termo $\rho g h_r$, que é constante, quebra a proporcionalidade em vazão baixa e sifona quando o chuveiro está parado.

Com capilar laminar ($q=\pi d^4\Delta p/128\mu L$), a dose também passa a ser $\propto 1/\mu(T)$, e a viscosidade varia cerca de 2× entre banheiro frio e quente.

#### (b) Keg de bolsa com placa de orifício na linha

A bolsa fica imersa em água tomada a **montante** da placa. A saída passa por um orifício e vai para **jusante** da placa. A hidrostática se cancela, sobrando só $(\rho_a-\rho_w)g\Delta z\approx 0{,}7$ Pa/cm [CALC]. O diferencial $\Delta p_\text{placa}=\rho_wQ^2(1-\beta^4)/(2C^2A^2)$ não depende do estado dos bicos, logo $\kappa=0$.

**Proporcionalidade.** No regime de orifício,

$$q = C_{d,a}A_a\sqrt{\tfrac{2\Delta p}{\rho_a}} \;\Rightarrow\; \frac{q}{Q}=\frac{C_{d,a}A_a}{C_{d,o}A_o}\sqrt{\frac{\rho_w(1-\beta^4)}{\rho_a}}=\text{const}.$$

Isso só vale se $C_{d,a}$ não depender de $Re$. Usando o termo viscoso de Lichtarowicz et al. (1965), na forma citada por Lefebvre [HIPÓTESE: correlação de livro, extrapolada para L/D < 2],

$$\frac1{C_d}=\frac1{C_{d\infty}}+\frac{B}{Re},\quad B=20\left(1+2{,}25\frac{L}{D_h}\right),\quad Re=\frac{D_h\sqrt{2\Delta p\,\rho_a}}{\mu_a}.$$

- **Limite turbulento** ($Re\gg B$): $C_d\to C_{d\infty}$, $q\propto\sqrt{\Delta p}\propto Q$. A dose é constante.
- **Limite laminar** ($Re\ll B$): $C_d\approx Re/B$, logo $q=\dfrac{D_h A}{B\mu}\,2\Delta p\propto\Delta p\propto Q^2$. Então $c\propto Q$ e a proporcionalidade se perde. É a forma de Hagen-Poiseuille. Os testes `test_cd_low_Re_gives_laminar_law` (inclinação 1,00) e `test_cd_high_Re_gives_orifice_law` (inclinação 0,50) cobrem os dois limites.
- **Condição de projeto** [CALC]: o erro de dose fica abaixo de $\varepsilon$ se

$$Re \ge C_{d\infty}B\,\frac{1-\varepsilon}{\varepsilon}.$$

Com L/D = 0,2: $Re\ge 336$ para 5 % e $Re\ge 159$ para 10 %.
- **Invariante útil.** Numa fenda anular, $Re_h = \rho q/(C_d\pi R\mu)$ **não depende de Δp**: só o perímetro molhado e $q$ contam. Daí a escolha de uma seção de perímetro mínimo (ver (d)) e de pré-diluição, que aumenta $q$ e baixa $\mu$.
- **Ohnesorge.** A injeção é submersa e miscível, então não há interface livre e $Oh=\mu/\sqrt{\rho\sigma D}$ não governa a descarga (σ interfacial ≈ 0). Só importaria se o aditivo gotejasse através de ar, o que não é o caso. O grupo que governa é $Re$; $Oh$ entra só nos jatos (sec. 2).

**Defeito da placa:** a perda permanente é de cerca de $(1-\beta^{1{,}9})\Delta p$, ou 7,5 kPa para 10 kPa de diferencial (furo de Ø7,26 mm) [CALC]. Em instalação por gravidade (0,2 bar), isso pesa.

#### (c) Dosador hidráulico de pistão (Dosatron, MixRite)

- **Faixas de catálogo** [FONTE: relatório 02, https://tefentech.com/wp-content/uploads/2024/06/Pump_catalog_mixrite_EN_A4_-EN-3_24_v12.pdf]: MixRite 1 opera de 0,1 a 1 % entre 20 e 1000 L/h, com pressão mínima de 0,2 bar. Dosatron D3 opera de 0,07 a 10 %, entre 0,3 e 6 bar, com perda de 0,3 a 1,9 bar segundo a tabela do relatório 02.
- **Encaixe**: a razão de 0,5 a 1 % de sabonete 1:1 cabe no MixRite 1, e $Q$ de 7 L/min (420 L/h) cabe na faixa.
- **Contras**: perda de carga de décimos de bar (só em gráfico), pulsação e estalo do pistão, tamanho e custo. A razão se ajusta por anel rotativo, não por alavanca linear, e as válvulas internas colam com sabonete seco.
- **Veredito**: é a melhor opção **só** para instalação pressurizada (≥ 2 bar), e fica como **plano B**.

#### (d) Escolhida: keg + venturi de Herschel + orifício variável de perímetro mínimo

- **Diferencial**: em vez da placa de (b), um **venturi clássico** com tomada de alta a montante (vai ao casco) e injeção na garganta. O diferencial continua $\propto Q^2$, mas a perda permanente cai para cerca de 15 % dele [HIPÓTESE: ordem ISO 5167-4]. Ficam **1,5 kPa** contra 7,5 kPa da placa.
- **Orifício variável**: uma agulha cilíndrica de Ø4 h5 com **ranhura em V de 90°** de profundidade perfilada $\delta(z)$ desliza numa **lâmina-sede de 0,10 mm** de aresta viva. A passagem é triangular, com $D_h\approx0{,}83\,\delta$, de 3 a 5× maior que a fenda $2h$ de uma agulha anular de mesma área. Com isso $Re$ fica alto e o regime de orifício se mantém até aberturas pequenas.

### 1.3 Projeto numérico (configuração 1p, ramal do torso)

O venturi é projetado para a **vazão regulada** do torso, que vem de `scenarios.Params.Q_branch("torso")`; a pressão vem da solução hidráulica (`scenarios.design()['torso']`), não de hipótese (revisão I3).

<!-- b:dos_projeto -->
| Grandeza | Valor | Rótulo |
|---|---|---|
| $Q_\text{ref}$ (vazão REGULADA do torso) | 7,0 L/min (±15 % do regulador) | scenarios.py |
| Venturi | DN15 (D₁ = 15 mm), garganta **Ø5,76 mm**, β = 0,384, $C_v$ = 0,985 | [CALC] |
| $\Delta p_v$ | 10,0 kPa em $Q_\text{ref}$; 1,84 kPa a 3 L/min | [CALC] |
| Perda permanente (no grafo hidráulico) | 1,50 kPa em $Q_\text{ref}$ | [CALC/HIPÓTESE λ = 0,15] |
| Pressão nos bicos do torso (hidráulica) | 0,59 bar; entrada do venturi 0,79 bar | [CALC, scenarios] |
| $q_\text{max}$ | 70,7 mL/min de diluído para 2000 ppm | [CALC] |
| Agulha | Ø4 h5, ranhura V 90°, curso útil 6,0 mm, $\delta_\text{max}$ = **0,696 mm** | [CALC] |
| Came | arquimediano, $z = 0,1154\,\text{mm/°}\,(\theta-8°)$ | [CALC] |
| $Re$ na agulha | 470 (θ = 10°) a 2476 (θ = 60°) em $Q_\text{ref}$ | [CALC] |
| Configuração 2p | Q_ref = 11,0 L/min: garganta Ø7,17 mm, $q_\text{max}$ = 111 mL/min, δ_max = 0,883 mm (outro inserto e outra agulha) | [CALC] |
<!-- /b -->

### 1.4 Curva dose(θ, Q, T)

**Modelo** (`GroovedNeedleDoser.q`), resolvido por ponto fixo:

$$q=C_d\!\big(Re(\delta(z(\theta)))\big)\,A(\delta(z(\theta)))\sqrt{\frac{2\,[\Delta p_v(Q,T)-p_\text{crack}-\Delta p_\text{linha}(q)]}{\rho_a(\varphi,T_a)}},$$

com $\Delta p_\text{linha}=128\mu_aLq/(\pi d^4)$ (tubo de 4 mm × 0,25 m: 86 Pa no máximo) e $c=\varphi q/(Q+q)$.

**Viscosidade** [HIPÓTESE estrutural]:
- Para φ ≤ 0,35, as micelas são esféricas: $\mu=\mu_w(T)\,[1+2{,}5F+6{,}2F^2]\,f_\text{pol}$, com $F=1{,}5\,w_\text{ativo}\varphi$ (Batchelor).
- Para φ > 0,35, a interpolação é log-linear até o concentrado: 5 Pa·s a 25 °C, com Arrhenius $E_a$ = 60 kJ/mol.
- $\mu_w$ segue Vogel (props.py).

**Tabela de c [ppm]** (água a 38 °C, aditivo a 25 °C, perfil de 1p) [CALC; mesma tabela em `drawings/dosador/curva_dose.svg`]:

<!-- b:dose_tabela -->
| θ \ Q [L/min] | 3 | 5 | 7 | 10 | 14 | 20 |
|---|---|---|---|---|---|---|
| 10° | 69 | 75 | 78 | 80 | 81 | 82 |
| 20° | 441 | 459 | 465 | 469 | 472 | 473 |
| 34° | 964 | 995 | 1005 | 1012 | 1015 | 1018 |
| 47° | 1446 | 1490 | 1504 | 1513 | 1518 | 1521 |
| 60° | 1925 | 1982 | 2000 | 2011 | 2018 | 2022 |
<!-- /b -->

**Sensibilidades** [CALC]:
- **Temperatura do aditivo** (15 a 35 °C): ±0,4 %.
- **Temperatura da água** (30 a 45 °C): ±0,1 %.
- **φ**: a dose escala linearmente (c ∝ φ). A dose se calibra trocando a diluição.
- **Viscosidade 4× maior que a modelada** sem recalibrar, isto é, o perfil projetado para 1,1 mPa·s operando com 4,4 mPa·s: −4 % a θ = 34° e −20 % a θ = 10°. **A incerteza de viscosidade afeta sobretudo o início da escala.** Medir μ do diluído real (copo Ford, ou o próprio dosador, ver 1.8) e, se preciso, regerar o perfil (`DoserDesign(prod=...)`).

**Envelope de proporcionalidade.** É o conjunto de pontos com erro ≤ 10 % em relação à reta definida em 7 L/min [CALC, `proportional_envelope`]: vale para θ ≥ 15° em toda a faixa de 2,5 a 25 L/min, e para θ de 10 a 12° só acima de 3–4 L/min. Com tolerância de ±5 %, vale entre 3 (ou 4) e 25 L/min para θ ≥ 12°. Abaixo de cerca de 3 L/min o diferencial cai a menos de 1,8 kPa e o regime de orifício se perde.

### 1.5 Perfil da agulha: derivação

**Por que não um cone.** Uma agulha cônica de semi-ângulo α numa sede de raio $R_s$, recuada $z$, tem área mínima (superfície de cone truncado normal à parede)

$$A=\pi s(2R_s-s\cos\alpha),\qquad s=z\sin\alpha .$$

A área é **quadrática e côncava** em $z$. Com $R_s$ = 0,75 mm e α = 10°, o desvio da reta chega a **16 %** do fundo de escala [CALC, `test_cone_is_not_linear_paraboloid_is`].

**Agulha anular linear.** Impondo $\pi(R_s^2-r^2)=A_\max z/s$, obtém-se o paraboloide

$$r(z)=\sqrt{R_s^2-\frac{A_\max}{\pi s}z}.$$

Ele é linear em área, mas tem $D_h=2h$ pequeno, logo $Re$ baixo: a dose cai em vazão baixa.

**Ranhura em V adotada.** A área exata da passagem é o triângulo apex–P₊–P₋ mais o segmento circular além da corda:

$$A(\delta)=\tfrac12(x_P-x_0)\,2y_P+\tfrac12R^2(\vartheta-\sin\vartheta),$$

com $x_0=R-\delta$, $s=-x_0\cos\frac\gamma2+\sqrt{x_0^2\cos^2\frac\gamma2-(x_0^2-R^2)}$, $(x_P,y_P)=(x_0+s\cos\frac\gamma2,\ s\sin\frac\gamma2)$ e $\vartheta=2\,\text{atan2}(y_P,x_P)$. Para δ ≪ R, $A\to\delta^2\tan\frac\gamma2$. A fórmula foi verificada por integração em grade (erro < 0,5 %).

**Condição de linearidade.** O came é linear, $z=k(\theta-\theta_0)$, e $\delta(z)$ é a raiz de

$$C_d\big(Re(D_h(\delta))\big)\,A(\delta)\,V_\text{ef}=q_\max\frac{z}{s_\text{curso}},$$

resolvida em 400 pontos (`_design_profile`). Sem a correção viscosa, $\delta\approx\sqrt{A_\max z/s}$ (perfil $\propto\sqrt z$). Com μ ≈ 1,1 mPa·s as duas curvas quase coincidem, porque Re ≥ 470.

**Cotas** (perfil completo em `agulha_perfil.svg`):

| z [mm] | 0 | 0,5 | 1,0 | 1,5 | 2,0 | 2,5 | 3,0 | 3,5 | 4,0 | 4,5 | 5,0 | 5,5 | 6,0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| δ [mm] | 0 | 0,197 | 0,279 | 0,342 | 0,395 | 0,443 | 0,487 | 0,527 | 0,564 | 0,600 | 0,633 | 0,666 | 0,696 |

**Fabricação.** Retificar a ranhura por CNC (rebolo de 90°) com tolerância de ±5 µm em δ. Rugosidade Ra ≤ 0,4 µm. Lâmina-sede em inox 316L de 0,10 mm, furo Ø4,00 H6, aresta sem rebarba. A folga diametral pino/furo de 5 a 10 µm dá vazamento laminar de cerca de 0,15 mL/min a 10 kPa, ou 0,2 % de $q_\max$ [CALC].

### 1.6 Mecanismo da alavanca (chopeira)

Ver `dosador_corte.svg` e `dosador_explodida.svg`.

1. **OFF com vedação positiva.** O obturador com O-ring FKM de face fica na câmara A (aditivo, alta pressão) e assenta na face de montante da lâmina-sede. Assim Δp **empurra o obturador contra a sede** e a vedação é assistida por pressão: 7,9 N a 4 bar em Ø5. A mola só precisa garantir a compressão do O-ring com Δp = 0: $F_0\ge1{,}5\times0{,}5\,\text{N/mm}\times\pi\cdot5\,\text{mm}\approx12$ N [CALC/HIPÓTESE da força de linha do O-ring]. No pré-curso (0–8°) o obturador sai da face mas a parte lisa do pino ainda está na lâmina, então o OFF tem duas barreiras.
2. **Mola de retorno.** A mola de compressão inox (F₀ ≈ 12 N) fecha a agulha sempre. Se a articulação quebrar, a agulha fecha (falha segura). Uma mola torsional leve centra a alavanca.
3. **Catraca e trava hidráulica.** A catraca tem dentes a cada 5°. A dose é linear e discretizada em cerca de 10 passos de aproximadamente 200 ppm. A lingueta é mantida engatada por um **pistão Ø16 alimentado pela pressão de montante**: 2,0 N a 0,1 bar [CALC]. **Ao fechar o chuveiro a pressão cai, a lingueta solta e as molas levam a alavanca a OFF**, de modo que nunca sobra dose armada com a linha parada. Para reduzir a dose: gatilho no punho.
4. **FLUSH (empurrar para trás, momentâneo).** Um segundo lóbulo do came leva a agulha ao curso máximo e desloca a **válvula-lançadeira**: a câmara A passa a ser alimentada por água limpa da tomada de alta em vez da bolsa. A água a cerca de $q_\max$ lava a ranhura, as esferas de retenção e o bocal de injeção. Uso: 5 s após cada recarga e semanalmente.
5. **Torque.** (12 N de mola + 3 N do O-ring da haste + 5 N de Δp na haste a 4 bar) × 12 mm de came ≈ 0,24 N·m, ou cerca de 4 N no punho de 60 mm [CALC].
6. **Recarga.** Fechar a válvula de isolamento do casco, aliviar pelo purgador, abrir a tampa baioneta e trocar a bolsa (liner descartável de LLDPE com 1,5 L de sabonete 1:4). Fechar, abrir a água e **purgar o ar pelo topo**. Com o casco sem ar, a compliância é a da água e do aço, cerca de 0,05 mL por 0,5 bar. **O gotejamento após o fechamento fica abaixo de 0,1 mL.** Com uma bolha de 20 mL seriam cerca de 7 mL, por isso a purga de ar é obrigatória [CALC].
7. **Higiene do casco.** A água do casco é um ramo morto morno. A retenção de entrada faz dele um **sumidouro**: essa água nunca volta à linha. Volume ≤ volume consumido da bolsa, idade ≤ intervalo de recarga, e vai ao esgoto na recarga.

### 1.7 Ascorbato e "segundo reservatório": NÃO adotados

O antigo **Módulo T** (keg de 0,5 L com venturi na linha principal, orifícios OFF / ascorbato / CIP) foi **removido** na revisão C3: ele injetava cítrico a 40 % na linha principal protegido só por uma retenção dupla EC, que a EN 1717 aceita apenas para categorias 1–2. O ascorbato de sódio (≈ 2,8 g por g de cloro [FONTE: USDA, https://www.fs.usda.gov/t-d/pubs/html/05231301/05231301.html]) tem benefício dermatológico não demonstrado; se um dia for desejado, terá de entrar pelo próprio ramal do torso, com a mesma proteção do sabonete (AVB + EC). A função `dosing.ascorbate_dose` fica só como análise.

### 1.8 Calibração em bancada (sem eletrônica)

1. Pesar a bolsa antes e depois de 60 s de operação em θ = 34° e θ = 60°, com $Q$ medido por balde e cronômetro.
2. Ajustar φ até c(60°) = 2000 ppm.
3. Repetir em 3 e 12 L/min e conferir o erro de proporcionalidade (meta ≤ 6 %).
4. O mesmo ensaio a θ = 10° mede o efeito da viscosidade.

---

## 2. Espuma e névoa: existe "nuvem de espuma"?

### 2.1 Tensão superficial de equilíbrio (Szyszkowski)

$$\gamma=\gamma_0-nRT\Gamma_\infty\ln\Big(1+\frac cA\Big),\quad c<\text{CMC};\qquad \gamma=\gamma_\text{CMC},\quad c\ge\text{CMC}.$$

**CAPB** [FONTE: PMC4331618, Tab. 1]: $A$ = 4,65·10⁻⁸ mol/dm³, $B_{Sz}$ = 5,67·10⁻² e $\Gamma_\infty$ = 1,66·10⁻⁶ mol/m². A consistência $B=RT\Gamma_\infty/\gamma_0$ = 0,0565 foi verificada em teste; o γ resultante na CMC é de cerca de 36 mN/m.

**SLES-2EO**: CMC da fonte (3 mM). $\gamma_\text{CMC}$ = 34 mN/m e $\Gamma_\infty$ = 2,5·10⁻⁶ são [HIPÓTESE].

**Mistura**: Rubingh com β = −3, $\gamma_\text{CMC,mix}$ = 31 mN/m e $\Gamma_\infty$ = 2·10⁻⁶ [HIPÓTESE].

| ppm de produto (zona) | 200 | 500 | 1000 | 1500 | 2000 |
|---|---|---|---|---|---|
| ativo [mg/L] | 27 | 67 | 134 | 201 | 268 |
| c/CMC_mix (β = −3) | 0,08 | 0,20 | 0,40 | 0,60 | 0,80 |
| γ_eq [mN/m] | 44,0 | 39,3 | 35,7 | 33,6 | 32,2 |
| τ_D = (Γ_eq/c)²/D [s] | 1,5 | 0,25 | 0,061 | 0,027 | 0,015 |

**Faixa de c/CMC a 1000 ppm** [CALC]: de 0,19 (CMC do SLES = 3 mM, β = 0) a 1,31 (1,3 mM, β = −6). A conclusão "espuma rala, sem nuvem" vale em toda a faixa (ver 2.6).

### 2.2 Tensão superficial dinâmica: o jato "não vê" o sabonete

Pela adsorção difusiva (Ward–Tordai, tempo curto), $\Gamma(t)=2c\sqrt{Dt/\pi}$, saturando em $\Gamma_\text{eq}$ [HIPÓTESE: interpolação exponencial; $D$ = 5·10⁻¹⁰ m²/s]. A equação de estado é $\gamma=\gamma_0+RT\Gamma_\infty\ln(1-\Gamma/\Gamma_\infty)$.

A idade da superfície do jato no impacto, $t=L/v$, vai de 15 a 66 ms. Nesse tempo, a 1000 ppm, **γ_dyn = 64–67 mN/m**, contra 68–70 da água pura e 35,7 de equilíbrio [CALC]. Por isso a quebra do jato e o tamanho das gotas são praticamente os da água. O sabonete só age na pele, onde as lamelas vivem de 0,1 a 1 s ≫ τ_D.

### 2.3 Jatos (microjato de 1 L/min, $C_v$ = 0,95 [HIPÓTESE], 38 °C, γ_dyn)

Definições: $We_l=\rho v^2d/\sigma$, $We_g=\rho_gv^2d/\sigma$, $Oh=\mu/\sqrt{\rho\sigma d}$.

Critérios de regime de Reitz (1978) [HIPÓTESE: limiares de literatura]: Rayleigh se $We_g<\max(0{,}4;\,1{,}2+3{,}41\,Oh^{0,9})$; 1º regime induzido pelo vento se $We_g$ < 13; 2º regime se < 40,3; atomização acima disso.

Comprimento de quebra:
- **Laminar** (Grant & Middleman): $L/d=19{,}5[\sqrt{We}(1+3Oh)]^{0,85}$.
- **Turbulento desenvolvido** (Sallam et al.): $L/d=8{,}51\,We^{0,32}$ [HIPÓTESE].

Gota de Rayleigh: $\lambda=(\pi/0{,}697)\sqrt{1+3Oh/\sqrt2}\,d$ e $D=(1{,}5\lambda d^2)^{1/3}\to1{,}89\,d$ [CALC].

<!-- b:jatos -->
| p_bico [bar] | v [m/s] | d [mm] | We_l | We_g (ρ_ar BH) | Re | Oh | regime | D_gota [mm] | We_gota → quebra 2ª? |
|---|---|---|---|---|---|---|---|---|---|
| 0,2 | 6,0 | 1,88 | 1060 | 1,1 | 16591 | 0,0020 | Rayleigh | 3,55 | 2,2, não |
| 0,5 | 9,5 | 1,49 | 2068 | 2,2 | 20862 | 0,0022 | 1o induzido pelo vento | 2,82 | 4,2, não |
| 1,0 | 13,5 | 1,25 | 3438 | 3,7 | 24809 | 0,0024 | 1o induzido pelo vento | 2,37 | 7,0, não |
| 2,0 | 19,1 | 1,05 | 5726 | 6,2 | 29503 | 0,0026 | 1o induzido pelo vento | 2,00 | 11,7, não |
| 3,0 | 23,4 | 0,95 | 7723 | 8,3 | 32650 | 0,0027 | 1o induzido pelo vento | 1,80 | 15,7, **sim** |
| 4,0 | 27,0 | 0,89 | 9552 | 10,3 | 35085 | 0,0028 | 1o induzido pelo vento | 1,68 | 19,5, **sim** |
<!-- /b -->

$We_g$ usa a densidade do ar em BH (91,7 kPa, 25 °C): 1,07 kg/m³ (revisão M5; antes 1,15). Na pressão real dos bicos do torso (<!-- a:dos_pn_1p -->0,59<!-- /a --> bar) não há quebra secundária.

**Leitura** [CALC]:
- **Nenhum microjato atomiza** ($We_g$ ≤ 11 ≪ 40). Isso vale em toda a faixa de 0,5 a 1,5 L/min e 0,2 a 4 bar (`test_regime_never_atomization_for_microjets`).
- **Bocal curto** (escoamento pouco desenvolvido): o jato chega à pele (a 0,40 m) como **coluna intacta**.
- **Bocal longo e turbulento**: chega como **cadeia de gotas de 1,7 a 3,6 mm**.
- **Acima de cerca de 2 bar** (limiar $We_{gota}$ ≈ 12, tabela acima), as gotas sofrem **quebra secundária tipo saco** antes da pele. Formam-se fragmentos sub-milimétricos e uma cauda fina: é o único caminho de "névoa" vindo dos jatos, e o sabonete não o altera, porque γ_dyn ≈ água.
- **Efeito de σ** (contraintuitivo): γ menor **alonga** o jato intacto no regime capilar, pois $t_b\sim\sqrt{\rho d^3/\sigma}$ (`test_lower_sigma_lengthens_rayleigh_breakup`). O sabonete não encurta a quebra.

### 2.4 Jatos fortes do modo híbrido (cone ou leque)

Bico de cone (pressure-swirl), pela correlação de Lefebvre [HIPÓTESE: livro]:

$$SMD=2{,}25\,\sigma^{0,25}\mu^{0,25}\dot m^{0,25}\Delta p^{-0,5}\rho_A^{-0,25}.$$

A 3 L/min, o SMD é de 269 µm a 1 bar, 155 µm a 3 bar e 131 µm a 3 bar com σ = 35 mN/m. **Isso já é spray**, com cauda < 50 µm. Se forem de cone ou leque, **sabonete nunca nesses jatos.** Se forem jatos sólidos maiores (4 L/min), o regime continua sendo o 1º induzido pelo vento.

### 2.5 Impacto na pele

- **Respingo em parede seca** (Mundo et al. 1995): respinga se $K=We^{0,5}Re^{0,25}>57{,}7$.
- **Respingo em filme** (Cossali et al. 1997): respinga se $We\,Oh^{-0,4}>2100+5880(h/D)^{1,44}$.
- [HIPÓTESE: limiares de literatura]. Pelos números da sec. 2.3, K vai de 596 a 2158 e o critério de filme dá de 2,8·10⁴ a 2,2·10⁵, contra um limiar de cerca de 2,3·10³ [CALC].
- **O respingo é certo, com ou sem sabonete.** As gotas secundárias são da ordem de 10⁻¹ D (100–500 µm) [HIPÓTESE], sedimentam em menos de 1 s e não são respiráveis.

### 2.6 Arraste de ar e espuma

**Arraste de ar.** A velocidade de incepção de um jato mergulhante em água é de cerca de 1 m/s [HIPÓTESE: literatura]. Como v vai de 6 a 27 m/s, **sempre** há arraste de ar no filme da pele.

**O filme é fino** (0,1–0,5 mm) e é renovado a cerca de 1 L/min por bico. As bolhas sobem e o filme escoa, então **não há volume onde a espuma se acumule.**

**Sobrevivência das bolhas** (inibição de coalescência de Marangoni): classificador logístico em $\ln(c/\text{CMC})$, centrado em 0,3 CMC [HIPÓTESE fenomenológica]. As probabilidades da tabela são um **índice de classificação**, não uma frequência medida.

| ppm na zona | 200 | 500 | 1000 | 1500 | 2000 | 3000 |
|---|---|---|---|---|---|---|
| P(espuma na pele) | 0,07 | 0,31 | 0,64 | 0,80 | 0,88 | 0,94 |
| ppm no ralo (×7/32,5) | 43 | 108 | 215 | 323 | 431 | 646 |
| P(espuma no ralo) | 0,00 | 0,02 | 0,08 | 0,16 | 0,25 | 0,43 |

**Ralo.** A diluição $c_\text{ralo}=c_\text{zona}\,Q_z/Q_\text{tot}$ conserva a massa. O escoamento cai no ralo e forma uma poça com mergulho: é o único lugar de acúmulo. Com 1000 ppm na zona, o ralo fica a c/CMC ≈ 0,09, com espuma leve ou nula. A 3000 ppm, que fica fora da faixa da alavanca, já há espuma visível no ralo.

**Ensaio para fechar a hipótese.** Agitar 100 mL da diluição real (200, 1000 e 2000 ppm em água de BH a 38 °C) em proveta de 250 mL, 10 inversões, e medir a altura da espuma a 0 s e a 30 s (Ross-Miles simplificado). Ajustar $c_t$ e a largura do classificador.

### 2.7 Névoa ensaboada inalada e olhos

**Inalação.** O coeficiente de partição água→ar medido num chuveiro é de 1,13·10⁻⁵ L/m³ (B. diminuta) e 8,3·10⁻⁶ L/m³ (P. aeruginosa), com fração respirável > 94 % [FONTE: Chattopadhyay et al., J. Aerosol Sci. 2017, https://pmc.ncbi.nlm.nih.gov/articles/PMC6178840]. Para um soluto não volátil, $C_\text{ar}=c_w\cdot PC$.

Com margem de 10× para microjatos e pressão maior, 0,6 m³/h de respiração e 2 min de sabonete, a dose inalada de ativo é **0,06 µg a 200 ppm, 0,30 µg a 1000 ppm e 0,61 µg a 2000 ppm** [CALC]. É desprezível, em ordens de grandeza abaixo de qualquer dose tópica.

**Olhos.** A água a 1000 ppm (0,013 % de ativo) ainda pode arder. Por isso o sabonete **não** vai para teto, ombros (anel a z = 1,75 m, mira acima do acrômio, perto do rosto) nem diagonais. O rosto recebe só respingo e escorrimento já diluídos.

### 2.8 Veredito

1. **Não há nuvem de espuma.** Espuma é uma estrutura de superfície e precisa de volume de líquido e de tempo, coisas que os jatos no ar não têm. Os microjatos não atomizam, e γ_dyn no jato fica perto da água.
2. **Espuma rala na pele** onde o jato bate, a partir de cerca de 500 ppm (c/CMC ≳ 0,2), intensa acima de cerca de 1500 ppm. É o efeito desejado.
3. **Espuma no ralo** só aparece acima de cerca de 2000 ppm na zona com o restante do chuveiro ligado. Se só o torso estivesse ligado (condição de serviço, não de uso), o ralo ficaria com a concentração do torso e terá espuma a partir de cerca de 1000 ppm. É inofensiva.
4. **Névoa ensaboada respirável**: menos de 1 µg por banho. Os fragmentos finos acima de 2 bar existem com ou sem sabonete.
5. **Recomendação.**
   - **Sabonete só no torso**, com 0 a 2000 ppm.
   - **Pressão nos bicos do torso ≤ 2 bar**, o que evita a quebra secundária. Com os reguladores do ramal, ela fica em <!-- a:dos_pn_1p -->0,59<!-- /a --> bar.
   - **Nunca** nos jatos fortes de cone ou leque, nem em teto, ombros ou diagonais. Pernas são opcionais (custam diluição).

---

## 3. Prevenção de refluxo (100 % mecânica)

**Requisitos.**
- A NBR 5626:2020 exige dispositivo de prevenção de refluxo "o mais próximo possível do ponto de utilização" [FONTE: relatório 01, https://storage.blucher.com.br/book/pdf_preview/PDF_prediais.pdf].
- A edição de **1998** aceita separação atmosférica, quebrador de vácuo e "retenção + quebrador de vácuo" [FONTE secundária: relatório 01, https://pt.slideshare.net/slideshow/nbr5626/257926356].
- EN 1717:2000: EA/EC (retenção controlável) cobrem só as categorias 1–2; CA cobre 1–3; BA (zona de pressão reduzida) até 4; as separações atmosféricas AA/AB até 5 [FONTE: relatório 01, https://www.caleffi.com/sites/default/files/media/file/03195_pt.pdf].
- No Reino Unido, chuveiros domésticos são **fluido de categoria 3** [FONTE: WRAS, https://www.waterregsuk.co.uk/topics/all-faqs/showers/]; no Brasil decidem a NBR 5626 e a COPASA [pendência 6].

**Dois fluidos, duas soluções.**

**(a) Sabonete diluído (≤ 2000 ppm, categoria 3), ramal do torso.** Combinação de barreiras, todas mecânicas e todas modeladas como perdas no grafo hidráulico quando estão no escoamento principal (`scenarios.build_network`, Anexo T18 da memória hidráulica):
1. **Separação atmosférica natural**: os bicos descarregam ao ar, muito acima do nível de transbordamento do piso; não há chuveirinho de mangueira no torso.
2. **AVB (quebra-vácuo atmosférico) DN15 no ponto alto do ramal do torso**, a jusante da última válvula (o venturi, o misturador estático e os arcos ficam depois dele; nada fecha a jusante). Fica 0,20 m acima do bico mais alto do torso [HIPÓTESE: ≥ 150 mm usuais, conferir no fabricante]. Funções: rompe o sifão se a rede ficar em vácuo e **drena o ramal ao fechar** (4.2). Corpo DZR ou inox e **internos sem POM**, porque fica a jusante do carretel de CIP [P-AVB-1].
3. **Retenção dupla controlável EC DN15 no ramal do torso**, a montante dos reguladores (EN 13959). Sozinha cobre só cat. 1–2; aqui é a segunda barreira, junto com o AVB.
4. **Retenção dupla de esfera PTFE na injeção** (sem mola, abertura 2 × 56 Pa): complemento, não dispositivo normativo.
5. **Retenção de esfera na entrada do casco** e **obturador OFF** com vedação positiva (1.6).

**(b) Ácido cítrico do CIP: separação física (revisão C3).** O CIP **não entra na rede potável**. Cada ramo (pernas, torso e, no híbrido, teto, ombros e diagonais) tem, logo depois do seu registro e dos seus reguladores, um **carretel removível** (união dupla + niple de inox 316). Para o CIP:
1. fecha-se o registro geral (e o do ramo, quando houver);
2. **retira-se o carretel**. O lado potável é um **macho G1/2 BSPP** e recebe o tampão cego fêmea G1/2 preso por corrente; o lado do ramo é um **soquete de engate rápido inox 316 de perfil chaveado (codificado)** com válvula de bloqueio;
3. a mangueira da **unidade de serviço** termina **só** num **plugue do mesmo perfil chaveado**, com **retenção de mola** no plugue e etiqueta fixa "ÁCIDO – SÓ NO LADO DO RAMO".

**Por que é fisicamente impossível ligar o ácido ao lado potável (revisão N2).** Os pares que se acoplam são só (`scenarios.CIP_INTERFACES`/`MATES`, testados em `test_cip_couplings_not_interchangeable`): macho G1/2 do lado potável × porca fêmea G1/2 do carretel ou × tampão fêmea G1/2; soquete chaveado do lado do ramo × plugue chaveado do carretel ou × plugue chaveado da mangueira. O plugue da mangueira **não tem rosca** e não entra num macho G1/2; o lado potável **não tem soquete**. Não há adaptador na BOM e o perfil chaveado não é o comercial comum (P-CIP-2: definir o perfil com o fornecedor, por exemplo um perfil codificado por cor e chaveta). A retenção no plugue impede que o ácido volte da mangueira, mesmo que a bomba pare.

Enquanto houver ácido no ramo, **não existe ligação física** entre ele e a rede: é o equivalente funcional de uma separação atmosférica (categoria 5 da EN 1717), e não depende de nenhuma peça que possa falhar. **Por que esta opção e não as outras** (as três que o orquestrador admitiu):
- **RPZ/BA (EN 1717 cat. 4)**: mecânica e aceita CIP ligado, mas é uma peça que pode falhar em silêncio, exige ensaio anual por técnico, dreno de alívio no nicho e ~0,5–1,4 bar de perda; e o ácido a 40 % continuaria permanentemente ligado à rede. Pior que não ter ligação nenhuma.
- **Separação atmosférica com reservatório e circulação dedicada**: equivale à escolhida, mas com tanque e bomba fixos no box. A unidade de serviço é o mesmo princípio, sem equipamento permanente.
- **Escolhida: CIP manual com engate que exige desconectar a alimentação potável.** É a mais segura (separação física), continua mecânica (nenhum intertravamento elétrico ou eletrônico) e elimina o concentrado a 40 % do projeto: a solução de 0,5 % é preparada no balde.

**Rejeitados.** Air gap fixo com repressurização (equipamento permanente sem ganho de segurança); RPZ (acima); retenção dupla isolada para o ácido (cat. 1–2 apenas).

---

## 4. Limpeza: purga automática e CIP

### 4.1 Purga após o uso de sabonete (com o chuveiro ligado), na geometria real (revisão I6)

**Caminho.** Da garganta do venturi: meio venturi → misturador estático → pescoço até o AVB → descida → tê de cada arco do torso → as duas metades de cada arco (alimentado no centro) → último furo de cada ponta → **trecho cego** até o tampão. Comprimentos, diâmetros e **vazões de cada trecho** saem da solução hidráulica do modo micro (`scenarios.torso_purge`). Volume a jusante da injeção: <!-- a:purga_Vline_1p -->0,502<!-- /a --> L (1p).

**Derivação.**
1. **Frente pistonada num coletor de bicos pontuais.** Num caminho de trechos $j$ com área $A_j$, comprimento $L_j$ e vazão $Q_j$ (que cai a cada bico), a frente de água limpa chega ao fim em $t_p = \sum_j A_jL_j/Q_j$. Para um coletor de $N$ bicos iguais alimentado numa ponta, com o primeiro a $\Delta/2$, $Q_j = Q(N-j)/N$ e
$$t_p = \frac{V}{Q}\Big[\frac{1}{2N} + \sum_{k=1}^{N-1}\frac1k\Big] = \frac VQ\big[H_{N-1} + \tfrac{1}{2N}\big]$$
(`dosing.manifold_plug_factor`; para $N = 7$: <!-- a:purga_HN -->2,521<!-- /a -->). O limite contínuo (saída uniformemente distribuída) dá $\ln 2N$ = <!-- a:purga_ln2N -->2,639<!-- /a -->, que superestima em $\ln 2 - \gamma$ = <!-- a:purga_cont_vs_disc -->0,116<!-- /a --> $V/Q$ para $N$ grande (testado).
2. **Dispersão de Taylor por trecho.** Turbulento: $D = 10{,}1\,a\,u^*$, $u^* = U\sqrt{f/8}$ [Taylor 1954]. A variância do tempo de chegada soma por trecho, $s_p^2 = \sum_j 2D_jL_j/U_j^3$, e cresce com o tempo ($s^2(t) = s_p^2\,t/t_p$). O tempo em que $c/c_0$ cai a $c^*/c_0$ resolve $t - t_p = \sqrt2\,\eta\,s(t)$, $\eta = \mathrm{erfc}^{-1}(2c^*/c_0)$: uma quadrática em $\sqrt t$ (`dosing.front_time`) que reproduz **exatamente** a solução erfc de um tubo uniforme, $Ut - L = 2\eta\sqrt{Dt}$ (testado). A versão anterior dividia $Q$ por 2 e multiplicava o volume por 2, contando duas vezes a queda de vazão que o fator do coletor já contém (erro apontado na revisão). Trechos laminares ($Re < 2300$), se houver, usam a cota de convecção pura no perfil de Poiseuille, $t = (t_m/2)\sqrt{c_0/c^*}$ [HIPÓTESE H-PURGA-3, conservadora]; no torso o menor $Re$ é <!-- a:purga_Re_1p -->2908<!-- /a -->.
3. **Trecho cego depois do último furo.** Sem vazão líquida, ele só se limpa por troca com o escoamento que entra no último furo. Com o tampão **rente** (face a ≤ 0,5 DI do eixo do furo: <!-- a:purga_Lstub_mm -->5,3<!-- /a --> mm, especificação na BOM), o bolsão é uma única célula de recirculação, modelada como bem misturada trocando $Q_{ex} = \kappa U A$ [HIPÓTESE H-PURGA-2, $\kappa$ = <!-- a:purga_kappa -->0,03<!-- /a -->]. O jato do último bico leva $\kappa c_{bolsão}$, logo $t_{cego} = (L/\kappa U)\ln(\kappa c_0/c^*)$ = <!-- a:purga_tstub_1p -->3,9<!-- /a --> s, somado depois da chegada da frente (conservador). **Um trecho cego longo é inaceitável**: só por difusão, um tampão a 6 cm do último furo levaria <!-- a:stub_diff_6cm_dias -->189<!-- /a --> dias ($t = 4L^2\ln(4c_0/\pi c^*)/\pi^2D_m$).
4. **Bolsão da injeção** (0,5 mL, troca de 5 % de Q [HIPÓTESE]): $t = (V/Q_{ex})\ln(c_0/c^*)$, somado em série.

**Resultado** (2000 → 1 ppm): nominal **<!-- a:purga_V_1p -->1,70<!-- /a --> L** em 1p (<!-- a:purga_t_1p -->15<!-- /a --> s na vazão regulada), dos quais <!-- a:purga_pistao_1p -->0,95<!-- /a --> L de frente pistonada, <!-- a:purga_disp_1p -->0,21<!-- /a --> L de cauda dispersiva, <!-- a:purga_stub_1p -->0,46<!-- /a --> L do trecho cego e <!-- a:purga_pocket_1p -->0,076<!-- /a --> L do bolsão de injeção; em 2p, <!-- a:purga_V_2p -->3,07<!-- /a --> L (<!-- a:purga_t_2p -->17<!-- /a --> s). A linha idealizada antiga (`dosing.ZoneLine`, corrigida) dá <!-- a:purga_ideal -->1,04<!-- /a --> L.

**Faixa publicada (revisão N5).** O valor nominal **não é conservador**: no torso o $Re$ mínimo fica na transição, onde a fórmula turbulenta de Taylor subestima a dispersão, e o trecho cego escala com $1/\kappa$. O limite conservador (`scenarios.torso_purge_range`) usa os reguladores no limite inferior da tolerância (−15 %, $Re_{min}$ = <!-- a:purga_Recons_1p -->2473<!-- /a -->), $\kappa$ = 0,01 e dispersão ×20 nos trechos com $Re < 10^4$ [H-PURGA-2/4]. **Faixa: <!-- a:purga_faixa_1p -->1,7–3,3 L<!-- /a --> (1p) e <!-- a:purga_faixa_2p -->3,1–5,6 L<!-- /a --> (2p).** O procedimento é dimensionado pelo limite superior: **enxágue de <!-- a:purga_tproc_1p -->35<!-- /a --> s** após desligar o sabonete (1p, ≈ <!-- a:purga_Vproc_1p -->3,5<!-- /a --> L na vazão mínima; <!-- a:purga_tproc_2p -->40<!-- /a --> s em 2p), nunca menos de 30 s.

**Como fica automático sem eletrônica.** A dose só existe com a alavanca puxada, e o enxágue do usuário, de pelo menos o tempo do procedimento acima, cobre o limite conservador. O FLUSH lava o caminho da agulha e da injeção, o único ramo que o fluxo principal não varre. **Ensaio de aceitação**: corante (ou sabonete a 2000 ppm) e medição de condutividade/espuma no jato do último furo de cada ponta.

### 4.2 Fechamento com sabonete armado

Sequência ao fechar o chuveiro:
1. A pressão cai.
2. A trava hidráulica solta a lingueta e a alavanca volta a OFF (sec. 1.6).
3. O AVB admite ar e a zona **drena** pelos bicos.

O filme residual de cerca de 30 µm [HIPÓTESE] na área molhada da linha idealizada (0,098 m²; a real é maior, ver 4.1) dá **2,9 mL de água a 2000 ppm, ou 5,9 µL de produto**. Nos primeiros 0,3 L do banho seguinte, a concentração fica em ≈ 20 ppm e decai em cerca de 1 s [CALC, `drain_down_residual`]. A linha seca reduz biofilme.

**Regra de traçado**: nenhum trecho da zona abaixo do bico mais baixo da zona, para evitar sifão retido.

### 4.3 CIP periódico com ácido cítrico (unidade de serviço desconectada)

**Topologia** (`arranjo_hidraulico.svg` e esquema hidráulico). Um ramo por vez, pelo **carretel** do ramo (seção 3b). Os reguladores, registros, retenção EC, VRP, válvula de alívio e aquecedor ficam **a montante** do carretel e não veem ácido. A descalcificação do aquecedor é tarefa separada (válvulas de serviço V_H1, V_H2 e V_BP; vinagre circulado por bomba por ≥ 1 h e enxágue de ≥ 76 L [FONTE: relatório 03, https://noritz.com/post/how-to-descale-a-noritz-tankless-water-heater]).

**Por que fluxo contínuo e não imersão.** Os bicos estão em alturas diferentes e abertos; um coletor fechado só por cima drena (a pressão capilar 4σ/d ≈ 280 Pa segura ~28 mm de coluna). Para distribuir por todos os bicos é preciso a vazão nominal do ramo [CALC].

| Parâmetro | Valor | Rótulo |
|---|---|---|
| Solução | ácido cítrico 0,5 % m/v (5 g/L) preparado no balde, pH <!-- a:cip_pH -->2,39<!-- /a --> | [CALC] |
| Temperatura | 30–40 °C (água morna no balde); ≤ 40 °C pelo latão DZR e pelo citrato de Ca | [FONTE: relatório 03] / [HIPÓTESE] |
| Tempo | 2 min por ramo, em fluxo, na vazão nominal do ramo | [CALC] |
| Unidade de serviço | bomba portátil de <!-- a:cip_Q_bomba -->11–17 L/min<!-- /a --> a <!-- a:cip_H_bomba -->13–15 mca<!-- /a --> (vazão e carga no engate saem da solução hidráulica de cada ramo, Anexo T19), partes molhadas PP/EPDM/inox; balde de <!-- a:cip_balde_1p -->28<!-- /a --> L (1p) ou <!-- a:cip_balde_2p -->43<!-- /a --> L (2p), refeito a cada ramo | [CALC; modelo da bomba P-CIP-1] |
| Volumes por ciclo | <!-- a:cip_V_1p -->65<!-- /a --> L de solução e <!-- a:cip_m_1p -->325<!-- /a --> g de ácido (1p híbrido; capacidade de <!-- a:cip_CaCO3_1p -->254<!-- /a --> g de CaCO₃); 2p híbrido: <!-- a:cip_V_2p -->108<!-- /a --> L e <!-- a:cip_m_2p -->540<!-- /a --> g | [CALC] |
| Enxágue | com água limpa **pela própria unidade** (balde lavado e cheio de água potável), antes de recolocar o carretel; o modelo de caminhos reais dá <!-- a:cip_enx_1p -->5,1<!-- /a --> L no total (1p) até 1 mg/L; **adotar 30 s por ramo** e conferir o pH | [CALC] |
| Critério de aceite | pH do efluente = pH da água da torneira ± 0,2 (a 1 mg/L de cítrico, com alcalinidade de 20 mg/L, o pH vai de 7,20 a 7,08) | [CALC] |
| Frequência | trimestral se a dureza for ≤ 120 mg/L CaCO₃; mensal acima disso; **medir a dureza** (kit EDTA) | [HIPÓTESE] |
| Segurança | ninguém dentro da cabine; luvas e óculos; **nunca misturar com hipoclorito**; descarte no esgoto | [FONTE: relatório 03] |

**Sequência** (cerca de 20 min):
1. Lavar o canal do sabonete com FLUSH por 10 s (chuveiro ligado).
2. Fechar o registro geral. Preparar a solução no balde.
3. Para cada ramo: retirar o carretel, tampar o lado potável (rosca G1/2), acoplar o plugue chaveado da mangueira no soquete do lado do ramo, bombear 2 min (no torso, segurar FLUSH a cada 30 s para o ácido passar pela agulha); trocar o balde por água limpa e enxaguar 30 s; conferir o pH no último bico; **só então** recolocar o carretel.
4. Abrir o registro geral e deixar correr 30 s com todos os ramos abertos.
5. Anotar a data na etiqueta do dosador.

### 4.4 Compatibilidade química dos materiais molhados

Escala: A excelente; B bom; C restrito (tempo e temperatura limitados); D evitar.

| Material | sab. diluído | sab. concentrado | cítrico 0,5 % | cítrico 40 % | ascorbato | água clorada 40 °C | terpenos (fragrância) | Base |
|---|---|---|---|---|---|---|---|---|
| Latão DZR CW602N | A | B | **C** (≤ 30 min, ≤ 40 °C) | **D** | B | A | A | Desincificação em meios ácidos e com resíduos de produtos ácidos de limpeza [FONTE: CCI, https://www.canada.ca/en/conservation-institute/services/conservation-preservation-publications/canadian-conservation-institute-notes/dezincification-brass.html]; o ácido quela Cu/Zn [HIPÓTESE] |
| Inox 316L | A | A | A | A | A | A | A | [HIPÓTESE: tabelas gerais; relatório 03] |
| PPR | A | A | A | A | A | A | C | Cítrico e sabão: A no PP [FONTE: https://www.calpaclab.com/polypropylene-chemical-compatibility-chart/]; terebintina (terpenos): D no PP [mesma fonte]. A fragrância diluída fica em micelas, por isso C |
| PP/HDPE | A | B (HDPE: fissura sob tensão com tensoativo concentrado) | A | A | A | A | C | idem; ESCR do HDPE [HIPÓTESE] |
| EPDM | A | B | A | A | A | A | **D** | [HIPÓTESE: tabelas Parker e Marco, não reconsultadas] |
| FKM/Viton | A | A | A | A | A | B | A | [HIPÓTESE: idem] |
| Silicone VMQ | A | B | A | B | A | A | C | [HIPÓTESE: idem] |
| **POM (acetal)** | A | A | **D** | **D** | C | C (só com grau resistente a cloro) | B | O fabricante declara resistência "pH 4 a pH 14" e oferece grau especial para água clorada [FONTE: Hostaform, https://s3.amazonaws.com/static.entecpolymers.com/v3/uploads/pdfs/POM-Hostaform-Product-Manual.pdf] |
| PTFE/PFA | A | A | A | A | A | A | A | [HIPÓTESE] |
| LLDPE/EVA (bolsa) | A | B | A | A | A | A | C | [HIPÓTESE]; a bolsa fica sem tensão |

**Consequências de projeto (revisão I7).**
- **A jusante de qualquer carretel de CIP** (ramais, risers, arcos, bicos, venturi, misturador estático, AVB, conexões dos ramais de zona): só inox 316L, PP, PFA/PTFE, FKM, EPDM, silicone, PEX-b e PPSU; latão só **DZR CW602N** e só onde inevitável (corpo do AVB, se não for inox). **Nada de POM**: o AVB tem de ter obturador/flutuador e vedações de inox, EPDM ou silicone [P-AVB-1].
- **A montante dos carretéis** (nunca veem ácido): cartuchos POM/EPDM dos reguladores, registros, retenção EC, VRP, válvula de alívio, aquecedor travado em 45 °C (latão DZR).
- O POM-C do came do dosador fica **seco**, fora do escoamento.
- Vedações molhadas por concentrado: **FKM**. O EPDM fica nos bicos e nas linhas de água.
- **Nenhum latão** dentro do dosador.

---

## 5. Código e testes

- **`dosing.py`**: propriedades do aditivo; Cd(Re); Venturi e OrificePlate; geometria da ranhura, do cone e do paraboloide; `GroovedNeedleDoser`, que projeta o perfil e calcula q(θ,Q,T) e c(θ,Q,T); comparações (a)–(c); dispersão de Taylor e purga; pH e plano CIP; forças; ascorbato; tabela COMPAT.
- **`foam.py`**: Szyszkowski, Rubingh e a mistura (Blend); γ dinâmica; Jet (We, Re, Oh, regime, L_b, gota de Rayleigh, quebra secundária); SMD de Lefebvre; critérios de respingo; classificadores de espuma; dose inalada; `assess()`.
- **Testes**: ver a contagem atual em `pytest --collect-only` (a revisão acrescentou testes de purga, CIP, arquitetura e números publicados). Cobrem:
  - Limites assintóticos: Cd em Re→∞ e Re→0 (inclinação de q vs Δp = ½ e 1); ranhura com δ→0; gota de Rayleigh em Oh→0 = 1,89 d; γ_dyn em t→0 e t→∞; Rubingh com β = 0 (Clint) e x→1.
  - Proporcionalidade: dosador ideal com c(Q) constante até a tolerância do solver; dosador real com variação < 6 % entre 5 e 20 L/min; capilar com c ∝ Q; condicionamento do venturi aberto.
  - Linearidade em θ (< 1 % em Q_ref); OFF/FLUSH; monotonicidade.
  - Conservação de massa: na mistura, no flush (∫cQ dt = c₀V) e no plano CIP.
  - Purga: fator discreto do coletor $H_{N-1}+1/2N$, limite contínuo $\ln 2N$, igualdade com a solução erfc no tubo uniforme, trecho cego.
  - Estequiometria do cítrico, pH e a consistência $B_{Sz}=RT\Gamma_\infty/\gamma_0$ da fonte.

---

## 6. Lista de materiais

Não indiquei código de catálogo inventado. Onde não há referência verificada, há a especificação de compra e o termo de busca.

### 6.1 Dosador e ramal do torso

| # | Peça | Material | Especificação | Qtd | Referência / termo de compra |
|---|---|---|---|---|---|
| 1 | Tampa baioneta + purgador | PP-H; parafuso inox 316; O-ring FKM | rosca/baioneta Ø100, purgador M5 | 1 | usinagem/impressão; "parafuso purgador inox M5" |
| 2 | Casco | inox 316L | tubo Ø90 × 1,5 × 280 mm, PN6. Tensão circunferencial a 6 bar: 18 MPa [CALC] | 1 | "tubo inox 316L sanitário OD 89 / 3,5 pol" |
| 3 | Bolsa (liner) | LLDPE/EVA, bocal PP | 1,5 L, bocal Ø20, descartável | 6/ano | "bag-in-box 1,5 L bocal 20 mm" |
| 4 | Flange-bloco | PP-H ou PVDF (alternativa: 316L) | 150 × 60 × 40 mm; canais Ø4 | 1 | usinagem CNC |
| 5 | Retenção de entrada do casco | esfera PTFE Ø4, sede 316L Ø3 | vertical, sem mola, abertura de cerca de 56 Pa [CALC] | 1 | "esfera PTFE 4 mm" |
| 6 | Obturador + O-ring de face | 316L; O-ring FKM 4 × 1 | ranhura cauda-de-andorinha | 1 | "o-ring viton 4x1" |
| 7 | Lâmina-sede | 316L | shim de 0,10 mm, furo Ø4,00 H6 (eletroerosão a fio), aresta viva | 2 (1 reserva) | "shim inox 316 0,1 mm" + eletroerosão |
| 8 | Agulha ranhurada | 316L | Ø4 h5 × 70 mm, ranhura V 90° com δ(z) da tab. 1.5, Ra ≤ 0,4 µm | 1 (+1 para 2p) | retífica CNC sob desenho |
| 9 | Mola de fechamento | inox 302/316 | compressão, F₀ ≈ 12 N, k ≈ 1 N/mm | 1 | "mola compressão inox" |
| 10 | Vedação da haste | O-rings FKM 4 × 1,5 | 2 em série, graxa de silicone NSF-61 | 2 | "o-ring viton 4x1,5" |
| 11 | Came arquimediano | POM-C (seco) | 0,1154 mm/°, 0–60°; lóbulo FLUSH −25° | 1 | usinagem |
| 12 | Alavanca + mola torsional | 316L com punho de madeira/PP; mola inox | raio 60 mm | 1 | "torneira chopeira" (só o punho, estético) |
| 13 | Catraca + lingueta + pistão de trava | 316L; pistão Ø16 com O-ring FKM | dentes de 5°, lingueta com mola de 0,5 N | 1 | usinagem |
| 14 | Lançadeira FLUSH | 316L; O-rings FKM | 3 vias, retorno por mola | 1 | usinagem |
| 15 | Linha de injeção | PFA ou PTFE | tubo 4 × 6 mm, 0,25 m | 1 | "tubo PFA 4x6" |
| 16 | Retenção dupla de injeção | 2 esferas PTFE Ø4, sedes 316L | vertical, sem mola | 1 conj. | idem 5 |
| 17 | Venturi | 316L | DN15, garganta Ø<!-- a:dos_dt_1p -->5,76<!-- /a --> (1p) / Ø<!-- a:dos_dt_2p -->7,17<!-- /a --> (2p), cone convergente 21°, difusor 7–15° [HIPÓTESE ISO 5167-4] | 1 + inserto | usinagem |
| 18 | Tomada de alta | PFA + conexão 316L | 4 × 6 mm + válvula de isolamento de ¼ de volta | 1 | "válvula esfera mini inox 1/8" |
| 19 | Misturador estático | PP | Ø12, 6 elementos | 1 | "misturador estático PP 1/2" |
| 20 | Quebra-vácuo atmosférico (AVB) | corpo latão DZR CW602N ou inox; obturador e vedações **sem POM** (EPDM/silicone/inox) | DN15, 0,20 m acima do bico mais alto do torso, a jusante do venturi e do misturador estático | 1 | "atmospheric vacuum breaker 1/2" [P-AVB-1] |
| 21 | Registro do ramal do torso | latão DZR CW602N | gaveta 1/2" **multivoltas** (fechamento ≥ 1 s, revisão I1), volante removível: registro **de serviço** | 1 | catálogo hidráulico |
| 24 | Retenção dupla controlável EC no ramal do torso | latão DZR | DN15, EN 13959, a montante dos reguladores | 1 | catálogo |
| 23 | Filtro do bocal da bolsa | tela inox 316 | 50 µm, encaixe no bocal Ø20 | 1 (+2 reserva) | "tela filtrante inox 316 50 micra" |
| 22 | Suportes e parede | 316L | — | 1 conj. | — |

### 6.2 CIP (unidade de serviço) e carretéis

| # | Peça | Material | Especificação | Qtd | Referência |
|---|---|---|---|---|---|
| C1 | Carretel removível de CIP | inox 316 | porca fêmea G1/2 (lado potável, macho G1/2 com tampão fêmea preso por corrente) × plugue de engate rápido de perfil CHAVEADO (lado do ramo, soquete chaveado com bloqueio) | 1 por ramo (2 no micro, 5 no híbrido) | perfil a definir [P-CIP-2] |
| C2 | Bomba de serviço portátil | partes molhadas PP/EPDM/inox | ≥ <!-- a:cip_Q_bomba -->11–17 L/min<!-- /a --> a <!-- a:cip_H_bomba -->13–15 mca<!-- /a --> | 1 | [P-CIP-1] |
| C3 | Balde graduado + mangueira + plugue chaveado com retenção | PP/PVC/inox | balde ≥ <!-- a:cip_balde_2p -->43<!-- /a --> L (2p) | 1 | — |
| C6 | Ácido cítrico anidro | grau alimentício | <!-- a:cip_m_1p -->325<!-- /a --> g por ciclo (1p híbrido) | 4 ciclos/ano | "ácido cítrico anidro alimentício" |
| C8 | Válvulas de serviço do aquecedor | latão DZR | V_H1, V_H2, V_BP (DN15/20) | 3 por aquecedor | "kit válvulas de serviço aquecedor" |
| C9 | Tiras de pH 6–8 (0,2) + kit de dureza EDTA | — | — | 1 | — |
| C10 | EPIs | — | luvas nitrílicas, óculos | 1 | — |

A lista consolidada e os totais estão em `bom/` (gerados por `model/bom.py`).

---

## 7. Pendências e riscos

1. **Viscosidade real do sabonete diluído** (φ = 0,15–0,30, 15–35 °C). O modelo é uma hipótese. É o principal risco no início da escala (−20 % a θ = 10° se μ for 4× maior). Medir e regerar o perfil.
2. **CMC e foamability do produto escolhido** em água de BH. O classificador de espuma é fenomenológico (sec. 2.6, ensaio proposto).
3. ~~Pressão nos bicos e Q do torso~~: resolvida com o ramal próprio e os reguladores do torso: <!-- a:Q_torso_1p -->7,0<!-- /a --> L/min (1p) a <!-- a:dos_pn_1p -->0,59<!-- /a --> bar nos bicos (Anexo T18 da memória hidráulica). Abertas: ensaio de bancada do regulador [P-REG-3] e as perdas reais de EC, misturador estático e AVB [H-K-2].
4. **Dureza e alcalinidade da COPASA/BH** não foram encontradas: medir. Delas dependem a frequência do CIP e o critério de pH.
5. **Correlações de livro não reconsultadas** (marcadas HIPÓTESE): Lichtarowicz, Reitz, Grant–Middleman, Sallam, Lefebvre (SMD), Mundo/Cossali, incepção de arraste, $C_v$ e λ do venturi (ISO 5167-4). Conferir antes do projeto executivo.
6. **Enquadramento normativo** (categoria do fluido, aceitação de AVB e retenções) a confirmar na NBR 5626:2020 e com a concessionária.
7. **Fabricação da ranhura** (±5 µm) e da lâmina de 0,10 mm, e a vida da aresta frente a abrasivos (usar produto sem esfoliante nem perolizante; filtro de 50 µm no bocal da bolsa, ver sec. 8).
8. **Força de linha do O-ring de face** (0,5 N/mm) e sua fluência no FKM, a ensaiar.
9. **Biofilme no casco**: aceitável pela retenção de entrada e pela troca na recarga. Não foi medido.
10. **Ascorbato**: não adotado (Módulo T removido).
11. **Purga**: $\kappa$ do trecho cego [H-PURGA-2] e ensaio com corante (4.1).
12. **P-AVB-1**: AVB DN15 com internos sem POM. **P-CIP-1**: modelo da bomba de serviço.

## 8. Especificação do produto e condições de operação

Decisão do dono: **sabonete só no torso.** As medições de viscosidade, espuma e dureza ficam para depois. Os limites abaixo são os do perfil de fábrica da agulha (φ = 0,20; Q_ref = vazão regulada do torso, <!-- a:dos_Q_1p -->7,0<!-- /a --> L/min em 1p) e saem das funções `detents`, `dose_error`, `valid_flow_range`, `mu_dilute_max`, `min_passage_inscribed_diameter` e `zone_pressure_from_flow` de `dosing.py`, cobertas por 4 testes novos. A versão de compra e abastecimento está em `docs/especificacao_sabonete.md`.

### 8.1 Produto (concentrado)

| Requisito | Limite | Verificação | Rótulo |
|---|---|---|---|
| Tensoativos permitidos | aniônicos sulfatados/sulfonados (SLES, isetionatos, sulfossuccinatos), anfóteros (CAPB, anfoacetatos), não iônicos (alquil glucosídeos) | rótulo (INCI) | [HIPÓTESE: o modelo de σ e de CMC (sec. 2.1) foi parametrizado para SLES/CAPB] |
| **Proibidos** | catiônicos e condicionadores ("2 em 1", polyquaternium, guar hidroxipropiltrimônio, behentrimônio): formam complexo insolúvel com o aniônico e precipitam na ranhura | INCI | [FONTE: relatório 03, sec. 4.3] |
| **Proibidos** | sabão verdadeiro (sais de ácido graxo: "sabonete de glicerina/potássio/castela", "sodium cocoate", "potassium oleate"): pH 9–10 e precipitam com Ca/Mg (sabão de cálcio) | INCI; pH > 8 reprova | [HIPÓTESE: química geral] |
| **Proibidos** | óleos de banho, "shower oil", fase oleosa visível; esfoliantes com partículas; glitter; perolados (mica, glicol diestearato/EGDS, TiO₂ perolizante); cápsulas e "beads" | aspecto translúcido, sem brilho perolado | [CALC: partícula máx. abaixo] |
| pH do concentrado | **4,5 a 8,0** | tira de pH (0,5) | [HIPÓTESE: faixa em que todos os molhados do dosador (316L, PP, PFA, FKM, LLDPE) são A na tab. 4.4; o POM fica fora dos molhados] |
| Fragrância | ≤ 1 % no concentrado (≈ 2000 ppm na bolsa; ≤ 20 ppm na água da zona) | rótulo/ficha técnica | [HIPÓTESE; FKM resiste a terpenos, o EPDM dos bicos vê só ppm] |
| Viscosidade do concentrado | 1 a 10 Pa·s (só precisa ser vertível e misturável; a dose depende do **diluído**) | — | [FONTE: relatório 03, faixa típica (GERAL)] |
| Partícula máxima | **≤ 60 µm** (1/3 da menor passagem) | aspecto + filtro | [CALC: menor círculo inscrito na ranhura no 1º detente (θ = 13°) = 178 µm; regra de 1/3 contra ponte de partículas = HIPÓTESE] |

### 8.2 Pré-diluição

| Requisito | Valor | Rótulo |
|---|---|---|
| Proporção | **1 : 4** (1 parte de produto + 4 de água potável fria), φ = 0,20. É a calibração de fábrica. A dose é proporcional a φ | [CALC] |
| Viscosidade do diluído a 25 °C | **≤ 1,6 mPa·s** para manter o erro ≤ 6 % em todos os detentes (θ ≥ 13°, Q de 4 a 10 L/min). Se ≤ 2,3 mPa·s, o erro ≤ 6 % só vale a partir do 2º detente (θ ≥ 18°). Valor nominal do modelo: 1,08 mPa·s | [CALC, `mu_dilute_max`; μ do diluído = HIPÓTESE até medir] |
| Teste de viscosidade sem viscosímetro | seringa de 60 mL sem agulha, esvaziando por gravidade a 25 °C: razão de tempos diluído/água ≈ μ/μ_água (escoamento laminar no bico Luer). Aceitar se ≤ 1,8 (= 1,6/0,89) | [CALC: razão; HIPÓTESE: regime laminar no bico, conferir] |
| Água de diluição | potável da torneira, fria. Não usar água quente (acelera crescimento microbiano) | [HIPÓTESE] |
| Validade da mistura | **≤ 7 dias** a ≤ 30 °C. Diluir 5× também dilui o conservante, possivelmente abaixo da concentração eficaz. Descartar se turvar, mudar de cheiro ou formar filme | [HIPÓTESE; risco de Pseudomonas/Burkholderia: relatório 03, sec. 2.2] |
| Volume por recarga | **0,5 L** (1 pessoa, 1000 ppm, 2 min/dia ≈ 68 mL/banho ≈ 0,48 L/semana). A bolsa de 1,5 L só cheia para 3 pessoas | [CALC] |
| Filtro | tela inox 316 de **50 µm** no bocal da bolsa (substitui os 100 µm citados antes) | [CALC: < 60 µm] |

### 8.3 Condições de operação em que a dose vale (erro ≤ 6 %)

Vazão e pressão vêm da hidráulica (`scenarios.design()['torso']`); a tolerância é a de fabricação dos reguladores do torso.

<!-- b:dos_faixa -->
| Grandeza | Faixa | Rótulo |
|---|---|---|
| Vazão do torso (1p) | **3,1–12,8 L/min** (dose: erro ≤ 6 % em todos os detentes; limite superior: 2 bar nos bicos). O regulador entrega 7,0 L/min ± 15 % = 5,95–8,05 L/min: dentro da faixa? **sim** | [CALC, `zone_dose_envelope`; vazão e pressão de `scenarios.design()['torso']`] |
| Pressão nos bicos do torso | 0,12–2,00 bar na faixa acima (0,59 bar na vazão regulada; lei p ∝ Q²) | [CALC] |
| Vazão do torso (2p, outro inserto e agulha) | 4,4–20,1 L/min; regulada 11,0 L/min a 0,60 bar; dentro? **sim** | [CALC] |
| Δp do venturi no limite inferior | 2,0 kPa | [CALC] |
<!-- /b -->

| Grandeza | Faixa | Rótulo |
|---|---|---|
| Re mínimo na agulha | ver tabela 1.3 | [CALC] |
| Temperatura do aditivo (casco) | 15 a 35 °C: erro adicional ≤ 1,7 % | [CALC] |
| Temperatura da água do torso | 30 a 45 °C: erro adicional ≤ 1,1 % | [CALC] |

### 8.4 Fora da faixa: modos de falha

| Condição | Efeito | Detecção / ação |
|---|---|---|
| Q abaixo da faixa (regulador fora de ativação: pressão insuficiente) | **subdose** crescente: −6 % a 3 L/min e −14 % a 2 L/min no 1º detente (−9 % a θ = 34°). Abaixo de cerca de 1,8 kPa, deixa de ser orifício e a dose vai a zero | [CALC] usar detente mais alto; aceitar |
| Pressão nos bicos > 2 bar | dose ainda correta, mas as gotas sofrem **quebra secundária** (sec. 2.3): spray mais fino | com o regulador a pressão nos bicos fica em <!-- a:dos_pn_1p -->0,59<!-- /a --> bar; só ocorre se o regulador for retirado |
| Diluído mais viscoso (produto errado, diluição < 1:4, frio) | subdose concentrada no **início** da escala (−20 % a θ = 10° com μ 4×) | teste da seringa; refazer a diluição |
| Diluição diferente de 1:4 | dose escala com φ (1:3 → +25 %; 1:6 → −29 %) | seguir 1:4 |
| Partícula, perolado ou glitter | entope o 1º detente (178 µm), depois os seguintes: subdose ou dose zero; pode travar a esfera de retenção | filtro de 50 µm; FLUSH; desmontar |
| Catiônico ou "2 em 1" | precipitado na ranhura e no casco/bolsa; dose errática | proibido; limpar com FLUSH e CIP |
| Sabão verdadeiro em água dura | sabão de Ca nos bicos e na lâmina | proibido |
| Mistura vencida | turva/odor; biofilme no casco e no bocal | descartar; trocar o liner |
| Ar no casco | **gotejamento** de cerca de 7 mL de diluído após fechar (com 20 mL de ar) | purgar pelo topo a cada recarga |
| Bolsa vazia | dose zero, silenciosa (a bolsa colapsa) | a recarga semanal de 0,5 L esgota-se no fim da semana |
| Queda de pressão da rede | a trava solta e a alavanca volta a OFF; o AVB drena o ramal do torso | normal |

### 8.5 Verificação em campo (balde graduado, balança/proveta e cronômetro)

1. **Q do torso** (medição direta da vazão do regulador do torso, sem depender das pernas): com o **aquecedor desligado** (água fria, sem risco de escaldo) e o registro geral fechado, retirar o carretel de CIP do torso, apontar o lado **potável** do carretel para um balde graduado, abrir o registro geral e cronometrar 60 s. O regulador do torso fixa a vazão: aceitar <!-- a:dos_band_1p -->5,95–8,05 L/min<!-- /a -->. Fechar e recolocar o carretel.
2. **Sabonete**: tirar o liner, pesar na balança de cozinha (1 g), ou encher com volume conhecido. Recolocar e purgar o ar.
3. Escolher o detente, abrir o chuveiro (modo micro) e cronometrar **120 s**. Voltar a OFF e fechar.
4. Pesar de novo. O consumo esperado na vazão regulada está na tabela abaixo; para outra Q medida, **multiplicar por Q/Q_ref**. Tolerância: ±6 %, mais a resolução da balança.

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

[CALC, aditivo a 25 °C.] Verificar no 1º, no 5º e no último detente. **Se o 1º detente der menos de −6 % e o 5º estiver correto, o diluído está viscoso demais** (8.2). Se todos derem o mesmo desvio, a diluição está errada (corrigir φ) ou Q saiu da faixa.

## Fontes desta memória (além das dos relatórios 01–03)

- Staszak, Wieczorek, Michocka. *Effect of Sodium Chloride on the Surface and Wetting Properties of Aqueous Solutions of Cocamidopropyl Betaine*. https://pmc.ncbi.nlm.nih.gov/articles/PMC4331618
- Zumpano et al. *Colloids Surf. A* 686 (2024) 133375 (CMC do SLES). https://iris.uniroma1.it/retrieve/38bffa23-c7d3-43b3-bc04-80714602fa12/Zumpano_Sodium-lauryl-ether_2024.pdf
- Chattopadhyay, Perkins, Shaw et al. *Evaluation of Exposure to Brevundimonas diminuta and Pseudomonas aeruginosa during Showering*, J. Aerosol Sci. 2017. https://pmc.ncbi.nlm.nih.gov/articles/PMC6178840
- WaterRegsUK. *What backflow protection is required for a shower?* https://www.waterregsuk.co.uk/topics/all-faqs/showers/
- Celanese/Entec. *Hostaform POM Product Manual*. https://s3.amazonaws.com/static.entecpolymers.com/v3/uploads/pdfs/POM-Hostaform-Product-Manual.pdf
- CP Lab Safety. *Polypropylene chemical compatibility chart*. https://www.calpaclab.com/polypropylene-chemical-compatibility-chart/
- Tefen MixRite (catálogo, via relatório 02). https://tefentech.com/wp-content/uploads/2024/06/Pump_catalog_mixrite_EN_A4_-EN-3_24_v12.pdf
