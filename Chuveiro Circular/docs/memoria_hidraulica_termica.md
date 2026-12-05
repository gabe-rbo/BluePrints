# Memória de cálculo: hidráulica e térmica do chuveiro espiral/cilíndrico

Data: 2026-12-05 (correções das revisões independentes 1 e 2; ver `docs/CHANGELOG_revisao.md`, seções R1 e R2). Código: `model/props.py`, `model/hydraulics.py`, `model/thermal.py`, `model/scenarios.py`, `model/report.py`. Testes: `tests/` e `model/tests/` (`python -m pytest`).

**Números de resultado.** Nenhum número de resultado é digitado à mão neste documento. Os do texto ficam entre marcadores `<!-- a:… -->…<!-- /a -->` e as tabelas no **Anexo A**; todos são regenerados por `python model/report.py --inject docs/memoria_hidraulica_termica.md` (ou `make tables`/`make all`) a partir do código e do `config.toml`. O teste `tests/test_published_numbers.py` falha se qualquer número publicado (aqui, na memória do dosador, na especificação do sabonete, no README ou na BOM) divergir do que o código calcula.

**Nomenclatura.** **Torso** é a zona de bicos que molha o tronco do corpo (entre o quadril e 0,80 H). **Linha principal** é a tubulação SPLIT → aquecedor → linha quente → registro geral → DIST. O termo "tronco" não é mais usado (era ambíguo entre as duas coisas).

**Convenção de origem (vale para todo o documento):**
- **[F]** número lido em fonte, com URL (ou referência bibliográfica clássica).
- **[S]** número de fonte secundária ou de norma antiga (NBR 5626:**1998**), ainda não conferido no texto vigente.
- **[C]** resultado de cálculo deste modelo.
- **[H]** hipótese de projeto, ainda não confirmada por fonte ou ensaio. Cada uma tem um identificador (H-xxx) na seção 10. Hipóteses que **decidem** uma escolha são marcadas também nas tabelas de decisão (T7, T14c, T14d).

**Normas citadas e edição.** NBR 5626:**2020** (vigente; texto integral não consultado; os limites de 40 mca estáticos e 200 kPa de sobrepressão são da edição **1998**, via resumo [S]). NBR 13103, NBR 15526 e NBR 8130: **edição vigente não confirmada nesta sessão** (catálogos ABNT inacessíveis) [P-9]. IT 24 do CBMMG, **2ª edição** (Portaria 13) [F], que vale **só para GN**. EN 1717:**2000** (classificação de categorias de fluido, usada como boa prática) [F via Caleffi 03195].

**Alinhamento com a geometria.** A posição, a altura, a zona e a vazão nominal de cada bico vêm de `geometry.build()` e são lidas em tempo de execução por `scenarios.load_layout()`. Na espiral 1p são <!-- a:n_micro_1p -->18<!-- /a --> microjatos de parede (pernas <!-- a:n_pernas_1p -->11<!-- /a --> + torso <!-- a:n_torso_1p -->7<!-- /a -->, em <!-- a:n_arcos_1p -->5<!-- /a --> arcos com z = <!-- a:z_arcos_1p -->0,251–1,392<!-- /a --> m) e <!-- a:n_zona_1p -->19<!-- /a --> bicos de zona (teto <!-- a:n_teto_1p -->12<!-- /a --> = <!-- a:n_teto_chuva_1p -->7<!-- /a --> de chuva de 0,5 L/min + <!-- a:n_teto_anel_1p -->5<!-- /a --> do anel de 0,8 L/min; ombros <!-- a:n_ombros_1p -->4<!-- /a -->; diagonais <!-- a:n_diagonais_1p -->3<!-- /a -->). Na espiral 2p são <!-- a:n_micro_2p -->28<!-- /a --> microjatos e <!-- a:n_zona_2p -->35<!-- /a --> bicos de zona. Os modos de uso são:
- **MICRO** = ramal das **pernas** + ramal do **torso**, cada um com seus reguladores de vazão. É o **menor modo de uso** (<!-- a:Q_micro_1p -->18,0<!-- /a --> L/min em 1p, <!-- a:Q_micro_2p -->28,0<!-- /a --> L/min em 2p).
- **HÍBRIDO** = micro + teto + ombros + diagonais, cada zona com um registro.
- **Só pernas** existe apenas como **condição de serviço** (registro do torso fechado): ver C4, seção 4.2.

---

## 1. Arquitetura hidráulica e térmica adotada

```
caixa d'água ─filtro Y─registro─EA─ PRESSURIZADOR com inversor (UMA bomba, pressão constante) ─ VRP + VÁLVULA DE ALÍVIO ─ SPLIT
   (rede pública: sem bomba; a bomba não pode ser ligada direto na rede)                                                 │
        SPLIT ─ AQUECEDOR(es) a gás TRAVADO(s) EM 45 °C (área de serviço) ─ linha quente isolada (TODA a vazão) ─ nicho técnico
                                                │ registro geral (gaveta, multivoltas)   (sem misturador termostático)
                                                ▼
                                DIST (linha principal, inox 316L)
         ├─ ramal PERNAS : reguladores de vazão ─ CARRETEL DE CIP ─ riser ─ arcos das pernas
         ├─ ramal TORSO  : registro de serviço (gaveta) ─ retenção dupla EC ─ reguladores de vazão ─ CARRETEL DE CIP
         │                 ─ venturi do dosador ─ misturador estático ─ pescoço até o AVB (ponto alto) ─ descida ─ arcos do torso
         └─ [híbrido] teto │ ombros │ diagonais: registro (gaveta) ─ CARRETEL DE CIP ─ PEX ─ bicos
   CIP: balde + bomba de serviço portátil; plugue CHAVEADO com retenção que só acopla no soquete do lado do ramo (lado potável = rosca G1/2)
```

Justificativas:
1. **Aquecedor fora do banheiro.** O manual Rinnai proíbe a instalação em banheiro [F] e a NBR 13103 (edição a confirmar) restringe aparelhos de exaustão natural ou forçada (B22/B23) em banheiro [S, rel. 01]. A IT 24 do CBMMG (2ª ed.) proíbe qualquer aparelho a gás em banheiro **para GN** [F]; para GLP a base é a NBR 13103 e o manual do fabricante. Não se achou aquecedor de passagem tipo C (fluxo balanceado) **nas fichas consultadas** (Rinnai, Komeco, Bosch, Lorenzetti) [H-AQ-3: pode existir no mercado].
2. **UM pressurizador de pressão constante na água fria.** O inversor mantém a pressão de descarga no **setpoint**, e a estática em operação normal é o setpoint, não o *shut-off*. Bomba adotada: **Schneider Subdrive Inline 1100**, a única do catálogo com **curva Q–H publicada por pontos** (revisão N4). A jusante: **VRP** Resideo D06F ajustada em <!-- a:prv_set_bar -->2,9<!-- /a --> bar e **válvula de alívio** em <!-- a:relief_set_bar -->3,5<!-- /a --> bar, como a ficha da VRP exige (seção 3.7, revisão N3). O manual Komeco UP 725 proíbe bomba na saída do aquecedor e ligação direta na rede [F].
3. **Sem misturador termostático central: aquecedor travado em 45 °C (revisão N1).** O manual dos Rinnai REU-E271/331 permite **travar o máximo do controle em 45 °C** pelo menu (H0 → H1) e o do REU-E351 FEA por **chave DIP** (assistência técnica) [F; os manuais não têm numeração de página: seções 8 e 8a, citadas na T14d]. O aquecedor opera no **menor ajuste da sua lista discreta** que entrega 40 °C no corpo: <!-- a:T_set_range -->41 °C<!-- /a --> (exigido na saída: <!-- a:T_req_range -->40,60–40,82 °C<!-- /a -->). Toda a água passa pelo aquecedor. A trava limita o **ajuste** em <!-- a:T_lock -->45<!-- /a --> °C; ela **não** limita a sobretemperatura transitória que o próprio manual descreve, e no E27/E33 pode ser revertida pelo painel. Por isso há uma **proteção independente e mecânica no ponto de uso**: um corte termoativado ASSE 1062 (<!-- a:tafr_model -->Heatguard ShowerSafe 24718<!-- /a -->, <!-- a:tafr_T -->47,2 ± 1,1 °C<!-- /a -->) na entrada de cada ramal (revisão R3, seção 4.2). Só entram na seleção modelos com trava documentada: <!-- a:heaters_adopted -->Rinnai REU-E271 FEH, Rinnai REU-E351 FEA<!-- /a -->. Komeco (KO 31: "ajuste a qualquer instante, mesmo durante o uso", sem trava) e os Rinnai cuja trava não foi verificada ficam fora (T14d). Justificativa anti-escaldo na seção 4.2.
4. **Ramais separados para pernas e torso (C2/I8).** O torso tem ramal, registro e reguladores próprios, de modo que o venturi do dosador vê **só** a vazão do torso, que é **imposta pelos reguladores** (<!-- a:Q_torso_1p -->7,0<!-- /a --> L/min em 1p, <!-- a:Q_torso_2p -->11,0<!-- /a --> L/min em 2p). Todas as peças do ramal (retenção EC, reguladores, carretel, venturi, misturador estático, AVB) são **arestas com perda no grafo** (I2), e o setpoint da bomba já as inclui.
5. **Reguladores a montante do carretel de CIP (I7).** Os cartuchos dos reguladores são de POM, e o POM é vetado em contato com cítrico. Por isso o CIP entra **a jusante** dos reguladores, pelo carretel de cada ramo, e nada a jusante do carretel é de POM ou latão comum (seção 6 e memória do dosador 4.4).
6. **Microjatos em arcos de inox 316L** (Ø 12,7 × 1,0 mm, DI 10,7 mm), um arco por altura, cada arco alimentado **pelo centro** (seção 3.4).

---

## 2. Propriedades termofísicas (`props.py`)

| grandeza | correlação | erro máx. medido contra IAPWS-95 (CoolProp 8.1), 5–70 °C [C] |
|---|---|---|
| $\rho(T)$ | Kell (1975), J. Chem. Eng. Data 20:97 [F] | $2\cdot10^{-5}$ |
| $c_p(T)$ | Popiel & Wojtkowiak (1998), Heat Transfer Eng. 19(3):87 [F] | 0,1 % |
| $\mu(T)$ | Vogel: $\mu = 2{,}414\cdot10^{-5}\cdot10^{247{,}8/(T-140)}$ [F] | 1,2 % |
| $k(T)$ | Popiel & Wojtkowiak (1998) [F] | 1,3 % |
| $p_{sat}(T)$ | Buck (1981/1996) [F] | 0,05 % |
| $h_{fg}(T)$ | $2501-2{,}361\,T$ kJ/kg (Rogers & Yau 1989) [F] | 0,2 % |
| ar: $\mu$, $k$ | Sutherland (White, *Viscous Fluid Flow*) [F] | — |
| $D_{v,ar}$ | Pruppacher & Klett (1997), eq. 13.3 [F] | — |
| $p_{atm}$ em BH (850 m) | atmosfera padrão ISO 2533 [F]: 91,7 kPa [C] | — |

Os testes `tests/test_props.py` verificam esses erros contra IAPWS-95 (CoolProp).

---

## 3. Hidráulica (`hydraulics.py`)

### 3.1 Perda distribuída: Darcy–Weisbach com Colebrook–White

$$
h_f = \left(f\,\frac{L}{D} + \sum K\right)\frac{V^2}{2g},\qquad
\frac{1}{\sqrt f} = -2\log_{10}\!\left(\frac{\varepsilon/D}{3{,}7} + \frac{2{,}51}{Re\sqrt f}\right).
$$

**Resolução.** Com $x = 1/\sqrt f$, $a = \varepsilon/(3{,}7D)$ e $b = 2{,}51/Re$, a raiz procurada é a de
$$
g(x) = x + 2\log_{10}(a+bx),\qquad g'(x) = 1 + \frac{2b}{(a+bx)\ln 10} > 0,\qquad g''(x) = -\frac{2b^2}{(a+bx)^2\ln 10} < 0 .
$$
Como $g$ é estritamente crescente e côncava, a raiz $r$ é única. A tangente de uma função côncava fica acima dela, $T_{x_0}(x) \ge g(x)$. Daí sai que o iterado $x_1$, zero de $T_{x_0}$, satisfaz $x_1 \le r$ para **qualquer** $x_0$ no domínio. Partindo da esquerda, os iterados crescem monotonamente até $r$. Partindo da direita, o primeiro passo cai à esquerda e daí em diante a convergência é monótona, desde que $x_1 > 0$, o que vale com o chute de Swamee–Jain. A convergência é quadrática (testada em `test_colebrook_newton_quadratic_convergence`). O chute vem de Swamee–Jain (1976), com erro < 3 % (testado), e bastam 2–4 iterações até $|\Delta x| < 10^{-14}x$ (Anexo T2).

**Referência independente (solução fechada).** Seja $k = 2/\ln 10$ e $u = a + bx$. Então
$$
x = -k\ln u \;\Rightarrow\; \frac{u}{bk}\,e^{u/(bk)} = \frac{e^{a/(bk)}}{bk}
\;\Rightarrow\; u = bk\,W\!\big(e^{z}\big) = bk\,\omega(z),\quad z = \frac{a}{bk} - \ln(bk),\quad x = \frac{u-a}{b},
$$
em que $W$ é a função de Lambert e $\omega$ é a função ômega de Wright ($W(e^z) = \omega(z)$, avaliável sem overflow). Newton e a forma fechada concordam com erro relativo de $10^{-15}$ a $10^{-13}$. A forma fechada perde dígitos no regime totalmente rugoso ($bx \ll a$), porque $u - a$ sofre cancelamento, com número de condição $\approx a/(bx)$. Por isso Newton é o resolvedor de produção, e a tolerância do teste é escalada por esse número de condição.

**Laminar e transição.** $f = 64/Re$ para $Re < 2000$ (Hagen–Poiseuille exato). Entre 2000 e 4000 usa-se uma spline cúbica de Hermite em $Re$ que casa valor e derivada nas duas pontas, de modo que $f \in C^1$. Isso importa para o Newton da rede.

**Perdas localizadas.** São coeficientes $K$ típicos (Idelchik; Crane TP-410) [H-K-1]: cotovelo 90° = 0,9; tê de passagem = 0,4; tê de ramal = 1,5; registro de gaveta = 0,2; esfera = 0,05; retenção = 2,5; entrada = 0,5; filtro Y = 3,0.

### 3.2 Bicos (orifícios)

$$
Q = C_d\,A\sqrt{2g\,\Delta h} \quad\Longleftrightarrow\quad \Delta h = \frac{1}{2g}\left(\frac{Q}{C_dA}\right)^2 .
$$
O bico tem velocidade de aproximação nula (furo lateral no coletor), então toda a carga de pressão local vira energia cinética do jato. O default é $C_d = 0{,}80$ [H-CD-1], típico de bocal tubular curto ($l/d \approx 2$). Como opção, $C_d(Re,\,l/d)$ de Lichtarowicz, Duggins & Markland (1965), com $1/C_d = 1/C_{du} + \frac{20}{Re}(1+2{,}25\,l/d) - \dfrac{0{,}0015\,l/d}{1+7{,}5\log_{10}^2(1{,}5\cdot10^{-4}Re)}$ e $C_{du} = 0{,}827-0{,}0085\,l/d$. Os coeficientes **não foram conferidos no artigo original** [H-CD-2]. O efeito da temperatura está no Anexo T4.

**Diâmetro de cada furo.** $d = \sqrt{4Q/(\pi C_d\sqrt{2g\Delta h})}$, com $Q$ a vazão alvo do bico e $\Delta h$ a carga **no próprio bico** na solução hidráulica de projeto (seção 3.6). Há **um diâmetro por arco** de microjato (escalonado pela altura, porque os arcos de um ramo compartilham o riser) e **um diâmetro por tipo de bico de zona**: no teto, a chuva de 0,5 L/min e o anel de 0,8 L/min têm furos diferentes (I4). Todos estão no Anexo **T7c**; os microjatos ficam em <!-- a:d_micro_range -->1,52–1,56 mm<!-- /a --> e os de zona em <!-- a:d_zone_range -->0,94–1,33 mm<!-- /a -->.

**Escalonamento por altura dentro de um ramo.** Com $C_d$ constante, vazões iguais exigem $d_k^2\sqrt{\Delta h_k}$ = const. Como cada ramo de microjatos tem a **vazão total imposta pelos reguladores**, a divisão entre os seus arcos não depende da pressão da bomba nem da abertura das zonas. Ela só muda se a vazão do ramo mudar (tolerância de fabricação do regulador, ±<!-- a:reg_tol_pct -->15<!-- /a --> %), porque as perdas crescem com $Q^2$ e o desnível entre arcos é fixo. Resolvendo a rede real com todos os reguladores a 0,85 e 1,15 do nominal, o maior desvio da vazão média de um arco é <!-- a:arc_split_pct -->1,4<!-- /a --> % [C] (`scenarios.arc_split_sensitivity`; revisão M1).

### 3.3 Rede como grafo: método do gradiente global (Newton)

Nós $i$ com carga $H_i = z_i + p_i/(\rho g)$, consumo $d_i$ e arestas $k:(i\to j)$ com perda $h_k(Q_k)$. As incógnitas são as vazões $Q$ e as cargas dos nós livres, e as equações são
$$
F_k \equiv H_i - H_j - h_k(Q_k) = 0 \quad\text{(energia, cada aresta)},\qquad
G_i \equiv \sum_{k\in\text{sai}(i)} Q_k - \sum_{k\in\text{entra}(i)} Q_k + d_i = 0 \quad\text{(massa, cada nó)}.
$$
Newton no sistema completo (Todini & Pilati, 1988):
$$
\begin{bmatrix} -\operatorname{diag}(h'_k) & A_{12} \\ A_{21} & 0\end{bmatrix}
\begin{bmatrix}\delta Q\\ \delta H\end{bmatrix} = -\begin{bmatrix}F\\ G\end{bmatrix},
$$
com busca linear (passo dividido por 2 até a função mérito $\|F\|^2 + \|G/q_s\|^2$ cair). O critério de parada é $\max|F| < 10^{-10}$ m e $\max|G| < 10^{-13}$ m³/s. Cada bico é uma aresta até um nó de carga fixa $H = z_{bico}$ (pressão atmosférica). A bomba entra como aresta com $h = -H_b(Q)$. O aquecedor e a linha quente formam uma única aresta em série (desde a revisão N1 não há misturador termostático; o elemento `ThermostaticMixer` continua no código só como modelo de referência). A carga hidrostática usa $\rho$ único por trecho. O erro de usar a massa específica da água misturada numa coluna quente de 2 m é $|\Delta\rho/\rho|\cdot 2\ \text{m} < 2$ cm [H-HID-1].

**Verificações (testes).**
- Conservação de massa em todos os nós: resíduo < $10^{-13}$ m³/s (`test_mass_conservation_nodes`); nos cenários completos, Anexo T8.
- Lei das malhas: a soma orientada das perdas no anel é < $10^{-9}$ m (`test_loop_energy_closure`).
- Hagen–Poiseuille: tubo laminar com $Q = \pi D^4\rho g\Delta H/(128\mu L)$ reproduzido com erro relativo de $10^{-9}$ (`test_hagen_poiseuille`).
- Tubo único turbulento com bico, contra a solução escalar fechada $H = (fL/D+K)V^2/2g + (Q/C_dA_o)^2/2g$ resolvida por Brent: $10^{-8}$ (`test_single_pipe_with_orifice_vs_closed_form`).
- Paralelo de dois tubos contra `scipy.optimize.root` numa formulação independente: $10^{-7}$.
- Ponto de operação de bomba contra bissecção da curva bomba × sistema: $10^{-6}$.

**Elementos de rede usados** (todos com $h(Q)$ ímpar e crescente, exceto a bomba): tubo (Darcy–Colebrook), bico (orifício), perda localizada $h = h_0\,\mathrm{sinal}(Q) + K V^2/2g$ (`KLoss`: venturi, misturador estático, AVB, carretel, retenção com abertura $h_0$), válvula por $K_v$ (VRP aberta), aquecedor $h = h_n(Q/Q_n)^2$, regulador de vazão (seção 3.8) e bomba de pressão constante (seção 3.7).

### 3.4 Coletor em anel × ramal em série: prova analítica e numérica

**Teorema (limite contínuo).** Considere um coletor de comprimento $L$ com vazão de saída uniforme por unidade de comprimento e perda por unidade de comprimento $j(Q) = R\,Q^m$ ($m = 2$ no regime rugoso, $m \approx 1{,}75$ em tubo liso turbulento). Alimentado numa ponta com $Q_0$, a vazão em $x$ é $Q_0(1-x/L)$, e a variação de carga ao longo dele vale
$$
\Delta H_{serie} = \int_0^L R\,Q_0^m\left(1-\frac{x}{L}\right)^m dx = \frac{R\,Q_0^m L}{m+1}.
$$
Um **anel** com o mesmo $L$ e $Q_0$, alimentado em um ponto, divide-se em duas metades de comprimento $L/2$, cada uma com $Q_0/2$ e ponta "cega" no ponto diametralmente oposto. O mesmo vale para um arco alimentado no centro ou pelas duas pontas. Então
$$
\Delta H_{anel,1} = \frac{R\,(Q_0/2)^m (L/2)}{m+1} = 2^{-(m+1)}\,\Delta H_{serie}\quad\Big(=\tfrac18\ \text{para}\ m=2;\ 0{,}149\ \text{para}\ m=1{,}75\Big).
$$
Com 2 alimentações opostas são 4 trechos de $L/4$ com $Q_0/4$, e $\Delta H_{anel,2} = 4^{-(m+1)}\Delta H_{serie}$ ($=1/64$ para $m=2$).

Como a vazão de um bico é $q \propto \sqrt{\Delta h}$, a dispersão relativa de vazões é, em primeira ordem, $\delta q/q \approx \tfrac12\,\Delta H/H_{bico}$. A uniformidade melhora pelo mesmo fator $2^{-(m+1)}$. $\blacksquare$

**Versão discreta.** Para $N$ bicos de mesma vazão $q$, com espaçamento $\Delta$ e o primeiro a $\Delta/2$ da alimentação, vale $\Delta H_{serie} = Rq^m\Delta\big[\sum_{j=1}^{N-1}j^m + N^m/2\big]$, e no anel1 aplica-se a mesma fórmula com $N/2$. A função `manifold_dH_discrete` implementa isso. O limite $N\to\infty$ recupera $1/8$ (testado com $N = 4000$: erro < $10^{-3}$). A fórmula se liga ao fator $F$ de Christiansen (1942), $F = \sum_{j=1}^N j^m/N^{m+1} \to 1/(m+1)$ (testado).

**Prova numérica.** O teste `test_ring_vs_series_theory` impõe $f$ constante ($m = 2$) e bicos dominantes. A razão $\Delta H_{anel}/\Delta H_{serie}$ da rede resolvida coincide com a fórmula discreta com erro < 1 %, tanto para anel1 quanto para anel2. Na rede real (Colebrook, bicos de 0,5 L/min a 8 mca, Anexo T3, $N = 16$) é preciso comparar **a mesma grandeza** (revisão M2):
- medida a partir do **nó de alimentação** (a grandeza da fórmula acima): observado <!-- a:t3_obs_alim -->0,147–0,158<!-- /a -->, teoria discreta <!-- a:t3_teo_alim_m2 -->0,126<!-- /a --> ($m$ = 2) e <!-- a:t3_teo_alim_m175 -->0,149<!-- /a --> ($m$ = 1,75);
- medida **entre bicos** (máx − mín das cargas, sem o meio-trecho de entrada): observado <!-- a:t3_obs_bicos -->0,133–0,143<!-- /a -->, teoria $\sum_1^{7} j^m/\sum_1^{15} j^m$ = <!-- a:t3_teo_bicos_m2 -->0,113<!-- /a --> ($m$ = 2) e <!-- a:t3_teo_bicos_m175 -->0,135<!-- /a --> ($m$ = 1,75).

**No layout real** cada arco é alimentado **no centro** (hidraulicamente equivalente ao anel com 1 alimentação; a espiral não deixa o anel fechar) e cada ramo tem **um** riser. A não uniformidade hidráulica dentro de um arco (CV dos microjatos no Anexo T8) é desprezível perante a tolerância de fabricação dos furos: ±0,02 mm em 1,5 mm dá ±2,7 % de vazão [C].

### 3.5 Velocidades, pressões e golpe de aríete

- **Velocidade.** A NBR 5626:2020 retirou o limite geral de 3 m/s [F] https://core.ac.uk/download/479739091.pdf. Adotou-se $V \le 2{,}0$ m/s em **todos** os trechos, inclusive a linha quente, que fica dentro da aresta do aquecedor (revisão I9) [H-VEL-1]. `size_pipes` escolhe o menor tubo de cada família com $V \le 0{,}97 \times 2$ m/s na vazão de projeto, com a linha quente levando toda a vazão (sem misturador). A verificação (`verify`) percorre todos os trechos, em todos os modos, nas duas estações. Velocidade máxima resultante: <!-- a:v_max_range -->1,75–1,84 m/s<!-- /a --> (Anexo T8).
- **Pressão estática máxima ≤ 40 mca** (NBR 5626:**1998** §5.3.5.3 [S]; o valor da edição 2020 não foi confirmado [P-9]). Em operação normal a estática é o setpoint: <!-- a:static_normal_range -->19,7–23,8 mca<!-- /a -->. Se o inversor falhar em rotação máxima, sem proteção ela seria caixa + *shut-off* estimado = <!-- a:static_fail_range -->51,8 mca<!-- /a --> [H-PUMP-6]; a VRP (<!-- a:prv_set_bar -->2,9<!-- /a --> bar, com <!-- a:prv_drop_fail -->2,14 bar<!-- /a --> de queda nessa condição, ≥ 1 bar exigido pela ficha) mantém <!-- a:static_prv_fail -->33,0<!-- /a --> mca incluindo o *lock-up* [H-PRV-2]; se a VRP também falhar, a válvula de alívio, totalmente aberta (ajuste + 10 % [H-PRV-3]), limita a <!-- a:static_relief -->39,6<!-- /a --> mca. Máximo considerado: <!-- a:static_max -->39,6<!-- /a --> mca (seção 3.7).
- **Golpe de aríete.** A celeridade segue Korteweg generalizada para parede espessa ancorada (Wylie & Streeter, 1993):
$$
a = \sqrt{\frac{K/\rho}{1 + \frac{K}{E}\frac{D}{e}\psi}},\qquad \psi = 2\frac{e}{D}(1+\nu) + \frac{D(1-\nu^2)}{D+e}.
$$
PEX SDR 7,4 ($E \approx 0{,}6$ GPa [H-MAT-1]) dá $a \approx 300$ m/s; CPVC 520 m/s; cobre 1200 m/s (Anexo T12). Joukowsky para fechamento rápido ($t_c \le 2L/a$): $\Delta p = \rho a \Delta V$. Para fechamento lento: Michaud, $\Delta p = 2\rho L V/t_c$. **Ressalva:** a fórmula de Michaud supõe desaceleração linear. Registros reais concentram a desaceleração no fim do curso, o que justifica uma **margem de 5×**: a verificação usa $t_{ef} = <!-- a:michaud_factor -->0,2<!-- /a --> \, t_c$ [H-GOLPE-2].
  - **Resultado [C]** (registro geral do box, linha + DIST): fechamento instantâneo <!-- a:hammer_jouk -->383–554 kPa<!-- /a -->; em 0,1 s (esfera de ¼ de volta) <!-- a:hammer_01 -->267–384 kPa<!-- /a -->, acima dos 200 kPa admitidos (NBR 5626:1998 §5.3.5.4 [S]); tempo mínimo de fechamento para 200 kPa <!-- a:hammer_tmin -->0,13–0,19 s<!-- /a -->; com fechamento em 1 s, Michaud dá <!-- a:hammer_1s -->27–39 kPa<!-- /a -->, mas com a margem de 5× ($t_{ef}$ = 0,2 s) dá <!-- a:hammer_1s_eff -->134–193 kPa<!-- /a -->, no limite dos 200 kPa. O tempo mínimo de fechamento com margem é <!-- a:hammer_treq -->0,67–0,97 s<!-- /a -->; especificou-se **≥ <!-- a:t_close_spec -->2<!-- /a --> s** (<!-- a:hammer_spec_eff -->67–97 kPa<!-- /a --> com a margem) [H-GOLPE-1].
  - **Especificação (critério de aceitação `hammer_ok`: $t_c$ especificado × 0,2 ≤ 200 kPa):** **todos** os registros que o usuário ou o serviço manobram com água corrente são **gaveta multivoltas, com fechamento ≥ <!-- a:t_close_spec -->2<!-- /a --> s** (cerca de duas voltas, não um quarto de volta): registro geral, registros das zonas e o **registro do ramal do torso** (antes especificado como ¼ de volta na memória do dosador: revisão I1). Esferas de ¼ de volta só como bloqueio de manutenção com a água parada (dreno, tomada do casco do dosador). **Amortecedor de golpe obrigatório** no nicho técnico, por causa do disparo dos cortes termoativados (seção 4.2).

### 3.6 Procedimento de dimensionamento (`scenarios.design`)

Com os ramos de microjatos regulados e as zonas no alvo, **as vazões são impostas**. Isso transforma o dimensionamento num problema linear nas cargas:
1. Tubos pelo critério de velocidade (seção 3.5), nas duas estações.
2. Térmica (seção 4) com as vazões nominais: temperatura exigida na saída do aquecedor, **ajuste discreto ≤ 45 °C** do modelo e potência (toda a vazão é aquecida); escolha do aquecedor entre os modelos **com trava** (seção 5).
3. **Cotas de pressão.** A rede é resolvida uma vez com os bicos como **consumos fixos**, carga 0 no SPLIT e cada regulador como uma queda igual à sua ativação. Cada requisito vira uma cota inferior para a carga no SPLIT, $H_{SPLIT} \ge \max_i(z_i + h_{req,i} - H_i^{rel})$: bico mais desfavorecido de cada ramo de microjatos com $h = H_{noz}$ = <!-- a:H_noz -->6,0<!-- /a --> mca [H-REG-3]; bicos de zona com $h \ge 5$ mca [H-JET-1]; entrada do aquecedor $\ge p_{min}$. As cotas são calculadas para o inverno e para o verão (fração quente diferente) e vale a maior (Anexo **T8b**).
4. **Furos.** Em cada ramo regulado, os furos são dimensionados na solução em que **o próprio ramo é crítico** (o regulador absorve o excesso de pressão dos demais casos). Nas zonas, que não têm regulador, os furos dão a vazão alvo na carga real, no **fundo da banda de controle** da bomba.
5. **Bomba.** Setpoint = cota máxima + perda da VRP + banda de controle do inversor (<!-- a:p_set_range -->1,9–2,3 bar<!-- /a --> nos cenários por gravidade), arredondado para cima em 0,1 bar. A bomba é a primeira do catálogo (`hydraulics.CP_PUMPS`, ordem de potência) cuja curva de rotação máxima cobre a vazão com tudo aberto com folga ≥ 0,5 m (Anexo **T14c**).
6. **Verificação na rede real** (orifícios, reguladores, bomba com inversor) nos modos **micro** e **tudo aberto** e no modo de serviço **só pernas**, com a bomba no **ponto mais baixo da banda de controle**, nas duas estações. Os critérios de aceitação de `verify` (todos entram em `ok`): pressão e acionamento do aquecedor (no menor modo de uso, com a tolerância dos reguladores); **ajuste do aquecedor na lista discreta do modelo e ≤ trava de 45 °C com trava documentada** (`heater_lock_ok`, N1); temperatura entregue no bico ≥ a exigida; carga mínima nos bicos; vazão de todos os reguladores ≥ 99 % do nominal; $V \le 2$ m/s; curva **e potência** da bomba; estática ≤ 40 mca com VRP, *lock-up* e alívio; golpe com fechamento em 1 s. O campo `checks.failed` lista os que falham.

### 3.7 Pressurizador: UMA bomba de pressão constante, VRP, alívio e NPSH

**Modelo (`hydraulics.ConstantPressurePump`).** O controlador mantém $H_d = z_b + p_{set}$ na descarga; com a sucção em série, a carga pedida à bomba é $H_{req}(Q) = z_b + p_{set} - H_{fonte} + h_{succ}(Q)$ e a aresta tem $h(Q) = -\mathrm{softmin}(H_{req}(Q), H_{max}(Q))$. A verificação acusa se a curva saturar.

**Catálogo de seleção: só curvas publicadas por pontos (revisão N4).** **Schneider Subdrive Inline 1100**: inversor de pressão constante, monofásico 220 V, motor 1,2 cv (<!-- a:pump_P2 -->883<!-- /a --> W), líquido ≤ 40 °C, sucção ≥ 2 mca, e tabela vazão × altura manométrica a 3500 rpm de 8,9 m³/h a 17 mca até 4,3 m³/h a 42 mca [F] https://schneidermotobombas.blob.core.windows.net/media/205147/schneider_catalogo_pressurizacao_07-2018.pdf. A curva do modelo é a **interpolação da tabela**; abaixo da menor vazão tabelada usa-se a maior carga tabelada (42 mca), que é cota inferior conservadora (`TabulatedPumpCurve`). **Não publicados e marcados [H]:** faixa de setpoint [H-PUMP-3], vazão mínima (0 adotado) e *shut-off* (estimado em <!-- a:pump_H0_est -->48,3<!-- /a --> m = 1,15 × 42 [H-PUMP-6], usado só na estática em falha). **Checagem de potência:** $P_{hid}/\eta_{min} \le P_2$, com $\eta_{min}$ = 0,40 [H-PUMP-5]; $P_{hid}$ = <!-- a:pump_Phid_range -->57–162 W<!-- /a --> nos cenários por gravidade. A Komeco Smartpress 37 e a Grundfos SCALA2 publicam só extremos (ou um ponto) e ficam como referência, fora da seleção (T14c, T16).

**Setpoint** = cota máxima de pressão + perda da VRP + banda de controle do inversor (0,2 bar [H-PUMP-4]), arredondado em 0,1 bar: <!-- a:p_set_range -->1,9–2,3 bar<!-- /a -->. A verificação é feita no fundo da banda.

**VRP e válvula de alívio (revisão N3) [F + H].** Resideo D06F, latão DZR, saída 1,5–6 bar, kvs 3,1/5,8/12,6 m³/h (DN20/25/40), **perda mínima de 1 bar para regular** e exigência de **válvula de segurança a jusante, com a VRP ajustada ≥ 20 % abaixo da abertura dela** [F] https://homecomfort-techlit.resideo.com/emeadocuments/pim%20-%20renamed/d06f-pd-en0h1002ge23.pdf. Ajustes: VRP em <!-- a:prv_set_bar -->2,9<!-- /a --> bar (aberta em operação normal, porque o setpoint fica ≥ 2 mca abaixo; em falha do inversor tem <!-- a:prv_drop_fail -->2,14 bar<!-- /a --> de queda) e alívio em <!-- a:relief_set_bar -->3,5<!-- /a --> bar (≥ 1,2 × VRP) [H-PRV-1; modelo da alívio a confirmar, P-PRV-2]. **Revisão R3:** a abertura plena de uma válvula de alívio exige sobrepressão de ~10 % [H-PRV-3]. Com o ajuste antigo (3,8 bar) ela chegaria a ~43 mca, acima de 40 mca. Por isso a VRP passou a 2,9 bar e o alívio a 3,5 bar, que abre totalmente a <!-- a:relief_full_open_bar -->3,85<!-- /a --> bar. *Lock-up* da VRP: 0,3 bar [H-PRV-2]. Estáticas: normal <!-- a:static_normal_range -->19,7–23,8 mca<!-- /a -->; falha do inversor com VRP <!-- a:static_prv_fail -->33,0<!-- /a --> mca; VRP também em falha, alívio totalmente aberta <!-- a:static_relief -->39,6<!-- /a --> mca (≤ 40). Ambas ficam na água fria, antes do aquecedor, e nunca veem cítrico.

**NPSH disponível**: <!-- a:npsh_range -->9,2–11,2 m<!-- /a --> [C]; $NPSH_r$ não publicado [H-NPSH-1].

**Carga mínima sem bomba** (Anexo T14): caixa a <!-- a:z_tank_min_range -->17,6–23,0 m<!-- /a --> acima do piso do box, ou rede com <!-- a:p_rede_min_range -->17,1–22,5 mca<!-- /a --> dinâmicos. Com caixa no telhado (3–5 m) **o pressurizador é obrigatório**; as linhas `rede` do T7 falham com os 15 mca do `config.toml` [P-1].

### 3.8 Reguladores de vazão no início de cada ramal de microjatos (`hydraulics.FlowRegulator`)

**Arranjo (revisão C2/I7).** Um conjunto de reguladores elastoméricos (tipo Neoperl, cartucho POM/EPDM de pressão compensada) em paralelo no **início** de cada ramal de microjatos, **a montante do carretel de CIP**: <!-- a:regs_1p -->pernas: 6 + 5 L/min; torso: 7 L/min<!-- /a --> (1p); <!-- a:regs_2p -->pernas: 9 + 8 L/min; torso: 6 + 5 L/min<!-- /a --> (2p). A combinação é a menor de vazões de catálogo (PCR-E) cuja soma é a vazão nominal do ramal (`scenarios.regulator_combo`). Com a vazão de cada ramal imposta, (i) os microjatos não caem quando as zonas abrem e (ii) **o venturi do dosador vê sempre a mesma vazão**.

**Modelos reais [F].** Família **E-LP** (baixa pressão): 1–16 L/min, **0,2–6 bar**, ±15 %, ≤ 65 °C; família padrão (E-NT etc.): 0,3–10 bar, ±10 % [F] https://www.neoperl.com/us/en/oem/products/flow-regulators/for-technical-applications. Vazões do conjunto PCR-E (E-NT, G1/2, POM/EPDM): 1, 2, 3, 3,5, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 18, 22 L/min [F] https://cdn.shopify.com/s/files/1/0829/4323/files/PCRE_1.pdf. Disponibilidade das vazões na família E-LP e fornecedor no Brasil: [P-REG-1].

**Modelo.** Dois ramos em função da perda $\Delta h$ no regulador: abaixo de $\Delta h_{act}$, orifício ($\Delta h = \Delta h_{act}(Q/Q_n)^2$); acima, $Q = Q_n[1 + \epsilon(\Delta h - \Delta h_{act})/\Delta h_{span}]$ com $\epsilon$ = 2 % [H-REG-2]. $\Delta h_{act}$ = pressão publicada + 0,05 bar [H-REG-1]. A tolerância de fabricação (±<!-- a:reg_tol_pct -->15<!-- /a --> %) entra (a) no acionamento e no desligamento do aquecedor (seção 5) e (b) na sensibilidade da divisão entre arcos (seção 3.2).

**Materiais e CIP (I7).** O regulador **só existe com cartucho de POM** nas fontes encontradas (PCR-E: POM/EPDM; PCW-02: POM/EPDM/silicone), e o POM é vetado em contato com cítrico. O CIP entra **a jusante** dos reguladores, pelo carretel de cada ramo, e eles nunca veem o ácido. O alojamento é de latão DZR CW602N.

**Manutenção dos cartuchos (revisão N6).** A consequência é que os reguladores **não são descalcificados** pelo CIP, e o POM é classificado "C" em água clorada a 40 °C (tabela 4.4 da memória do dosador); agora veem água a ~41 °C. As alternativas de material resistente pesquisadas não servem: o Maric em inox exige 140 kPa de diferencial, o que levaria o setpoint acima da VRP [F] https://www.beaverprocess.com.au/wp-content/uploads/2020/10/Maric-Wafer-Type-Flow-Control-Valve-Datasheet.pdf, e os cartuchos de balanceamento HVAC (Griswold K, 2–32 psid) não têm material e faixa de vazão confirmados [F] https://jacksonsystems.com/product/griswold-controls-3k02eb00-0-25-gpm-k-valve-2-32-psid-fnpt-b/. **Decisão:** manter o E-LP com plano de manutenção: (1) **conferência trimestral** da vazão de cada ramal de microjatos, no dia do CIP, pelo carretel, com água fria e balde (procedimento 8.5 da memória do dosador), aceitando nominal ± <!-- a:reg_tol_pct -->15<!-- /a --> %; (2) **troca dos cartuchos a cada 12 meses** [H-REG-4], intervalo conservador enquanto a Neoperl não confirmar a resistência a cloro e temperatura e a dureza de BH não for medida; (3) cartucho fora da faixa é trocado, nunca banhado em cítrico. Os cartuchos de reposição estão na BOM (R95, consumível).

---

## 4. Térmica (`thermal.py`)

### 4.1 Balanço de energia e temperatura da água fria em BH

$$
P = \dot m\int_{T_f}^{T_m} c_p(T)\,dT,\qquad \dot m = \rho(T_m)\,Q_m .
$$
A integral usa $c_p(T)$ de Popiel–Wojtkowiak por quadratura adaptativa. O termo $v\,\Delta p$ da entalpia (≈ 0,4 J/kg para 4 mca) é desprezado.

**Água fria em BH.** O valor foi verificado com a temperatura média do ar, que a água de caixa acompanha.
- Inverno: normal de julho com mínima de 11 °C e máxima de 23 °C, média ≈ 17 °C [F] https://www.climatempo.com.br/climatologia/107/belohorizonte.
- Verão: normal 1991–2020 de janeiro do INMET com mínima de 20,0 °C e máxima de 28,7 °C, média ≈ 24,4 °C [F] https://portal.inmet.gov.br/noticias/balanço-belo-horizonte-mg-teve-chuva-e-temperaturas-acima-da-média-em-janeiro-2024.
- **Adotado:** $T_f$ = **17 °C no inverno** (projeto, um pouco abaixo dos ~18 °C sugeridos) e **25 °C no verão**. Supor $T_{água} \approx T_{ar,média}$ é [H-TF-1]. Uma manhã fria pode ter caixa a 14–15 °C. Para cada −1 K, a potência sobe <!-- a:dPdTf -->1,25<!-- /a --> kW no 1p micro [C].

**Temperatura no corpo.** $T_{pele,alvo} = 40$ °C [H-T-2]. A sensibilidade a 38 e 42 °C está no Anexo T15.

### 4.2 Temperatura de saída e proteção contra escaldamento: aquecedor travado em 45 °C, sem misturador (revisões C4 e N1)

**Por que o misturador saiu.** Com misturador central, a água quente precisava de $T_q \ge T_{mist} + 15$ K. A revisão 2 mostrou que (i) **58 °C não existe** nos Rinnai escolhidos (listas discretas: E27/E33 "35, 36, …, 46, 48, 50, 55 e 60 °C"; E35 "35, 37, …, 48, 50, 55 e 60 °C" [F]); com 55 °C o ΔT fica abaixo de 15 K, e com 60 °C a água que chega ao box queima em ~5 s se a fria faltar; e (ii) o Caleffi 5231 **não declara corte por falha** de água fria, e o Heatguard Dual (que tem corte) não aceita água fria a 25 °C. A solução preferida pelo revisor, e adotada, é **limitar a temperatura na fonte**.

**Arquitetura.** Toda a água passa pelo aquecedor ($x_q = 1$). O controle do próprio aparelho é **travado em <!-- a:T_lock -->45<!-- /a --> °C** por técnico credenciado (E27/E33: menu H0 → H1, manual 925124, seção 8; E35 FEA: chave DIP, manual 983431, seção 8a) [F]. Os manuais não têm numeração de página, por isso a citação é por seção (tabela T14d). O ajuste de operação é o **menor valor da lista discreta** ≥ temperatura exigida na saída (temperatura no bico da seção 4.5 + perdas na distribuição e na linha): <!-- a:T_set_range -->41 °C<!-- /a -->, contra <!-- a:T_req_range -->40,60–40,82 °C<!-- /a --> exigidos. A água chega ao box a <!-- a:T_box_range -->41,0 °C<!-- /a -->. A potência é $P = \dot m\int_{T_f}^{T_{ajuste}} c_p\,dT$ com toda a vazão; a perda da linha fica embutida (a água chega um pouco mais fria que o ajuste). Critérios em `verify`: `heater_lock_ok` (ajuste na lista do modelo, ≤ 45 °C, trava documentada) e `T_skin_ok`.

**Tempos de queimadura [F].** Pela tabela da CPSC baseada em Moritz & Henriques (Harvard, 1946–47), a 116 °F (46,7 °C) são precisos **<!-- a:burn_116F -->45 min<!-- /a --> para queimadura permanente** de 2º/3º grau e 35 min para 1º grau; a 122 °F (50 °C), 5 min; a 131 °F (55 °C), 25 s; a 140 °F (60 °C), 5 s [F] https://hotwater.com/info-center/technical-bulletins/bulletin-34.html. A 45 °C o tempo é ainda maior (o limiar de Moritz & Henriques fica em torno de 44 °C, com exposições da ordem de horas [S, mesma referência]). Em **regime permanente**, com o ajuste em 41 °C e no máximo a 45 °C, quem está no box tem tempo de sobra para sair.

**O que a trava NÃO garante (revisão R3, C-1).** A garantia "nenhuma água acima de 45 °C" seria falsa, por três razões tiradas do mesmo manual 925124 [F]:
1. **Transitório.** Ao fechar ou reduzir bruscamente a vazão e reabrir, "poderá sair água com alta temperatura por alguns instantes" (Recomendações básicas). A estabilização leva "aproximadamente <!-- a:t_stab -->9<!-- /a --> segundos". A trava age sobre o ajuste, não sobre o calor residual do trocador.
2. **Reversibilidade.** No E27/E33 a trava H0 → H1 é feita pelos botões do painel, sem senha. Só a chave DIP do E351 exige abrir o aparelho.
3. **Mesmo controlador.** O corte de segurança do aparelho fica em 97 °C (erro 16); a trava não é um dispositivo independente.

**Sobretemperatura transitória quantificada [H-T-6].** Na falta de dado do fabricante, o limite adotado é conservador: o queimador mantém a potência do regime anterior durante todo o tempo de estabilização, sem diluição na linha:
$$T_{pico} = \min\left(T_f + (T_{ajuste} - T_f)\,\frac{Q_1}{Q_2},\ 97\ °C\right),\qquad V_{quente} = Q_2\,t_{estab}.$$
$Q_1$ é a vazão com tudo aberto e $Q_2$ a do menor modo de uso (fechar as zonas ou o torso). Resultado: <!-- a:transient_peak_range -->56–93 °C<!-- /a --> durante ~<!-- a:t_stab -->9<!-- /a --> s, cerca de <!-- a:transient_V_range -->1,7–2,6 L<!-- /a --> de água (Anexo T14e). Na reabertura depois de uma parada não há dado nenhum, e o único limite do aparelho é o corte de 97 °C [H]. Os dois casos passam do disparo do corte termoativado (≤ <!-- a:tafr_trip_high -->48,3<!-- /a --> °C), que então reduz a vazão do ramal. **Risco residual:** o tempo de resposta do corte não é publicado [H-TAFR-2], e a água que já passou por ele ainda chega aos bicos. Por isso o procedimento de uso abaixo evita a manobra que gera o transitório, e o tempo de resposta é pendência de ensaio [P-TAFR-1]. Se o pico real ficar abaixo do disparo (≤ 48 °C), a queimadura exige entre 5 e 45 min (tabela acima: 50 °C e 46,7 °C), e 9 s não são perigosos.

**Proteção independente: corte termoativado ASSE 1062 por ramal [F + H].** <!-- a:tafr_model -->Heatguard ShowerSafe 24718<!-- /a --> (Cash Acme/RWC Heatguard ShowerSafe): ASSE 1062, CSA B125.3 e NSF61; latão sem chumbo; 1/2" NPT; atuação nominal 117 °F (<!-- a:tafr_T -->47,2 ± 1,1 °C<!-- /a -->), acima da qual a vazão cai para < 0,25 gpm; vazão máxima 4,0 gpm (<!-- a:tafr_qmax -->15,1<!-- /a --> L/min); 1,5–145 psi; água quente até 85 °C [F] https://bim.rwc.com/Asset/HG_TAFR-2014.pdf , https://bim.rwc.com/item/thermostatic-mixing-valves-tmv/tmv-tafr-lf/24718. A ficha **não publica a curva de perda**, por isso adotou-se <!-- a:tafr_dp_bar -->0,50<!-- /a --> bar na vazão máxima, com perda quadrática [H-TAFR-1, P-TAFR-1]. O tempo de resposta também não é publicado [H-TAFR-2, P-TAFR-1].
- **Onde.** Uma unidade (ou mais, em paralelo) na **entrada de cada ramal** (pernas, torso e, no híbrido, teto, ombros e diagonais), no nicho técnico, **a montante** dos reguladores e do carretel de CIP (nunca vê cítrico). Cada unidade trabalha com no máximo 90 % da vazão de catálogo [H-TAFR-3]. Total: <!-- a:tafr_n_range -->2 a 7<!-- /a --> unidades nos cenários da espiral (T14e; as quantidades de cada configuração estão na BOM, itens A07). Um só corte na entrada do box não serve, porque a vazão total do box passa dos <!-- a:tafr_qmax -->15,1<!-- /a --> L/min de uma unidade.
- **No grafo.** Cada corte é uma aresta `tafr_<ramal>` com perda de <!-- a:tafr_dp_range -->0,20–2,70 mca<!-- /a --> no projeto. Ela entra nas cotas do setpoint, e a bomba foi reverificada (seções 3.6 e 3.7, T8, T14c): o setpoint sobe (compare T7 com a seção R2 do CHANGELOG) e continua dentro da curva, da faixa de ajuste e abaixo da VRP. Critério `tafr_ok`: vazão de cada ramal ≤ capacidade, pressão máxima do corte ≥ 40 mca e **margem positiva entre o disparo mínimo e a trava** (<!-- a:tafr_margin -->1,1<!-- /a --> K: o corte não dispara com o ajuste no máximo travado; em operação, a 41 °C, a margem passa de 4 K).
- **Golpe no disparo.** O disparo simultâneo dos cortes equivale a um fechamento rápido (Joukowsky <!-- a:dp_tafr_trip -->383–554 kPa<!-- /a -->). Por isso o **amortecedor de golpe passa a ser obrigatório** (BOM A06, ASSE 1010, no nicho técnico a montante dos cortes).

**Painel do aquecedor inacessível ao usuário.** O aquecedor fica na área de serviço, fora do box (NBR 13103). Sobre o painel vai uma **tampa de policarbonato com parafuso de segurança** (BOM A03b), e há instrução escrita ao instalador: não instalar controle remoto no banheiro e registrar a trava no laudo. No 2p híbrido o E351 FEA usa a chave DIP interna.

**Procedimento de uso (acrescentado na R3).** (1) Abrir a água com o box vazio e **aguardar a estabilização da temperatura antes de entrar** (somar a espera da água quente da seção 4.4 aos ~9 s de estabilização do aquecedor). (2) No híbrido, **não fechar zonas com o corpo sob os jatos**: é a manobra que gera o transitório. (3) Se um corte disparar (a vazão cai a quase zero num ramal), sair do jato, fechar o registro geral e esperar o corte esfriar e rearmar [H-TAFR-2].

**Efeitos colaterais (todos recalculados).** A linha quente leva toda a vazão (diâmetro maior e mais água na espera: seção 4.4); a seleção de aquecedores muda (só modelos com trava; T7, T14b, T14d); o critério de vazão mínima do misturador e a margem da água fria a 25 °C **deixam de se aplicar** (o misturador termostático foi excluído; menção apenas histórica); o acionamento do aquecedor passa a usar a vazão total do menor modo de uso. A modulação mínima no verão (ΔT menor) continua sem dado do fabricante [P-5]. O modo "só pernas" deixa de violar qualquer critério térmico, mas o registro do torso continua de serviço (dosador e verificação de vazão).

### 4.3 Perda térmica na linha aquecedor → box

A resistência por metro é a soma em série:
$$
R' = \frac{1}{h_i\pi D_i} + \frac{\ln(r_e/r_i)}{2\pi k_{tubo}} + \frac{\ln(r_{iso}/r_e)}{2\pi k_{iso}} + \frac{1}{(h_{c}+h_{r})\,\pi D_{iso}} .
$$
- $h_i$: Gnielinski (1976), com $f$ de Colebrook, para $Re > 3000$; $Nu = 3{,}66$ para $Re < 2300$; interpolação no meio.
- $h_c$: Churchill & Chu (1975), cilindro horizontal.
- $h_r = \varepsilon\sigma(T_s^2+T_\infty^2)(T_s+T_\infty)$, com a temperatura de superfície $T_s$ obtida por ponto fixo.
- Isolamento: espuma elastomérica de 13 mm, $k = 0{,}037$ W/m·K [H-ISO-1].

Da EDO $\dot m c_p\,dT/dx = -(T-T_\infty)/R'$ vem
$$
T(L) = T_\infty + (T_0 - T_\infty)\,e^{-L/(\dot m c_p R')},
$$
conferida contra integração numérica (`test_line_exponential_matches_ode`).

**Resultado [C]:** em regime, <!-- a:line_loss_range -->37–59 W<!-- /a --> de perda e queda de <!-- a:line_dT_range -->0,02–0,03 K<!-- /a --> na linha (Anexo T9). A perda em regime é desprezível. O custo térmico relevante da distância é **transitório** (seção 4.4).

### 4.4 Espera e água desperdiçada até a água quente chegar

Modelo de frente térmica em escoamento pistonado. Com equilíbrio térmico local entre água e parede, $(C'_a + C'_p)\,\partial_t T + C'_a v\,\partial_x T = 0$, em que $C' = \rho c A$ é a capacidade térmica por metro. A equação é hiperbólica, e a frente anda com velocidade
$$
v_f = v\,\frac{C'_a}{C'_a + C'_p}\;\Rightarrow\; t_{chegada} = t_{ign} + \frac{V_{linha}}{Q}(1+\beta),\qquad \beta = \frac{C'_p}{C'_a}.
$$
O limite inferior é $\beta = 0$ (parede adiabática); o superior é o equilíbrio local, e a realidade fica entre os dois. Ignição e rampa do aquecedor somam $t_{ign} = 5$ s [H-T-3]. Durante a purga, a vazão pela linha quente foi tomada igual à vazão total, porque o misturador abre todo o lado quente enquanto chega água fria [H-T-4].

**Resultado [C] (linha do `config.toml` + 1 m, Anexo T9/T10):**
- 1p micro: <!-- a:warm_1p_t -->15,7–20,8 s<!-- /a --> e <!-- a:warm_1p_V -->4,7–6,3 L<!-- /a --> desperdiçados por banho.
- 2p híbrido: <!-- a:warm_2p_t -->15,3–20,1 s<!-- /a --> e <!-- a:warm_2p_V -->13,8–18,1 L<!-- /a -->.
- O desperdício cresce ≈ <!-- a:waste_per_m -->0,24<!-- /a --> L por metro de linha em PEX 16 (T10).
- A energia armazenada na linha (água + parede), <!-- a:E_line_range -->0,2–0,8 MJ<!-- /a --> por banho, se perde depois do banho e está incluída no consumo de gás. A constante de resfriamento da linha parada vale $\tau = (C'_a+C'_p)R'$ = <!-- a:tau_range -->76–192 min<!-- /a -->.

**Opção com retorno (recirculação sob demanda)** (Anexo T11): bomba de recirculação (Komeco TP 40 G4 Thermo: 6 mca, 25 L/min, 110 °C [F] https://www.komeco.com.br/arquivos/datasheet/bombas-pressurizadores/bomba-de-recirculacao/datasheet-bomba-tp-40-thermo.pdf) leva a água da linha de volta à entrada do aquecedor; desperdício zero. **Restrição:** o PPR não admite recirculação de água quente (Wavin/Tigre [F], rel. 01 §5); com retorno a linha deve ser PEX, CPVC ou cobre.

### 4.5 Resfriamento das gotas no ar (microjatos e névoa)

**Do jato à gota.** Os microjatos têm furo de <!-- a:d_micro_range -->1,52–1,56 mm<!-- /a --> e, na carga de projeto de <!-- a:H_noz -->6,0<!-- /a --> mca, velocidade de <!-- a:v_jet -->8,7<!-- /a --> m/s, com $We$ = <!-- a:We_jet -->1679<!-- /a --> e $Re$ = <!-- a:Re_jet -->20670<!-- /a --> (turbulentos). O comprimento intacto turbulento é $L_b/d = 8{,}51\,We^{0{,}32}$ (**Sallam, Dai & Faeth, 2002**; a correlação de Grant & Middleman, 1966, é a do regime laminar: revisão M4) [H-JET-2], ou seja, $L_b$ = <!-- a:L_break -->0,14<!-- /a --> m. Depois disso o jato se quebra em gotas de Rayleigh com $d_g \approx 1{,}89\,d_{bico}$ = <!-- a:d_drop_mm -->3,0<!-- /a --> mm. O modelo trata **todo** o percurso como gota livre, o que é conservador (superestima o resfriamento).

**Gota isolada** (temperatura uniforme; para gota milimétrica a 11 m/s $Bi = hr/k_l \approx 0{,}5$, marginal, mas com $\Delta T$ total < 1 K o erro absoluto fica em décimos de kelvin; para gotas < 0,5 mm, $Bi < 0{,}1$). As equações:
$$
\frac{dm}{dt} = -\pi d\,\rho_g D_v\,Sh\,\ln(1+B_M),\qquad B_M = \frac{Y_s - Y_\infty}{1-Y_s}\quad\text{(Spalding, 1953)},
$$
$$
m c_l\frac{dT}{dt} = \pi d\,k_g Nu\,(T_\infty - T) + h_{fg}\frac{dm}{dt} + \varepsilon\sigma\pi d^2\,(T_\infty^4 - T^4),
$$
$$
m\frac{d\mathbf v}{dt} = -\tfrac12\rho_g C_D\tfrac{\pi d^2}{4}|\mathbf v|\mathbf v + m\mathbf g,\qquad C_D = \frac{24}{Re}\left(1+0{,}15Re^{0{,}687}\right)\ \ (Re<1000)\ \text{(Schiller–Naumann)},
$$
$$
Nu = 2 + 0{,}6\,Re^{1/2}Pr^{1/3},\qquad Sh = 2 + 0{,}6\,Re^{1/2}Sc^{1/3}\quad\text{(Ranz–Marshall, 1952)}.
$$
Propriedades do filme pela regra do 1/3 (Yuen & Chen, 1976); ar parado (conservador); integração LSODA ($rtol = 10^{-8}$) até a distância horizontal bico–pele, que vem da geometria: distância ao eixo da estação menos $r_b = 0{,}20$ m [H-T-5], em média <!-- a:s_mean_1p -->0,38<!-- /a --> m (1p) e <!-- a:s_range_2p -->0,37–0,87 m<!-- /a --> (2p). Testes: sem força motriz $\Delta T \approx 0$; gota fina tende ao bulbo úmido; resfriamento decrescente com o diâmetro.

**Resultados [C]** (Anexo T5 para a tabela completa por diâmetro e distância):
1. As gotas dos microjatos perdem <!-- a:dT_drop_range -->0,6–0,8 K<!-- /a --> até o corpo: a água precisa sair dos bicos a <!-- a:T_mix_1p -->40,9<!-- /a --> °C (1p) e <!-- a:T_mix_2p -->41,0<!-- /a --> °C (2p), com o aquecedor no ajuste discreto da seção 4.2, para ≥ 40 °C na pele na distância média.
2. No 2p, a pele perto do bico recebe <!-- a:T_arr_near_2p -->40,2<!-- /a --> °C e a do lado oposto <!-- a:T_arr_far_2p -->39,5<!-- /a --> °C.
3. **Névoa fina (< 0,2 mm) esfria demais** (T5: atinge o bulbo úmido em centímetros); inviável como modo de banho quente.
4. **Bicos com d < 0,8 mm devem ser evitados.**

### 4.6 Consumo de gás e custo

O rendimento sai da ficha do fabricante, o que evita ambiguidade entre PCS e PCI. O Rinnai REU-E271 consome 3,18 kg/h de GLP ou 3,96 m³/h de GN na potência máxima [F] (manual E27/E33: https://product-hub-prd.madeiramadeira.com.br/925124/documents/ea63868a-e655-4d20-8695-b59d43015d56ManualFinal925124.pdf) e entrega 27 L/min a ΔT 20, isto é, $P_{útil}$ = <!-- a:P_E27 -->37,3<!-- /a --> kW [C]. Com o PCI da ANP — GLP 11.100 kcal/kg e GN seco 8.800 kcal/m³ (20 °C, 1 atm) [F] https://www.gov.br/anp/pt-br/centrais-de-conteudo/publicacoes/anuario-estatistico/arquivos-anuario-estatistico-2026/outras-pecas-documentais/fatores-de-conversao-2026.pdf:
$$
\eta_{PCI} = \frac{P_{útil,nom}}{\dot m_{gás,nom}\,PCI}:\quad \text{GLP } \text{<!-- a:eta_glp -->0,909<!-- /a -->},\quad \text{GN } \text{<!-- a:eta_gn -->0,921<!-- /a -->}.
$$
Com o "rendimento 86 %" do manual em base PCS, isso implica PCS/PCI = <!-- a:pcs_pci_glp -->1,057<!-- /a --> para o GLP (ANP: 11.750/11.100 = 1,059 [F]; revisão M3); para o GN a referência Gasmig de PCS 9.453 kcal/m³ dá 9.453/8.800 = 1,074 [F] https://www.legisweb.com.br/legislacao/?id=495194. O consumo por banho é $m_{gás} = (P_{req}\,t_{banho} + E_{linha})/(\eta_{PCI}\,PCI)$, com rendimento constante em modulação [H-GAS-1] e igual para todos os modelos [H-GAS-2]. O teste `test_gas_consumption_e27_nominal` reproduz a ficha.

**Preços:** GLP P13 a R$ 128,63 na Grande BH (jul/2026) = R$ 9,89/kg [F] https://www.metropoles.com/minas-gerais/preco-do-gas-de-cozinha-cai-na-grande-bh-mas-acumula-alta-em-2026; P45/granel pode diferir [H-GAS-3]. GN: tarifa Gasmig não obtida, R$ 10,00/m³ [H-GAS-4].

**Resumo por cenário** (espiral, gravidade, inverno, banho de 10 min; completo no Anexo T7, inclusive verão e GN):

<!-- b:tabela_cenarios -->
| cenario | aquecedor(es) | pressurizador | P req [kW] | gas/banho (inverno) | custo |
|---|---|---|---|---|---|
| 1p-micro-gravidade-GLP-inverno | 1x Rinnai REU-E271 FEH @ 41 °C | 1x Schneider Subdrive Inline 1100 @ 2,1 bar | 29,9 | 0,428 kg | R$ 4,24 |
| 1p-hibrido-gravidade-GLP-inverno | 2x Rinnai REU-E271 FEH @ 41 °C | 1x Schneider Subdrive Inline 1100 @ 1,9 bar | 53,9 | 0,777 kg | R$ 7,69 |
| 2p-micro-gravidade-GLP-inverno | 2x Rinnai REU-E271 FEH @ 41 °C | 1x Schneider Subdrive Inline 1100 @ 2,3 bar | 46,5 | 0,667 kg | R$ 6,60 |
| 2p-hibrido-gravidade-GLP-inverno | 2x Rinnai REU-E351 FEA @ 41 °C | 1x Schneider Subdrive Inline 1100 @ 2,2 bar | 89,6 | 1,290 kg | R$ 12,77 |
<!-- /b -->

---

## 5. Seleção do(s) aquecedor(es)

**Critério:** o menor $P_{útil}$, com $n$ unidades iguais **de um modelo com trava de 45 °C documentada** (N1), tal que
- existe ajuste na lista discreta do modelo entre a temperatura exigida e 45 °C;
- $n\,P_{útil} \ge 1{,}05\,P_{req}$ (margem de 5 % [H-SEL-1]), com $P_{req}$ para aquecer **toda** a vazão até o ajuste;
- $p_{entrada} \ge p_{min,func}$ (cota do setpoint, seção 3.6);
- $Q/n \ge Q_{acionamento}$ no menor modo de uso, com a tolerância dos reguladores;
- $Q/n \ge$ <!-- a:q_off -->2,7<!-- /a --> L/min em **qualquer** modo, inclusive o de serviço só pernas: "Se o fluxo de água diminuir para menos de <!-- a:q_off -->2,7<!-- /a --> L/min, o aquecedor desligará automaticamente" (manual Rinnai 925124, §11b) [F]. Para o E351 adotou-se o mesmo valor [H-AQ-4]. Critério `heater_off_ok`. A menor vazão por aquecedor nos projetos é <!-- a:q_heater_min_range -->4,7–9,4 L/min<!-- /a -->, e nenhum modo fica abaixo do limite de desligamento.

Modelos com trava documentada: Rinnai REU-E271, E331 (manual 925124) e E351 FEA (manual 983431). Komeco KO 20/31/36 e Rinnai E151 e E211 ficam **fora** até que a trava seja confirmada (T14d). A escolha de cada cenário está no **Anexo T7/T7b** e as alternativas no **T14b**. Dois ou três aquecedores em paralelo são unidades idênticas, em retorno reverso (Tichelmann) (T13); cascata oficial: [P-6]. Modulação mínima no verão: não publicada [P-5].

---

## 6. Seleção da tubulação e materiais

**Critérios, em ordem:** (1) pressão de serviço a 70 °C ≥ estática + golpe; (2) $V \le 2$ m/s; (3) espera e desperdício (volume e $\beta$); (4) compatibilidade com o CIP cítrico **a jusante dos carretéis** e com recirculação.

| trecho | material e diâmetro [C] (Anexo T8, coluna de tubos) | justificativa |
|---|---|---|
| sucção e linha quente (leva toda a vazão) | **PEX-b** SDR 7,4, linha quente isolada 13 mm | PEX admite recirculação (PPR não); $a$ = 300 m/s amortece o golpe; não vê cítrico |
| linha principal (DIST), ramais e risers | **Inox 316L** | ramais a jusante do carretel veem cítrico |
| arcos | **Inox 316L Ø12,7×1,0 (DI 10,7)** | CIP cítrico (rel. 03 §5.4); tampões rentes ao último furo (purga) |
| ramais das zonas (a jusante do carretel) | PEX-b com conexões PPSU ou inox (**sem latão**) | PEX e PPSU são A no cítrico 0,5 % |
| registros, retenção EC, reguladores, VRP, alívio | latão **DZR CW602N** (POM só nos cartuchos dos reguladores, trocados a cada 12 meses) | todos **a montante** dos carretéis de CIP |
| AVB do torso (a jusante do carretel) | corpo DZR ou inox; obturador e vedações **sem POM** | [P-AVB-1]: confirmar o modelo |
| **evitar** | PPR em circuito com retorno; latão comum; POM a jusante de carretel; cobre quente com $V > 1{,}5$ m/s | |

A pressão máxima de qualquer trecho (estática ≤ <!-- a:static_max -->39,6<!-- /a --> mca com a VRP + golpe com fechamento especificado) fica abaixo da capacidade a 70 °C de todos os candidatos (T12) [C].

---

## 7. Resultados por cenário

Todos os números vêm do **Anexo A** (gerado por `report.py`). Premissas: as do `config.toml` (altura da caixa, pressão da rede, comprimento da linha, combustível, água fria e tipo de regulador).

| o que procurar | tabela do Anexo A |
|---|---|
| cenário completo: bomba e setpoint, aquecedor(es) e ajuste, vazões, T no bico, gás por banho, critérios que falham | **T7** (espiral) e **T7b** (todas as configurações) |
| furos por arco e por tipo de bico; reguladores por ramal | **T7c** |
| verificações: velocidades (inclusive a linha quente), pressão no aquecedor, estática normal/falha/VRP/alívio, bomba e potência, golpe | **T8** |
| cotas de pressão e o que governa o setpoint | **T8b** |
| escolha da bomba; ajustes e trava de cada aquecedor | **T14c**, **T14d** |
| carga mínima de alimentação sem bomba | **T14** |
| ramal do torso: perdas do dosador, pressões, faixa válida, purga | **T18** |
| CIP por ramal | **T19** |

**Leitura.** Todos os cenários por gravidade passam em todos os critérios, no inverno e no verão (T7, T7b). Os cenários `rede` com 15 mca falham por falta de carga (`jet_ok`, `reg_ok`), como esperado (T14 dá a pressão mínima).

---

## 8. Lista de materiais

Calculada por `model/bom.py` (`make bom`) a partir do projeto de cada configuração, em `bom/`: `bom.csv`, `bom.json` e `bom_<configuração>.csv` (totais por cenário micro/híbrido). Cobre estrutura de inox, furos por arco e por tipo de bico, PEX e conexões, isolamento, registros multivoltas (inclusive o do torso), reguladores por ramal, **um** pressurizador e a VRP, aquecedor(es), rede de gás, configuração da trava de 45 °C e tampa do painel do aquecedor, cortes termoativados ASSE 1062 por ramal (A07), amortecedor de golpe obrigatório (A06), VRP e válvula de alívio, cartuchos de reposição dos reguladores, AVB e retenções, dosador peça a peça, **carretéis e unidade de serviço do CIP** e filtros. A estrutura arquitetônica fica fora (linha `X01`). Preços: lidos em loja só onde há URL na coluna `preco_fonte`; os demais são `estimativa`.

---

## 9. Separação explícita: o que vem de fonte e o que é hipótese

**De fonte [F]** (URLs nas seções acima): manual Rinnai (proibição em banheiro, consumo, vazões); IT 24 CBMMG 2ª ed. (só GN); dados dos aquecedores (rel. 01); manuais Rinnai E27/E33 e E35 (listas de ajuste e trava de 45 °C); pressurizador Schneider Subdrive Inline 1100 (tabela Q–H); VRP D06F (perda mínima, exigência de alívio); reguladores Neoperl; tempos de queimadura (CPSC/Moritz & Henriques); propriedades de PPR/PEX/CPVC a 70 °C; PCI ANP; PCS Gasmig; preço do P13; normais climatológicas de BH; correlações clássicas (Kell, Popiel, Vogel, Buck, Colebrook, Swamee–Jain, Gnielinski, Churchill–Chu, Ranz–Marshall, Schiller–Naumann, Spalding, Korteweg/Joukowsky, Christiansen, Sallam, Grant–Middleman).

**De fonte secundária [S]:** limites de 40 mca estáticos e 200 kPa de golpe (NBR 5626:**1998**, via resumo); restrições da NBR 13103 (via rel. 01).

**De cálculo [C]:** todos os números entre marcadores, das tabelas do Anexo A e dos testes.

**Hipóteses [H]:** seção 10. As que **decidem** uma escolha: H-AQ-2 (E211 no cilindro 2p), H-PUMP-3/4/5/6 (setpoint, banda, rendimento e shut-off da bomba), H-REG-1/3/4 (cotas de pressão e troca dos cartuchos), H-PRV-1/2, H-K-2 (perdas do dosador e do AVB).

---

## 10. Registro de hipóteses

| id | hipótese | efeito/sensibilidade | como confirmar |
|---|---|---|---|
| H-AQ-1 | perda interna do aquecedor = 4 mca na vazão nominal, lei quadrática | T15 (setpoint e furos) | curva Δp×Q do fabricante |
| H-AQ-2 | $p_{min}$ e $Q_{acion}$ do E211 iguais aos da família | E211 fora da seleção (trava não verificada) | ficha e manual do E211 |
| H-AQ-3 | não há aquecedor tipo C no mercado BR (só verificado nas fichas consultadas) | arquitetura (aquecedor fora) | pesquisa de mercado |
| H-CD-1/2 | $C_d$ = 0,80 constante; Lichtarowicz não conferido | T15 | **ensaio de bancada** do bico real |
| H-JET-1 | carga mínima de 5 mca no bico de zona | cotas de pressão | protótipo |
| H-JET-2 | Sallam (turbulento) e gota de Rayleigh 1,89 d | ΔT da gota ±0,3 K | filmagem do jato |
| H-PUMP-1 | forma quadrática entre extremos (só bombas de referência, fora da seleção) | — | curva do fabricante |
| H-PUMP-3 | setpoint da Subdrive ajustável em 1,5–4,5 bar; vazão mínima não publicada (0) | setpoint | manual Schneider |
| H-PUMP-5 | rendimento hidráulico ≥ 0,40 na checagem de potência | `pump_power_ok` | curva de potência |
| H-PUMP-6 | shut-off = 1,15 × 42 mca (maior carga tabelada) | estática em falha (VRP e alívio cobrem) | fabricante |
| H-PUMP-4 | banda de controle do inversor = 0,2 bar | setpoint (+0,2 bar) | manual/ensaio |
| H-PRV-1 | VRP a 2,9 bar, alívio a 3,5 bar (≥ 1,2 × VRP, ficha D06F), perda ≤ 1 mca escolhe o DN | estática em falha | modelo da alívio [P-PRV-2] |
| H-PRV-3 | alívio abre totalmente com +10 % do ajuste | estática com alívio ≤ 40 mca | ficha da alívio |
| H-PRV-2 | lock-up da VRP = 0,3 bar | estática em falha do inversor | ficha |
| H-NPSH-1 | NPSH requerido ≪ NPSH disponível | — | curva NPSHr |
| H-VEL-1 | $V \le 2$ m/s | diâmetros | — (critério) |
| H-K-1 | coeficientes K típicos (Idelchik/Crane) | ±30 % nas perdas localizadas | — |
| H-K-2 | perdas do ramal do torso: retenção EC (0,5 mca + K 5), misturador estático (K 9 em Ø12), AVB (K 3) | cota do torso, que governa o setpoint (T8b) | ficha do fabricante / bancada |
| H-HID-1 | ρ único por trecho na hidrostática | < 2 cm | — |
| H-HID-2 | perda interna desprezível no disco/anel do teto | furos do teto | protótipo |
| H-MAT-1 | módulos E e propriedades térmicas típicos | celeridade ±15 % | ficha |
| H-ISO-1 | isolamento 13 mm, k = 0,037 | perda de regime ±20 % | ficha |
| H-T-1 | (substituída) o ajuste agora é o menor valor da lista discreta do manual ≤ 45 °C [F] | — | — |
| H-T-2 | 40 °C no corpo | ±2 K → ±9 % de potência (T15) | preferência do dono |
| H-T-3/4 | ignição de 5 s; purga com a vazão total pelo lado quente | espera ±5 s | medir |
| H-T-5 | r_b = 0,20 m; ar parado; ambiente 22 °C / UR 60 % | ΔT da gota ±0,3 K | — |
| H-TF-1 | água a 17 °C (inverno) e 25 °C (verão) ≈ média do ar | −1 K → +<!-- a:dPdTf -->1,25<!-- /a --> kW (1p micro) | termômetro na caixa |
| H-GAS-1/2 | η constante em modulação e igual entre modelos | ±3 % no consumo | ficha PBE/Inmetro |
| H-GAS-3/4 | preço do GLP P45/granel ≈ P13; GN R$ 10/m³ | custo linear | fatura |
| H-SEL-1 | margem de potência de 5 % | escolha no limite | — |
| H-REG-1 | ativação do regulador = pressão publicada + 0,05 bar | cotas de pressão | bancada [P-REG-3] |
| H-REG-2 | deriva de 2 % da vazão sobre a faixa regulada | < 0,5 % em Q | curva do fabricante |
| H-REG-3 | carga de projeto do microjato mais desfavorecido = 6 mca | setpoint | protótipo |
| H-TAFR-1 | perda do corte ASSE 1062 = 0,5 bar a 4,0 gpm, quadrática | setpoint (+0,1–0,3 bar) | curva do fabricante [P-TAFR-1] |
| H-TAFR-2 | tempo de resposta e rearme do corte não publicados | proteção no transitório | ensaio/fabricante [P-TAFR-1] |
| H-TAFR-3 | até 90 % da vazão máxima por unidade | número de cortes | — (critério) |
| H-T-6 | transitório: potência anterior mantida por 9 s, sem diluição | T de pico (T14e) | medição no protótipo |
| H-AQ-4 | E351 desliga abaixo de 2,7 L/min, como o E27 | `heater_off_ok` | manual 983431 |
| H-GOLPE-1 | fechamento dos registros ≥ 2 s | `hammer_ok` | — (especificação) |
| H-GOLPE-2 | Michaud com t_ef = 0,2 t_c (margem 5×) | `hammer_ok` | — (critério) |
| H-REG-4 | troca dos cartuchos dos reguladores a cada 12 meses | manutenção (R95) | Neoperl (cloro/temperatura) e dureza medida |
| H-AVB-1 | AVB 0,20 m acima do bico mais alto do torso (≥ 150 mm usuais + corpo) | volume e cota do torso | fabricante |
| H-L-1 | L = 8 m, caixa a 3,5 m, rede a 15 mca | parametrizáveis (`config.toml`) | levantamento |

---

## 11. Pendências

1. **P-1** Pressão dinâmica real da rede COPASA e cota da caixa.
2. **P-2** Faixa de setpoint, vazão mínima, shut-off e NPSHr da Schneider Subdrive Inline 1100. **P-PRV-2** Modelo da válvula de alívio de 3,5 bar. **P-TAFR-1** Curva de perda, tempo de resposta e rearme do Heatguard ShowerSafe (ou de um equivalente ASSE 1062 vendido no Brasil) e importação.
3. **P-3** Ensaio de $C_d$ dos microjatos reais e conferência de Lichtarowicz (1965).
4. **P-4** Tarifa residencial de GN da Gasmig.
5. **P-5** Potência mínima de modulação dos aquecedores (verão, modo micro).
6. **P-6** Cascata ou paralelo oficialmente suportado pelo fabricante (2 ou 3 aquecedores).
7. **P-REG-1** Vazões disponíveis na família E-LP e fornecedor no Brasil. **P-REG-3** Ensaio de bancada vazão × Δp do regulador (0,1–2 bar). (P-REG-2, POM × CIP, foi resolvida pelo traçado: os reguladores ficam a montante do carretel.)
8. **P-8** Capacidade de vaporização da central de GLP para o consumo máximo dos aquecedores adotados.
9. **P-9** Textos integrais e edições vigentes das NBR 5626:2020, 13103, 15526 e 8130; os limites de 40 mca e 200 kPa são da edição 1998 [S].
10. **P-10** (encerrada: o misturador saiu; seção 4.2). Confirmar com a Rinnai a trava de 45 °C no E151/E211, se se quiser ampliar o catálogo.
11. **P-11** Vapor no box: o spray evapora 0,2–0,4 % da massa em voo (T5); com o box quase fechado é preciso exaustão (~100–200 m³/h, primeira ordem [C/H]).
12. **P-12** Roteamento real dos arcos (raio ligeiramente maior que a linha neutra da chapa).
13. **P-13** (encerrada: o ajuste vem da lista do manual e fica ≤ 45 °C, o limite que o manual permite inclusive em uso).
14. **P-AVB-1** Modelo de AVB DN15 com corpo DZR/inox e internos sem POM. **P-CIP-2** Perfil chaveado do engate de CIP (fornecedor).

---

## Anexo A: tabelas geradas por `model/report.py`

### T1. Propriedades da agua (correlacoes do modelo)

| T [C] | rho [kg/m3] | cp [J/kg K] | mu [mPa s] | k [W/m K] | p_sat [kPa] |
|---|---|---|---|---|---|
| 17 | 998.77 | 4184.6 | 1.0792 | 0.5968 | 1.938 |
| 25 | 997.04 | 4180.3 | 0.8904 | 0.6096 | 3.169 |
| 40 | 992.22 | 4178.8 | 0.6514 | 0.6304 | 7.382 |
| 55 | 985.70 | 4182.5 | 0.5009 | 0.6474 | 15.760 |
| 58 | 984.22 | 4183.7 | 0.4776 | 0.6504 | 18.170 |
| 60 | 983.20 | 4184.6 | 0.4631 | 0.6523 | 19.945 |

### T2. Colebrook: Newton (chute Swamee-Jain) x solucao exata (omega de Wright)

| Re | eps/D | f Swamee-Jain | f Colebrook | iter. | erro rel. vs exata |
|---|---|---|---|---|---|
| 4e+03 | 0e+00 | 0.040551 | 0.039907 | 4 | 2.2e-16 |
| 4e+03 | 5e-04 | 0.041129 | 0.040412 | 4 | 5.6e-16 |
| 2e+04 | 0e+00 | 0.025814 | 0.025883 | 3 | 2.2e-16 |
| 2e+04 | 5e-04 | 0.027016 | 0.026947 | 3 | 3.3e-16 |
| 1e+05 | 0e+00 | 0.017863 | 0.017990 | 4 | 2.2e-16 |
| 1e+05 | 5e-04 | 0.020415 | 0.020327 | 3 | 3.3e-16 |
| 1e+06 | 0e+00 | 0.011606 | 0.011645 | 3 | 3.3e-16 |
| 1e+06 | 5e-04 | 0.017300 | 0.017207 | 3 | 2.4e-15 |

### T3. Uniformidade: coletor em serie x anel (1 e 2 alimentacoes), carga 8 mca, q = 0,5 L/min, perimetro 3,14 m

| N bicos | tubo | DI [mm] | CV serie | CV anel1 | CV anel2 | qmin/qmax serie | qmin/qmax anel1 | dH bicos serie [m] | dH bicos anel1 [m] | dH bicos anel2 [m] | dH alim. serie [m] | dH alim. anel1 [m] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | SS10 | 8.0 | 3.96e-03 | 4.98e-04 | 4.28e-05 | 0.9890 | 0.9989 | 0.1737 | 0.0181 | 0.0015 | 0.2261 | 0.0336 |
| 6 | SS12 | 10.7 | 9.62e-04 | 1.01e-04 | 1.34e-05 | 0.9973 | 0.9998 | 0.0428 | 0.0038 | 0.0005 | 0.0557 | 0.0076 |
| 6 | SS15 | 13.0 | 3.74e-04 | 3.55e-05 | 6.14e-06 | 0.9990 | 0.9999 | 0.0167 | 0.0014 | 0.0002 | 0.0218 | 0.0028 |
| 10 | SS10 | 8.0 | 1.01e-02 | 1.41e-03 | 1.39e-04 | 0.9699 | 0.9962 | 0.4696 | 0.0600 | 0.0051 | 0.5470 | 0.0829 |
| 10 | SS12 | 10.7 | 2.46e-03 | 3.38e-04 | 2.94e-05 | 0.9926 | 0.9991 | 0.1184 | 0.0145 | 0.0011 | 0.1376 | 0.0201 |
| 10 | SS15 | 13.0 | 9.61e-04 | 1.30e-04 | 1.31e-05 | 0.9971 | 0.9997 | 0.0465 | 0.0056 | 0.0005 | 0.0540 | 0.0078 |
| 16 | SS10 | 8.0 | 2.36e-02 | 3.37e-03 | 4.58e-04 | 0.9283 | 0.9901 | 1.0913 | 0.1565 | 0.0184 | 1.1999 | 0.1897 |
| 16 | SS12 | 10.7 | 5.75e-03 | 8.21e-04 | 1.06e-04 | 0.9818 | 0.9976 | 0.2873 | 0.0385 | 0.0043 | 0.3151 | 0.0466 |
| 16 | SS15 | 13.0 | 2.24e-03 | 3.21e-04 | 3.96e-05 | 0.9929 | 0.9991 | 0.1134 | 0.0151 | 0.0016 | 0.1242 | 0.0182 |

Razao anel1/serie, comparando a MESMA grandeza (revisao M2):
- N=16, SS10: entre bicos (max-min) observado 0.1434, teoria sum_1^7 j^m / sum_1^15 j^m = 0.1129 (m=2) / 0.1354 (m=1,75); a partir da alimentacao observado 0.1581, teoria discreta 0.1257 (m=2) / 0.1493 (m=1,75)
- N=16, SS12: entre bicos (max-min) observado 0.1340, teoria sum_1^7 j^m / sum_1^15 j^m = 0.1129 (m=2) / 0.1354 (m=1,75); a partir da alimentacao observado 0.1479, teoria discreta 0.1257 (m=2) / 0.1493 (m=1,75)
- N=16, SS15: entre bicos (max-min) observado 0.1329, teoria sum_1^7 j^m / sum_1^15 j^m = 0.1129 (m=2) / 0.1354 (m=1,75); a partir da alimentacao observado 0.1467, teoria discreta 0.1257 (m=2) / 0.1493 (m=1,75)

### T4. Cd(Re) de Lichtarowicz (l/d = 2) e efeito da temperatura num bico d = 0,8 mm a 10 mca

| T [C] | Re ideal | Cd | Q [L/min] |
|---|---|---|---|
| 17 | 10369 | 0.8046 | 0.3398 |
| 40 | 17065 | 0.8067 | 0.3407 |
| 55 | 22046 | 0.8074 | 0.3410 |

### T5. Resfriamento de gota (T0 = 41 C, v0 = 11 m/s, 10 graus abaixo da horizontal)

| T ar [C] | UR | d [um] | s [m] | queda T [K] | alcanca s? | x final [m] | massa evap. [%] | T bulbo umido [C] |
|---|---|---|---|---|---|---|---|---|
| 22.0 | 0.6 | 50 | 0.35 | 24.51 | False | 0.044 | 5.19 | 16.7 |
| 22.0 | 0.6 | 50 | 0.5 | 24.51 | False | 0.044 | 5.19 | 16.7 |
| 22.0 | 0.6 | 50 | 0.9 | 24.51 | False | 0.044 | 5.19 | 16.7 |
| 22.0 | 0.6 | 100 | 0.35 | 24.49 | False | 0.138 | 5.20 | 16.7 |
| 22.0 | 0.6 | 100 | 0.5 | 24.49 | False | 0.138 | 5.20 | 16.7 |
| 22.0 | 0.6 | 100 | 0.9 | 24.49 | False | 0.138 | 5.20 | 16.7 |
| 22.0 | 0.6 | 200 | 0.35 | 21.53 | True | 0.350 | 3.28 | 16.7 |
| 22.0 | 0.6 | 200 | 0.5 | 24.47 | False | 0.412 | 5.11 | 16.7 |
| 22.0 | 0.6 | 200 | 0.9 | 24.47 | False | 0.412 | 5.11 | 16.7 |
| 22.0 | 0.6 | 500 | 0.35 | 6.79 | True | 0.350 | 1.00 | 16.7 |
| 22.0 | 0.6 | 500 | 0.5 | 9.28 | True | 0.500 | 1.36 | 16.7 |
| 22.0 | 0.6 | 500 | 0.9 | 15.10 | True | 0.900 | 2.21 | 16.7 |
| 22.0 | 0.6 | 1000 | 0.35 | 2.47 | True | 0.350 | 0.37 | 16.7 |
| 22.0 | 0.6 | 1000 | 0.5 | 3.47 | True | 0.500 | 0.51 | 16.7 |
| 22.0 | 0.6 | 1000 | 0.9 | 6.01 | True | 0.900 | 0.88 | 16.7 |
| 22.0 | 0.6 | 1500 | 0.35 | 1.34 | True | 0.350 | 0.20 | 16.7 |
| 22.0 | 0.6 | 1500 | 0.5 | 1.90 | True | 0.500 | 0.28 | 16.7 |
| 22.0 | 0.6 | 1500 | 0.9 | 3.34 | True | 0.900 | 0.49 | 16.7 |
| 22.0 | 0.6 | 2000 | 0.35 | 0.86 | True | 0.350 | 0.13 | 16.7 |
| 22.0 | 0.6 | 2000 | 0.5 | 1.23 | True | 0.500 | 0.18 | 16.7 |
| 22.0 | 0.6 | 2000 | 0.9 | 2.19 | True | 0.900 | 0.32 | 16.7 |
| 32.0 | 0.95 | 50 | 0.35 | 9.75 | False | 0.044 | 1.71 | 31.3 |
| 32.0 | 0.95 | 50 | 0.5 | 9.75 | False | 0.044 | 1.71 | 31.3 |
| 32.0 | 0.95 | 50 | 0.9 | 9.75 | False | 0.044 | 1.71 | 31.3 |
| 32.0 | 0.95 | 100 | 0.35 | 9.75 | False | 0.139 | 1.72 | 31.3 |
| 32.0 | 0.95 | 100 | 0.5 | 9.75 | False | 0.139 | 1.72 | 31.3 |
| 32.0 | 0.95 | 100 | 0.9 | 9.75 | False | 0.139 | 1.72 | 31.3 |
| 32.0 | 0.95 | 200 | 0.35 | 9.40 | True | 0.350 | 1.44 | 31.3 |
| 32.0 | 0.95 | 200 | 0.5 | 9.75 | False | 0.415 | 1.70 | 31.3 |
| 32.0 | 0.95 | 200 | 0.9 | 9.75 | False | 0.415 | 1.70 | 31.3 |
| 32.0 | 0.95 | 500 | 0.35 | 3.53 | True | 0.350 | 0.53 | 31.3 |
| 32.0 | 0.95 | 500 | 0.5 | 4.77 | True | 0.500 | 0.72 | 31.3 |
| 32.0 | 0.95 | 500 | 0.9 | 7.38 | True | 0.900 | 1.11 | 31.3 |
| 32.0 | 0.95 | 1000 | 0.35 | 1.30 | True | 0.350 | 0.20 | 31.3 |
| 32.0 | 0.95 | 1000 | 0.5 | 1.83 | True | 0.500 | 0.28 | 31.3 |
| 32.0 | 0.95 | 1000 | 0.9 | 3.14 | True | 0.900 | 0.47 | 31.3 |
| 32.0 | 0.95 | 1500 | 0.35 | 0.71 | True | 0.350 | 0.11 | 31.3 |
| 32.0 | 0.95 | 1500 | 0.5 | 1.00 | True | 0.500 | 0.15 | 31.3 |
| 32.0 | 0.95 | 1500 | 0.9 | 1.76 | True | 0.900 | 0.27 | 31.3 |
| 32.0 | 0.95 | 2000 | 0.35 | 0.46 | True | 0.350 | 0.07 | 31.3 |
| 32.0 | 0.95 | 2000 | 0.5 | 0.65 | True | 0.500 | 0.10 | 31.3 |
| 32.0 | 0.95 | 2000 | 0.9 | 1.15 | True | 0.900 | 0.17 | 31.3 |

### T6. Quebra do jato (turbulento: Sallam et al. 2002; laminar: Grant & Middleman 1966) para bicos tipicos a 40 C

| d bico [mm] | v [m/s] | We | Re | L quebra [m] | d gota [mm] |
|---|---|---|---|---|---|
| 0.8 | 8.0 | 730 | 9748 | 0.056 | 1.51 |
| 0.8 | 11.0 | 1380 | 13404 | 0.069 | 1.51 |
| 0.8 | 17.0 | 3296 | 20715 | 0.091 | 1.51 |
| 1.0 | 8.0 | 912 | 12185 | 0.075 | 1.89 |
| 1.0 | 11.0 | 1725 | 16755 | 0.092 | 1.89 |
| 1.0 | 17.0 | 4120 | 25893 | 0.122 | 1.89 |
| 1.5 | 8.0 | 1369 | 18278 | 0.129 | 2.83 |
| 1.5 | 11.0 | 2588 | 25132 | 0.158 | 2.83 |
| 1.5 | 17.0 | 6180 | 38840 | 0.209 | 2.83 |

### T7. Cenarios (espiral): projeto no inverno (agua fria do config) e o MESMO hardware avaliado no verao

| cenario | ok | criterios que falham | pressurizador | setpoint [bar] | aquecedor(es) | P util inst. [kW] | P req. [kW] | Q micro [L/min] | Q tudo aberto [L/min] | Q quente [L/min] | T no bico [C] | ajuste do aquecedor [C] | trava [C] | gas/banho 10 min | un. | R$/banho |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1p-micro-gravidade-GLP-inverno | sim | - | 1x Schneider Subdrive Inline 1100 | 2.1 | 1x Rinnai REU-E271 FEH | 37.3 | 29.9 | 18.0 | 18.0 | 18.0 | 40.94 | 41 | 45 | 0.428 | kg | 4.24 |
| 1p-micro-gravidade-GLP-verao (hardware do inverno) | sim | - | 1x Schneider Subdrive Inline 1100 | 2.1 | 1x Rinnai REU-E271 FEH | 37.3 | 19.9 | 18.0 | 18.0 | 18.0 | 40.94 | 41 | 45 | 0.287 | kg | 2.84 |
| 1p-micro-gravidade-GN-inverno | sim | - | 1x Schneider Subdrive Inline 1100 | 2.1 | 1x Rinnai REU-E271 FEH | 37.3 | 29.9 | 18.0 | 18.0 | 18.0 | 40.94 | 41 | 45 | 0.534 | m3 | 5.34 |
| 1p-micro-gravidade-GN-verao (hardware do inverno) | sim | - | 1x Schneider Subdrive Inline 1100 | 2.1 | 1x Rinnai REU-E271 FEH | 37.3 | 19.9 | 18.0 | 18.0 | 18.0 | 40.94 | 41 | 45 | 0.357 | m3 | 3.57 |
| 1p-micro-rede-GLP-inverno | NAO | jet_ok,reg_ok | - | nan | 1x Rinnai REU-E271 FEH | 37.3 | 24.5 | 14.8 | 14.8 | 14.8 | 40.93 | 41 | 45 | 0.352 | kg | 3.49 |
| 1p-micro-rede-GLP-verao (hardware do inverno) | NAO | jet_ok,reg_ok | - | nan | 1x Rinnai REU-E271 FEH | 37.3 | 16.4 | 14.8 | 14.8 | 14.8 | 40.93 | 41 | 45 | 0.237 | kg | 2.34 |
| 1p-micro-rede-GN-inverno | NAO | jet_ok,reg_ok | - | nan | 1x Rinnai REU-E271 FEH | 37.3 | 24.5 | 14.8 | 14.8 | 14.8 | 40.93 | 41 | 45 | 0.439 | m3 | 4.39 |
| 1p-micro-rede-GN-verao (hardware do inverno) | NAO | jet_ok,reg_ok | - | nan | 1x Rinnai REU-E271 FEH | 37.3 | 16.4 | 14.8 | 14.8 | 14.8 | 40.93 | 41 | 45 | 0.295 | m3 | 2.95 |
| 1p-hibrido-gravidade-GLP-inverno | sim | - | 1x Schneider Subdrive Inline 1100 | 1.9 | 2x Rinnai REU-E271 FEH | 74.6 | 53.9 | 18.0 | 32.5 | 32.5 | 40.96 | 41 | 45 | 0.777 | kg | 7.69 |
| 1p-hibrido-gravidade-GLP-verao (hardware do inverno) | sim | - | 1x Schneider Subdrive Inline 1100 | 1.9 | 2x Rinnai REU-E271 FEH | 74.6 | 35.9 | 18.0 | 32.5 | 32.5 | 40.96 | 41 | 45 | 0.522 | kg | 5.16 |
| 1p-hibrido-gravidade-GN-inverno | sim | - | 1x Schneider Subdrive Inline 1100 | 1.9 | 2x Rinnai REU-E271 FEH | 74.6 | 53.9 | 18.0 | 32.5 | 32.5 | 40.96 | 41 | 45 | 0.968 | m3 | 9.68 |
| 1p-hibrido-gravidade-GN-verao (hardware do inverno) | sim | - | 1x Schneider Subdrive Inline 1100 | 1.9 | 2x Rinnai REU-E271 FEH | 74.6 | 35.9 | 18.0 | 32.5 | 32.5 | 40.96 | 41 | 45 | 0.650 | m3 | 6.50 |
| 1p-hibrido-rede-GLP-inverno | NAO | reg_ok | - | nan | 2x Rinnai REU-E271 FEH | 74.6 | 52.1 | 18.0 | 31.4 | 31.4 | 40.96 | 41 | 45 | 0.752 | kg | 7.44 |
| 1p-hibrido-rede-GLP-verao (hardware do inverno) | NAO | reg_ok | - | nan | 2x Rinnai REU-E271 FEH | 74.6 | 34.8 | 18.0 | 31.5 | 31.5 | 40.96 | 41 | 45 | 0.505 | kg | 5.00 |
| 1p-hibrido-rede-GN-inverno | NAO | reg_ok | - | nan | 2x Rinnai REU-E271 FEH | 74.6 | 52.1 | 18.0 | 31.4 | 31.4 | 40.96 | 41 | 45 | 0.936 | m3 | 9.36 |
| 1p-hibrido-rede-GN-verao (hardware do inverno) | NAO | reg_ok | - | nan | 2x Rinnai REU-E271 FEH | 74.6 | 34.8 | 18.0 | 31.5 | 31.5 | 40.96 | 41 | 45 | 0.629 | m3 | 6.29 |
| 2p-micro-gravidade-GLP-inverno | sim | - | 1x Schneider Subdrive Inline 1100 | 2.3 | 2x Rinnai REU-E271 FEH | 74.6 | 46.5 | 28.0 | 28.0 | 28.0 | 40.96 | 41 | 45 | 0.667 | kg | 6.60 |
| 2p-micro-gravidade-GLP-verao (hardware do inverno) | sim | - | 1x Schneider Subdrive Inline 1100 | 2.3 | 2x Rinnai REU-E271 FEH | 74.6 | 31.0 | 28.0 | 28.0 | 28.0 | 40.96 | 41 | 45 | 0.447 | kg | 4.42 |
| 2p-micro-gravidade-GN-inverno | sim | - | 1x Schneider Subdrive Inline 1100 | 2.3 | 2x Rinnai REU-E271 FEH | 74.6 | 46.5 | 28.0 | 28.0 | 28.0 | 40.96 | 41 | 45 | 0.831 | m3 | 8.31 |
| 2p-micro-gravidade-GN-verao (hardware do inverno) | sim | - | 1x Schneider Subdrive Inline 1100 | 2.3 | 2x Rinnai REU-E271 FEH | 74.6 | 31.0 | 28.0 | 28.0 | 28.0 | 40.96 | 41 | 45 | 0.557 | m3 | 5.57 |
| 2p-micro-rede-GLP-inverno | NAO | jet_ok,reg_ok | - | nan | 2x Rinnai REU-E271 FEH | 74.6 | 39.8 | 24.0 | 24.0 | 24.0 | 40.95 | 41 | 45 | 0.573 | kg | 5.67 |
| 2p-micro-rede-GLP-verao (hardware do inverno) | NAO | jet_ok,reg_ok | - | nan | 2x Rinnai REU-E271 FEH | 74.6 | 26.6 | 24.1 | 24.1 | 24.1 | 40.95 | 41 | 45 | 0.385 | kg | 3.81 |
| 2p-micro-rede-GN-inverno | NAO | jet_ok,reg_ok | - | nan | 2x Rinnai REU-E271 FEH | 74.6 | 39.8 | 24.0 | 24.0 | 24.0 | 40.95 | 41 | 45 | 0.713 | m3 | 7.13 |
| 2p-micro-rede-GN-verao (hardware do inverno) | NAO | jet_ok,reg_ok | - | nan | 2x Rinnai REU-E271 FEH | 74.6 | 26.6 | 24.1 | 24.1 | 24.1 | 40.95 | 41 | 45 | 0.479 | m3 | 4.79 |
| 2p-hibrido-gravidade-GLP-inverno | sim | - | 1x Schneider Subdrive Inline 1100 | 2.2 | 2x Rinnai REU-E351 FEA | 96.8 | 89.6 | 28.1 | 54.0 | 54.0 | 40.97 | 41 | 45 | 1.290 | kg | 12.77 |
| 2p-hibrido-gravidade-GLP-verao (hardware do inverno) | sim | - | 1x Schneider Subdrive Inline 1100 | 2.2 | 2x Rinnai REU-E351 FEA | 96.8 | 59.7 | 28.1 | 54.0 | 54.0 | 40.97 | 41 | 45 | 0.866 | kg | 8.57 |
| 2p-hibrido-gravidade-GN-inverno | sim | - | 1x Schneider Subdrive Inline 1100 | 2.2 | 2x Rinnai REU-E351 FEA | 96.8 | 89.6 | 28.1 | 54.0 | 54.0 | 40.97 | 41 | 45 | 1.607 | m3 | 16.07 |
| 2p-hibrido-gravidade-GN-verao (hardware do inverno) | sim | - | 1x Schneider Subdrive Inline 1100 | 2.2 | 2x Rinnai REU-E351 FEA | 96.8 | 59.7 | 28.1 | 54.0 | 54.0 | 40.97 | 41 | 45 | 1.078 | m3 | 10.78 |
| 2p-hibrido-rede-GLP-inverno | NAO | jet_ok,reg_ok | - | nan | 2x Rinnai REU-E351 FEA | 96.8 | 85.7 | 27.5 | 51.7 | 51.7 | 40.97 | 41 | 45 | 1.235 | kg | 12.22 |
| 2p-hibrido-rede-GLP-verao (hardware do inverno) | NAO | jet_ok,reg_ok | - | nan | 2x Rinnai REU-E351 FEA | 96.8 | 57.2 | 27.5 | 51.7 | 51.7 | 40.97 | 41 | 45 | 0.830 | kg | 8.21 |
| 2p-hibrido-rede-GN-inverno | NAO | jet_ok,reg_ok | - | nan | 2x Rinnai REU-E351 FEA | 96.8 | 85.7 | 27.5 | 51.7 | 51.7 | 40.97 | 41 | 45 | 1.538 | m3 | 15.38 |
| 2p-hibrido-rede-GN-verao (hardware do inverno) | NAO | jet_ok,reg_ok | - | nan | 2x Rinnai REU-E351 FEA | 96.8 | 57.2 | 27.5 | 51.7 | 51.7 | 40.97 | 41 | 45 | 1.034 | m3 | 10.34 |

### T7b. Todas as configuracoes (gravidade, combustivel do config, inverno; verao com o mesmo hardware)

| configuracao | modo | ok inverno | ok verao | pressurizador | setpoint [bar] | VRP de seguranca | aquecedor(es) | P req [kW] | Q nominal tudo [L/min] | Q micro | Q tudo aberto | ajuste [C] | gas/banho inverno | gas/banho verao | R$/banho inverno |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| espiral_1p | micro | sim | sim | Schneider Subdrive Inline 1100 | 2.1 | Resideo D06F DN25 | 1x Rinnai REU-E271 FEH | 29.9 | 18.0 | 18.0 | 18.0 | 41 | 0.428 | 0.287 | 4.24 |
| espiral_1p | hibrido | sim | sim | Schneider Subdrive Inline 1100 | 1.9 | Resideo D06F DN40 | 2x Rinnai REU-E271 FEH | 53.9 | 32.5 | 18.0 | 32.5 | 41 | 0.777 | 0.522 | 7.69 |
| espiral_2p | micro | sim | sim | Schneider Subdrive Inline 1100 | 2.3 | Resideo D06F DN25 | 2x Rinnai REU-E271 FEH | 46.5 | 28.0 | 28.0 | 28.0 | 41 | 0.667 | 0.447 | 6.60 |
| espiral_2p | hibrido | sim | sim | Schneider Subdrive Inline 1100 | 2.2 | Resideo D06F DN40 | 2x Rinnai REU-E351 FEA | 89.6 | 54.0 | 28.1 | 54.0 | 41 | 1.290 | 0.866 | 12.77 |
| cilindro_porta_1p | micro | sim | sim | Schneider Subdrive Inline 1100 | 2.1 | Resideo D06F DN25 | 1x Rinnai REU-E271 FEH | 29.9 | 18.0 | 18.0 | 18.0 | 41 | 0.428 | 0.287 | 4.24 |
| cilindro_porta_1p | hibrido | sim | sim | Schneider Subdrive Inline 1100 | 1.9 | Resideo D06F DN40 | 2x Rinnai REU-E271 FEH | 53.9 | 32.5 | 18.0 | 32.5 | 41 | 0.777 | 0.522 | 7.69 |
| cilindro_porta_2p | micro | sim | sim | Schneider Subdrive Inline 1100 | 2.0 | Resideo D06F DN40 | 2x Rinnai REU-E271 FEH | 54.8 | 33.0 | 33.0 | 33.0 | 41 | 0.789 | 0.530 | 7.81 |
| cilindro_porta_2p | hibrido | sim | sim | Schneider Subdrive Inline 1100 | 2.2 | Resideo D06F DN40 | 3x Rinnai REU-E271 FEH | 101.2 | 61.0 | 33.1 | 61.0 | 41 | 1.455 | 0.976 | 14.40 |

### T7c. Furos dos bicos (um diametro por arco de microjato e um por tipo de bico de zona) e reguladores por ramo (gravidade)

| configuracao | microjatos: arco z [m]: n x d [mm] | zonas zona:q [L/min]: d [mm] | reguladores [L/min] |
|---|---|---|---|
| espiral_1p | pernas z=0.25: 4x 1.523; pernas z=0.55: 3x 1.543; pernas z=0.86: 4x 1.564; torso z=1.14: 3x 1.547; torso z=1.39: 4x 1.564 | diagonais:1: 1.330; ombros:1: 1.330; teto:0.5: 0.988; teto:0.8: 1.249 | pernas: 6+5; torso: 7 |
| espiral_2p | pernas z=0.25: 6x 1.523; pernas z=0.55: 5x 1.542; pernas z=0.86: 6x 1.563; torso z=1.14: 5x 1.546; torso z=1.39: 6x 1.563 | diagonais:1: 1.290; ombros:1: 1.291; teto:0.5: 0.935; teto:0.8: 1.183 | pernas: 9+8; torso: 6+5 |
| cilindro_porta_1p | pernas z=0.25: 4x 1.523; pernas z=0.55: 3x 1.543; pernas z=0.86: 4x 1.564; torso z=1.14: 3x 1.547; torso z=1.39: 4x 1.564 | diagonais:1: 1.330; ombros:1: 1.330; teto:0.5: 0.988; teto:0.8: 1.249 | pernas: 6+5; torso: 7 |
| cilindro_porta_2p | pernas z=0.25: 7x 1.521; pernas z=0.55: 6x 1.541; pernas z=0.86: 7x 1.562; torso z=1.14: 6x 1.546; torso z=1.39: 7x 1.562 | diagonais:1: 1.314; ombros:1: 1.317; teto:0.5: 0.947; teto:0.8: 1.198 | pernas: 10+10; torso: 7+6 |

### T8. Verificacoes por cenario (inverno, combustivel do config, espiral)

| cenario | tubos sup/quente/dist/ramal/riser/arco/zona | V max [m/s] | trecho | V linha quente | p entrada aquec. [mca] | p estat. normal [mca] | p estat. falha s/ VRP [H] [mca] | p estat. falha c/ VRP+lock-up [mca] | p estat. abertura alivio [mca] | p estat. max [mca] | NPSHd [m] | Q bomba [L/min] | H bomba [m] | folga da curva [m] | P hidr. [W] | dp Joukowsky [kPa] | dp 0,1 s [kPa] | dp 1 s Michaud [kPa] | dp t_espec. x 0,2 [kPa] | t fech. min c/ margem 5x [s] | folga min. reguladores [mca] | carga min. bicos [mca] | CV micro | residuo massa [m3/s] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1p-micro-gravidade-GLP-inverno | PEX20/PEX20/SS18/SS15/SS15/SS12/PEX16 | 1.84 | succao | 1.84 | 17.2 | 21.7 | 51.8 | 33.0 | 39.6 | 39.6 | 9.2 | 18.0 | 19.3 | 22.7 | 57 | 554 | 384 | 39 | 97 | 0.97 | 0.19 | 6.00 | 2.0e-04 | 2.7e-20 |
| 1p-micro-rede-GLP-inverno | PEX20/PEX20/SS18/SS15/SS15/SS12/PEX16 | 1.51 | succao | 1.51 | 11.3 | nan | nan | nan | nan | 15.5 | nan | nan | nan | nan | nan | 455 | 315 | 32 | 79 | 0.79 | -0.92 | 3.81 | 2.1e-02 | 2.7e-20 |
| 1p-hibrido-gravidade-GLP-inverno | PEX32/PEX32/SS22/SS15/SS15/SS12/PEX16 | 1.80 | dist | 1.28 | 15.7 | 19.7 | 51.8 | 33.0 | 39.6 | 39.6 | 11.2 | 32.5 | 15.3 | 26.7 | 81 | 383 | 267 | 27 | 67 | 0.67 | 1.01 | 6.00 | 2.0e-04 | 7.5e-20 |
| 1p-hibrido-rede-GLP-inverno | PEX32/PEX32/SS22/SS15/SS15/SS12/PEX16 | 1.74 | dist | 1.24 | 12.6 | nan | nan | nan | nan | 15.5 | nan | nan | nan | nan | nan | 370 | 258 | 26 | 65 | 0.65 | -0.42 | 5.00 | 2.0e-04 | 2.7e-20 |
| 2p-micro-gravidade-GLP-inverno | PEX25/PEX25/SS22/SS18/SS18/SS12/PEX16 | 1.84 | succao | 1.84 | 18.8 | 23.8 | 51.8 | 33.0 | 39.6 | 39.6 | 9.7 | 28.0 | 20.9 | 21.1 | 96 | 552 | 382 | 39 | 96 | 0.96 | 0.71 | 6.00 | 1.1e-03 | 5.4e-20 |
| 2p-micro-rede-GLP-inverno | PEX25/PEX25/SS22/SS18/SS18/SS12/PEX16 | 1.57 | succao | 1.57 | 11.5 | nan | nan | nan | nan | 15.5 | nan | nan | nan | nan | nan | 473 | 328 | 33 | 83 | 0.83 | -1.05 | 3.50 | 8.4e-02 | 5.4e-20 |
| 2p-hibrido-gravidade-GLP-inverno | PEX40/PEX40/SS28/SS18/SS18/SS12/PEX20 | 1.75 | dist | 1.36 | 18.3 | 22.8 | 51.8 | 33.0 | 39.6 | 39.6 | 11.2 | 54.0 | 18.4 | 23.6 | 162 | 407 | 284 | 29 | 71 | 0.71 | 0.45 | 6.00 | 1.1e-03 | 5.4e-20 |
| 2p-hibrido-rede-GLP-inverno | PEX40/PEX40/SS28/SS18/SS18/SS12/PEX20 | 1.67 | dist | 1.30 | 12.7 | nan | nan | nan | nan | 15.5 | nan | nan | nan | nan | nan | 389 | 272 | 27 | 68 | 0.68 | -0.92 | 3.81 | 2.4e-02 | 9.5e-20 |

### T8b. Cotas de carga no SPLIT por requisito (vazoes impostas, inverno/verao); a maior define o setpoint

| configuracao | modo | cotas [mca] | governante | H_SPLIT exigida [mca] | setpoint [bar] |
|---|---|---|---|---|---|
| espiral_1p | micro | bicos_pernas: 18.8; bicos_torso: 19.2; aquecedor_p_min: 6.1 | bicos_torso | 19.15 | 2.1 |
| espiral_1p | hibrido | bicos_pernas: 16.1; bicos_torso: 16.4; bicos_teto: 13.0; bicos_ombros: 10.9; bicos_diagonais: 10.9; aquecedor_p_min: 5.7 | bicos_torso | 16.40 | 1.9 |
| espiral_2p | micro | bicos_pernas: 16.4; bicos_torso: 20.2; aquecedor_p_min: 6.0 | bicos_torso | 20.16 | 2.3 |
| espiral_2p | hibrido | bicos_pernas: 15.8; bicos_torso: 19.6; bicos_teto: 13.3; bicos_ombros: 12.1; bicos_diagonais: 12.1; aquecedor_p_min: 5.7 | bicos_torso | 19.58 | 2.2 |
| cilindro_porta_1p | micro | bicos_pernas: 18.8; bicos_torso: 19.2; aquecedor_p_min: 6.1 | bicos_torso | 19.15 | 2.1 |
| cilindro_porta_1p | hibrido | bicos_pernas: 16.1; bicos_torso: 16.4; bicos_teto: 13.0; bicos_ombros: 10.9; bicos_diagonais: 10.9; aquecedor_p_min: 5.7 | bicos_torso | 16.40 | 1.9 |
| cilindro_porta_2p | micro | bicos_pernas: 15.9; bicos_torso: 17.9; aquecedor_p_min: 5.7 | bicos_torso | 17.91 | 2.0 |
| cilindro_porta_2p | hibrido | bicos_pernas: 17.0; bicos_torso: 19.0; bicos_teto: 13.7; bicos_ombros: 12.9; bicos_diagonais: 12.9; aquecedor_p_min: 5.8 | bicos_torso | 19.00 | 2.2 |

### T9. Espera e desperdicio ate a agua quente (aquecedor -> box, linha do config + 1 m, isolada 13 mm), inverno

| cenario | tubo quente | V linha [L] | beta | t min [s] | t max [s] | desperd. min [L] | desperd. max [L] | E armaz. linha [kJ] | tau resfr. [min] | queda T regime [K] | perda regime [W] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1p-micro-gravidade-GLP-inverno | PEX20 | 1.47 | 0.48 | 15.7 | 20.8 | 4.7 | 6.3 | 189 | 76 | 0.03 | 37 |
| 1p-hibrido-gravidade-GLP-inverno | PEX32 | 3.80 | 0.47 | 15.5 | 20.5 | 8.4 | 11.1 | 487 | 143 | 0.02 | 50 |
| 2p-micro-gravidade-GLP-inverno | PEX25 | 2.29 | 0.48 | 16.3 | 21.8 | 7.6 | 10.2 | 296 | 103 | 0.02 | 43 |
| 2p-hibrido-gravidade-GLP-inverno | PEX40 | 5.94 | 0.47 | 15.3 | 20.1 | 13.8 | 18.1 | 761 | 192 | 0.02 | 59 |

### T10. Distancia L aquecedor -> box: espera e desperdicio (1p micro: vazao, tubo quente e ajuste do projeto, isolado, + coletor)

| L [m] | t min [s] | t max [s] | desperd. max [L] | queda T regime [K] |
|---|---|---|---|---|
| 3 | 13.0 | 16.8 | 5.0 | 0.01 |
| 5 | 14.0 | 18.4 | 5.5 | 0.02 |
| 8 | 15.7 | 20.8 | 6.3 | 0.03 |
| 12 | 17.8 | 24.1 | 7.2 | 0.04 |
| 15 | 19.5 | 26.5 | 7.9 | 0.06 |
| 20 | 22.2 | 30.5 | 9.2 | 0.07 |

### T11. Recirculacao sob demanda (laco ida+volta, L = 8 m, Q_rec = 5 L/min, 45 C)

| tubo | t pre-aquec. [s] | E/ciclo [kJ] | tau [min] | perda laco @5 L/min [mca] | H TP40 Thermo @5 L/min [mca] (curva H) |
|---|---|---|---|---|---|
| PEX16 | 35 | 257 | 55 | 1.72 | 5.76 |
| PEX20 | 51 | 400 | 75 | 0.72 | 5.76 |
| CPVC15 | 31 | 228 | 52 | 1.35 | 5.76 |
| CU15 | 38 | 286 | 62 | 0.79 | 5.76 |

### T12. Comparacao de tubos para a linha quente (Q = 13 L/min, L = 9 m, 45 C = trava, isolamento 13 mm)

| tubo | material | DI [mm] | V [m/s] | J [mca/m] | perda [W/m] | queda T [K] | beta | espera max [s] | desperd. [L] | tau [min] | a [m/s] | p serv. 70 C [mca] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PPR20 | PPR PN20 | 13.2 | 1.58 | 0.234 | 5.37 | 0.05 | 0.51 | 8.6 | 1.9 | 66 | 376 | 61 |
| PPR25 | PPR PN20 | 16.6 | 1.00 | 0.077 | 6.15 | 0.06 | 0.50 | 13.5 | 2.9 | 91 | 374 | 61 |
| PEX16 | PEX-b SDR7.4 | 11.6 | 2.05 | 0.440 | 4.85 | 0.05 | 0.47 | 6.5 | 1.4 | 55 | 301 | 71 |
| PEX20 | PEX-b SDR7.4 | 14.4 | 1.33 | 0.153 | 5.54 | 0.06 | 0.49 | 10.0 | 2.2 | 75 | 303 | 71 |
| PEX25 | PEX-b SDR7.4 | 18.0 | 0.85 | 0.052 | 6.37 | 0.06 | 0.49 | 15.7 | 3.4 | 102 | 303 | 71 |
| CPVC15 | CPVC SDR11 | 12.3 | 1.83 | 0.334 | 4.59 | 0.05 | 0.17 | 5.7 | 1.2 | 52 | 519 | 123 |
| CPVC22 | CPVC SDR11 | 18.0 | 0.85 | 0.052 | 5.75 | 0.06 | 0.17 | 12.3 | 2.7 | 89 | 519 | 123 |
| CU15 | Cobre classe E | 14.0 | 1.41 | 0.168 | 4.80 | 0.05 | 0.12 | 7.2 | 1.6 | 62 | 1230 | 300 |
| CU22 | Cobre classe E | 20.8 | 0.64 | 0.025 | 6.07 | 0.06 | 0.10 | 15.5 | 3.4 | 106 | 1186 | 300 |

### T13. Dois aquecedores em paralelo (2 x 35 L, 56 L/min): divisao de vazao

- tichelmann: Q1 = 29.95 L/min, Q2 = 29.95 L/min, Q1/Q2 = 1.0000
- assimetrico: Q1 = 31.73 L/min, Q2 = 27.23 L/min, Q1/Q2 = 1.1654

### T14. Carga minima de alimentacao SEM pressurizador (cotas lineares de pressao; espiral, inverno)

| cenario | valor minimo | grandeza |
|---|---|---|
| 1p-micro-gravidade | 22.5 | z caixa [m] |
| 1p-micro-rede | 22.0 | p rede dinamica [mca] |
| 1p-hibrido-gravidade | 17.6 | z caixa [m] |
| 1p-hibrido-rede | 17.1 | p rede dinamica [mca] |
| 2p-micro-gravidade | 23.0 | z caixa [m] |
| 2p-micro-rede | 22.5 | p rede dinamica [mca] |
| 2p-hibrido-gravidade | 20.8 | z caixa [m] |
| 2p-hibrido-rede | 20.3 | p rede dinamica [mca] |

### T14b. Alternativas de aquecedor COM TRAVA de 45 C documentada (unidades iguais; P_util >= 1,05 P_req, p_min e acionamento no menor modo)

- 1p-micro-gravidade-GLP-inverno: P_req = 29.9 kW -> 1x Rinnai REU-E271 FEH @ 41 C (R$ 4,400); 1x Rinnai REU-E331 FEH @ 41 C (R$ 5,600); 1x Rinnai REU-E351 FEA @ 41 C (R$ 6,450)
- 1p-micro-gravidade-GN-inverno: P_req = 29.9 kW -> 1x Rinnai REU-E271 FEH @ 41 C (R$ 4,400); 1x Rinnai REU-E331 FEH @ 41 C (R$ 5,600); 1x Rinnai REU-E351 FEA @ 41 C (R$ 6,450)
- 1p-micro-rede-GLP-inverno: P_req = 24.5 kW -> 1x Rinnai REU-E271 FEH @ 41 C (R$ 4,400); 1x Rinnai REU-E331 FEH @ 41 C (R$ 5,600); 1x Rinnai REU-E351 FEA @ 41 C (R$ 6,450)
- 1p-micro-rede-GN-inverno: P_req = 24.5 kW -> 1x Rinnai REU-E271 FEH @ 41 C (R$ 4,400); 1x Rinnai REU-E331 FEH @ 41 C (R$ 5,600); 1x Rinnai REU-E351 FEA @ 41 C (R$ 6,450)
- 1p-hibrido-gravidade-GLP-inverno: P_req = 53.9 kW -> 2x Rinnai REU-E271 FEH @ 41 C (R$ 8,800); 2x Rinnai REU-E331 FEH @ 41 C (R$ 11,200); 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 1p-hibrido-gravidade-GN-inverno: P_req = 53.9 kW -> 2x Rinnai REU-E271 FEH @ 41 C (R$ 8,800); 2x Rinnai REU-E331 FEH @ 41 C (R$ 11,200); 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 1p-hibrido-rede-GLP-inverno: P_req = 52.1 kW -> 2x Rinnai REU-E271 FEH @ 41 C (R$ 8,800); 2x Rinnai REU-E331 FEH @ 41 C (R$ 11,200); 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 1p-hibrido-rede-GN-inverno: P_req = 52.1 kW -> 2x Rinnai REU-E271 FEH @ 41 C (R$ 8,800); 2x Rinnai REU-E331 FEH @ 41 C (R$ 11,200); 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 2p-micro-gravidade-GLP-inverno: P_req = 46.5 kW -> 2x Rinnai REU-E271 FEH @ 41 C (R$ 8,800); 2x Rinnai REU-E331 FEH @ 41 C (R$ 11,200); 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 2p-micro-gravidade-GN-inverno: P_req = 46.5 kW -> 2x Rinnai REU-E271 FEH @ 41 C (R$ 8,800); 2x Rinnai REU-E331 FEH @ 41 C (R$ 11,200); 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 2p-micro-rede-GLP-inverno: P_req = 39.8 kW -> 1x Rinnai REU-E331 FEH @ 41 C (R$ 5,600); 1x Rinnai REU-E351 FEA @ 41 C (R$ 6,450)
- 2p-micro-rede-GN-inverno: P_req = 39.8 kW -> 1x Rinnai REU-E331 FEH @ 41 C (R$ 5,600); 1x Rinnai REU-E351 FEA @ 41 C (R$ 6,450)
- 2p-hibrido-gravidade-GLP-inverno: P_req = 89.6 kW -> 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 2p-hibrido-gravidade-GN-inverno: P_req = 89.6 kW -> 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 2p-hibrido-rede-GLP-inverno: P_req = 85.7 kW -> 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)
- 2p-hibrido-rede-GN-inverno: P_req = 85.7 kW -> 2x Rinnai REU-E351 FEA @ 41 C (R$ 12,900)

### T14c. Selecao do pressurizador UNICO de pressao constante (catalogo com curva Q-H tabelada, gravidade, inverno)

| cenario | modelo | ok | setpoint [bar] | Q tudo aberto [L/min] | H max da curva em Q [m] | folga [m] | estatica falha s/ VRP [mca] | estatica max c/ VRP e alivio [mca] | P2 publicada [W] | P hidr. [W] | adotado |
|---|---|---|---|---|---|---|---|---|---|---|---|
| espiral_1p/micro | Schneider Subdrive Inline 1100 | sim | 2.1 | 18.0 | 42.0 | 22.7 | 51.8 | 39.6 | 883 | 57 | <- |
| espiral_1p/hibrido | Schneider Subdrive Inline 1100 | sim | 1.9 | 32.5 | 42.0 | 26.7 | 51.8 | 39.6 | 883 | 81 | <- |
| espiral_2p/micro | Schneider Subdrive Inline 1100 | sim | 2.3 | 28.0 | 42.0 | 21.1 | 51.8 | 39.6 | 883 | 96 | <- |
| espiral_2p/hibrido | Schneider Subdrive Inline 1100 | sim | 2.2 | 54.0 | 42.0 | 23.6 | 51.8 | 39.6 | 883 | 162 | <- |

Bombas de pressao constante sem curva publicada por pontos (fora da selecao, revisao N4): Grundfos SCALA2 3-45; Komeco Smartpress 37.

### T14d. Aquecedores: lista discreta de ajustes, trava de 45 C no proprio aparelho (fonte) e ajuste adotado (N1)

| modelo | ajustes [C] | trava de 45 C | ajuste adotado [C] |
|---|---|---|---|
| Rinnai REU-E151 FEH | nao verificada | NAO documentada -> excluido da selecao | - |
| Komeco KO 20 DI | nao verificada | NAO documentada -> excluido da selecao | - |
| Rinnai REU-E211 FEH | nao verificada | NAO documentada -> excluido da selecao | - |
| Rinnai REU-E271 FEH | 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 48, 50, 55, 60 | manual REU-E271/331 (madeiramadeira 925124), sec. 8: trava do maximo em 45 C pelo menu H0 -> H1 | 41 |
| Komeco KO 31 DI | nao verificada | NAO documentada -> excluido da selecao | - |
| Rinnai REU-E331 FEH | 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 48, 50, 55, 60 | manual REU-E271/331 (madeiramadeira 925124), sec. 8: trava do maximo em 45 C pelo menu H0 -> H1 | - |
| Rinnai REU-E351 FEA | 35, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 50, 55, 60 | manual REU-E351 FEA (madeiramadeira 983431), sec. 8a: trava do maximo em 45 C por chave DIP (assistencia tecnica Rinnai) | 41 |
| Komeco KO 36 Home | nao verificada | NAO documentada -> excluido da selecao | - |

### T14e. Corte termoativado ASSE 1062 por ramal (R3, C-1): unidades, vazao, perda e sobretemperatura transitoria

Modelo: Heatguard ShowerSafe 24718; atuacao 47.2 +- 1.1 C; vazao max. 15.1 L/min/un (uso <= 90 %); perda a vazao max. 0.50 bar [H-TAFR-1]; fonte https://bim.rwc.com/Asset/HG_TAFR-2014.pdf ; https://bim.rwc.com/item/thermostatic-mixing-valves-tmv/tmv-tafr-lf/24718

| cenario | ramal: n, Q max, perda max | unidades | margem disparo - trava [K] | Q antes [L/min] | Q depois [L/min] | T pico conservador [C] | V quente 9 s [L] | corte atua |
|---|---|---|---|---|---|---|---|---|
| 1p-micro-gravidade-GLP-inverno | pernas: 1x, 11.0 L/min, 2.70 mca; torso: 1x, 7.0 L/min, 1.09 mca | 2 | 1.11 | 18.0 | 11.0 | 56.2 | 1.65 | sim |
| 1p-micro-rede-GLP-inverno | pernas: 1x, 10.7 L/min, 2.55 mca; torso: 1x, 5.6 L/min, 0.70 mca | 2 | 1.11 | 14.8 | 10.7 | 50.2 | 1.60 | sim |
| 1p-hibrido-gravidade-GLP-inverno | pernas: 1x, 11.0 L/min, 2.70 mca; torso: 1x, 7.0 L/min, 1.09 mca; teto: 1x, 7.5 L/min, 1.25 mca; ombros: 1x, 4.0 L/min, 0.36 mca; diagonais: 1x, 3.0 L/min, 0.20 mca | 5 | 1.11 | 32.5 | 11.0 | 87.8 | 1.65 | sim |
| 1p-hibrido-rede-GLP-inverno | pernas: 1x, 11.0 L/min, 2.70 mca; torso: 1x, 7.0 L/min, 1.09 mca; teto: 1x, 7.6 L/min, 1.30 mca; ombros: 1x, 4.1 L/min, 0.37 mca; diagonais: 1x, 3.0 L/min, 0.21 mca | 5 | 1.11 | 31.4 | 11.0 | 85.5 | 1.65 | sim |
| 2p-micro-gravidade-GLP-inverno | pernas: 2x, 17.0 L/min, 1.62 mca; torso: 1x, 11.0 L/min, 2.70 mca | 3 | 1.11 | 28.0 | 17.0 | 56.5 | 2.56 | sim |
| 2p-micro-rede-GLP-inverno | pernas: 2x, 17.0 L/min, 1.61 mca; torso: 1x, 8.5 L/min, 1.59 mca | 3 | 1.11 | 24.0 | 17.0 | 50.9 | 2.55 | sim |
| 2p-hibrido-gravidade-GLP-inverno | pernas: 2x, 17.0 L/min, 1.62 mca; torso: 1x, 11.0 L/min, 2.70 mca; teto: 2x, 15.0 L/min, 1.25 mca; ombros: 1x, 6.0 L/min, 0.80 mca; diagonais: 1x, 5.0 L/min, 0.56 mca | 7 | 1.11 | 54.0 | 17.0 | 93.0 | 2.56 | sim |
| 2p-hibrido-rede-GLP-inverno | pernas: 2x, 17.0 L/min, 1.61 mca; torso: 1x, 10.5 L/min, 2.44 mca; teto: 2x, 15.4 L/min, 1.33 mca; ombros: 1x, 6.2 L/min, 0.85 mca; diagonais: 1x, 5.1 L/min, 0.59 mca | 7 | 1.11 | 51.7 | 17.0 | 89.9 | 2.55 | sim |

### T15. Sensibilidade (1p micro gravidade, inverno)

| parametro | valor | P req [kW] | ajuste aquecedor [C] | d max microjato [mm] | setpoint [bar] | gas/banho | aquecedor | ok | falhas |
|---|---|---|---|---|---|---|---|---|---|
| perda interna aquecedor dh_n [mca] | 2.0 | 29.85 | 41 | 1.564 | 2.0 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| perda interna aquecedor dh_n [mca] | 4.0 | 29.85 | 41 | 1.564 | 2.1 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| perda interna aquecedor dh_n [mca] | 8.0 | 29.86 | 41 | 1.564 | 2.3 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| T alvo no corpo [C] | 38.0 | 27.39 | 39 | 1.564 | 2.1 | 0.393 | Rinnai REU-E271 FEH | sim | - |
| T alvo no corpo [C] | 40.0 | 29.85 | 41 | 1.564 | 2.1 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| T alvo no corpo [C] | 42.0 | 32.32 | 43 | 1.564 | 2.1 | 0.464 | Rinnai REU-E271 FEH | sim | - |
| Cd do bico | 0.65 | 29.85 | 41 | 1.735 | 2.1 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| Cd do bico | 0.8 | 29.85 | 41 | 1.564 | 2.1 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| Cd do bico | 0.95 | 29.85 | 41 | 1.435 | 2.1 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| vazao por microjato (x 1,0 L/min) | 0.5 | 15.54 | 42 | 1.106 | 1.7 | 0.224 | Rinnai REU-E271 FEH | sim | - |
| vazao por microjato (x 1,0 L/min) | 1.0 | 29.85 | 41 | 1.564 | 2.1 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| vazao por microjato (x 1,0 L/min) | 1.5 | 44.81 | 41 | 1.915 | 2.3 | 0.643 | Rinnai REU-E351 FEA | sim | - |
| distancia aquecedor-box L [m] | 4.0 | 29.86 | 41 | 1.564 | 2.0 | 0.426 | Rinnai REU-E271 FEH | sim | - |
| distancia aquecedor-box L [m] | 8.0 | 29.85 | 41 | 1.564 | 2.1 | 0.428 | Rinnai REU-E271 FEH | sim | - |
| distancia aquecedor-box L [m] | 15.0 | 29.86 | 41 | 1.564 | 2.3 | 0.432 | Rinnai REU-E271 FEH | sim | - |

### T16. Curvas dos pressurizadores (ajuste) e rendimento base PCI

| modelo | tipo | c0 [m] | c1 [m/(L/min)] | c2 [m/(L/min)^2] | Q max | H@15 | H@40 | P [W] |
|---|---|---|---|---|---|---|---|---|
| Schneider Subdrive Inline 1100 | pressao constante, curva TABELADA (adotavel) | 41.43 | 0.1845 | -0.002370 | 148.3 | 42.0 | 42.0 | 882.6 |
| Grundfos SCALA2 3-45 | pressao constante, so extremos (referencia) | 45.00 | 0.0000 | -0.007200 | 79.1 | 43.4 | 33.5 | 550 |
| Komeco Smartpress 37 | pressao constante, so extremos (referencia) | 37.00 | 0.0000 | -0.002092 | 133.0 | 36.5 | 33.7 | 550 |
| Komeco TP 820 | rotacao fixa (so referencia) | 34.00 | -0.9214 | -0.001429 | 35.0 | 19.9 | -5.1 | 180 |
| Komeco TP 825 | rotacao fixa (so referencia) | 38.00 | -0.9424 | 0.000896 | 42.0 | 24.1 | 1.7 | 370 |
| Lorenzetti PL-20 | rotacao fixa (so referencia) | 20.00 | 0.0000 | -0.011338 | 42.0 | 17.4 | 1.9 | 350 |
| Lorenzetti PL-400P | rotacao fixa (so referencia) | 40.00 | 0.0000 | -0.028444 | 37.5 | 33.6 | -5.5 | 370 |
| Komeco UP 725 | rotacao fixa (so referencia) | 40.00 | 0.0000 | -0.028444 | 37.5 | 33.6 | -5.5 | 370 |

eta_PCI (GLP) = 0.9092; eta_PCI (GN) = 0.9209
- Rinnai REU-E151 FEH (15 L): P_util GLP = 20.74 kW; GN = 20.74 kW
- Komeco KO 20 DI (20 L): P_util GLP = 26.26 kW; GN = 28.34 kW
- Rinnai REU-E211 FEH (21 L): P_util GLP = 29.03 kW; GN = 29.03 kW
- Rinnai REU-E271 FEH (27 L): P_util GLP = 37.32 kW; GN = 37.32 kW
- Komeco KO 31 DI (31 L): P_util GLP = 41.47 kW; GN = 42.85 kW
- Rinnai REU-E331 FEH (32,5 L): P_util GLP = 44.93 kW; GN = 44.93 kW
- Rinnai REU-E351 FEA (35 L): P_util GLP = 48.38 kW; GN = 48.38 kW
- Komeco KO 36 Home (36 L): P_util GLP = 49.76 kW; GN = 49.76 kW

### T17. Ramal de gas (cobre classe E, L = 10 m + 6 cotovelos + registro), consumo maximo dos aquecedores adotados

| aquecedor(es) | gas | consumo max. | un. | tubo | V [m/s] | dp [Pa] | dp/p [%] | ok (<=10 %, <=20 m/s) |
|---|---|---|---|---|---|---|---|---|
| 1x Rinnai REU-E271 FEH | GLP | 3.18 | kg/h | CU15 | 2.6 | 205 | 7.3 | True |
| 1x Rinnai REU-E271 FEH | GLP | 3.18 | kg/h | CU22 | 1.2 | 34 | 1.2 | True |
| 1x Rinnai REU-E271 FEH | GLP | 3.18 | kg/h | CU28 | 0.7 | 11 | 0.4 | True |
| 1x Rinnai REU-E271 FEH | GN | 3.96 | m3/h | CU15 | 7.1 | 572 | 28.6 | False |
| 1x Rinnai REU-E271 FEH | GN | 3.96 | m3/h | CU22 | 3.2 | 94 | 4.7 | True |
| 1x Rinnai REU-E271 FEH | GN | 3.96 | m3/h | CU28 | 1.9 | 28 | 1.4 | True |
| 2x Rinnai REU-E271 FEH | GLP | 6.36 | kg/h | CU15 | 5.2 | 717 | 25.6 | False |
| 2x Rinnai REU-E271 FEH | GLP | 6.36 | kg/h | CU22 | 2.4 | 118 | 4.2 | True |
| 2x Rinnai REU-E271 FEH | GLP | 6.36 | kg/h | CU28 | 1.4 | 37 | 1.3 | True |
| 2x Rinnai REU-E271 FEH | GN | 7.92 | m3/h | CU15 | 14.3 | 1976 | 98.8 | False |
| 2x Rinnai REU-E271 FEH | GN | 7.92 | m3/h | CU22 | 6.5 | 324 | 16.2 | False |
| 2x Rinnai REU-E271 FEH | GN | 7.92 | m3/h | CU28 | 3.9 | 103 | 5.1 | True |
| 2x Rinnai REU-E351 FEA | GLP | 8.24 | kg/h | CU15 | 6.8 | 1151 | 41.1 | False |
| 2x Rinnai REU-E351 FEA | GLP | 8.24 | kg/h | CU22 | 3.1 | 189 | 6.8 | True |
| 2x Rinnai REU-E351 FEA | GLP | 8.24 | kg/h | CU28 | 1.8 | 60 | 2.2 | True |
| 2x Rinnai REU-E351 FEA | GN | 10.27 | m3/h | CU15 | 18.5 | 3159 | 158.0 | False |
| 2x Rinnai REU-E351 FEA | GN | 10.27 | m3/h | CU22 | 8.4 | 518 | 25.9 | False |
| 2x Rinnai REU-E351 FEA | GN | 10.27 | m3/h | CU28 | 5.1 | 165 | 8.2 | True |
| 3x Rinnai REU-E271 FEH | GLP | 9.54 | kg/h | CU15 | 7.8 | 1503 | 53.7 | False |
| 3x Rinnai REU-E271 FEH | GLP | 9.54 | kg/h | CU22 | 3.5 | 247 | 8.8 | True |
| 3x Rinnai REU-E271 FEH | GLP | 9.54 | kg/h | CU28 | 2.1 | 79 | 2.8 | True |
| 3x Rinnai REU-E271 FEH | GN | 11.88 | m3/h | CU15 | 21.4 | 4117 | 205.9 | False |
| 3x Rinnai REU-E271 FEH | GN | 11.88 | m3/h | CU22 | 9.7 | 676 | 33.8 | False |
| 3x Rinnai REU-E271 FEH | GN | 11.88 | m3/h | CU28 | 5.8 | 215 | 10.8 | False |

### T18. Ramal do TORSO (dosador no grafo): perdas, pressoes, faixa valida do dosador e purga 2000 -> 1 ppm (gravidade, inverno)

| configuracao | Q torso regulada [L/min] | tol. regulador [%] | p bicos [bar] | p entrada venturi [bar] | garganta [mm] | dh EC [mca] | dh venturi perm. [mca] | dh mist. estatico [mca] | dh AVB [mca] | Q valida do dosador [L/min] | Q(1+-tol) dentro? | purga nominal [L] | purga conservadora [L] | enxague do procedimento [s] | volume a jusante [L] | purga nominal [s] | Re min |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| espiral_1p | 7.0 | 15 | 0.595 | 0.793 | 5.76 | 0.70 | 0.16 | 0.50 | 0.12 | 3.1-12.8 | sim | 1.70 | 3.30 | 35 | 0.502 | 14.6 | 2908 |
| espiral_2p | 11.0 | 15 | 0.597 | 0.868 | 7.17 | 0.71 | 0.17 | 1.23 | 0.13 | 4.4-20.1 | sim | 3.07 | 5.64 | 40 | 0.825 | 16.7 | 2907 |
| cilindro_porta_1p | 7.0 | 15 | 0.595 | 0.793 | 5.76 | 0.70 | 0.16 | 0.50 | 0.12 | 3.1-12.8 | sim | 1.85 | 3.53 | 40 | 0.540 | 15.9 | 2908 |
| cilindro_porta_2p | 13.0 | 15 | 0.597 | 0.932 | 7.75 | 0.80 | 0.17 | 1.72 | 0.18 | 5.1-23.8 | sim | 3.79 | 6.88 | 40 | 0.921 | 17.5 | 2904 |

### T19. CIP por unidade de servico desconectada (carretel por ramo; citrico 0,5 %, 2 min por ramo, enxague ate 1 mg/L)

| configuracao | ramo | Q [L/min] | carga no engate [mca] | solucao [L] | acido [g] | enxague modelo [L] | Re min |
|---|---|---|---|---|---|---|---|
| espiral_1p | pernas | 11.0 | 6.8 | 22.0 | 110 | 1.64 | 2477 |
| espiral_1p | torso | 7.0 | 8.2 | 14.0 | 70 | 1.19 | 2477 |
| espiral_1p | teto | 7.5 | 12.2 | 15.0 | 75 | 0.53 | 17134 |
| espiral_1p | ombros | 4.0 | 13.2 | 8.0 | 40 | 0.95 | 2476 |
| espiral_1p | diagonais | 3.0 | 13.4 | 6.0 | 30 | 0.80 | 2476 |
| espiral_2p | pernas | 17.0 | 6.8 | 34.0 | 170 | 3.26 | 2478 |
| espiral_2p | torso | 11.0 | 8.9 | 22.0 | 110 | 2.31 | 2475 |
| espiral_2p | teto | 15.0 | 13.9 | 30.0 | 150 | 1.66 | 13801 |
| espiral_2p | ombros | 6.0 | 14.6 | 12.0 | 60 | 1.70 | 2475 |
| espiral_2p | diagonais | 5.0 | 14.9 | 10.0 | 50 | 1.52 | 2476 |
