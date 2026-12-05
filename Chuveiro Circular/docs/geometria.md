# Geometria e layout dos bicos: chuveiro espiral → cilindro

Escopo: só **geometria, ergonomia e layout dos bicos**. Hidráulica e térmica (perdas, pressões, aquecedor) ficam com outro agente, que recebe as tabelas `drawings/data/*_bicos.csv` e `drawings/data/resumo.json`.

Código: `model/geometry.py` (módulo), `model/make_drawings.py` (desenhos), `model/tests/test_geometry.py` (38 testes, `cd model && python -m pytest -q`).
Unidades SI (m, rad, L/min). O ângulo polar é medido a partir de $+x$, no sentido anti-horário, e $z=0$ é o piso acabado.

---

## 1. Notação

| símbolo | significado | default 1p / 2p |
|---|---|---|
| $R$ | raio da **face interna** do cilindro | 0,60 / 1,00 m |
| $t$ | espessura da parede | 0,06 m |
| $w$ | largura livre do corredor (face a face) | 0,65 m |
| $R_c = R + t/2$ | raio da linha média (linha neutra) do cilindro | |
| $H = w + t$ | quanto a linha média sobe radialmente, do cilindro até a volta externa | 0,71 m |
| $r_i = R+t,\; r_o = r_i + w$ | raios das faces que limitam o corredor | |
| $\theta_s$ | ângulo do lábio (ponta interna da parede) = abertura para o interior | derivado |
| $\psi_r$ | varredura angular da transição espiral | $=\theta_s$ |
| $\psi_\text{end}$ | ângulo da boca (ponta externa) | derivado |
| $\Lambda = \psi_\text{end}-\theta_s$ | comprimento angular do corredor | derivado |

A parede é uma única curva, descrita pela linha média em coordenadas polares com o **ângulo desenrolado** $\varphi \in [\theta_s,\, 2\pi + \psi_\text{end}]$:

* $\varphi\in[\theta_s, 2\pi]$: arco circular de raio $R_c$ (o cilindro);
* $\varphi\in[2\pi, 2\pi+\psi_r]$: transição espiral, na qual o raio vai de $R_c$ a $R_c+H$;
* $\varphi\in[2\pi+\psi_r, 2\pi+\psi_\text{end}]$: volta externa concêntrica de raio $R_c+H$, que é a parede externa do corredor.

Escrevemos $\psi = \varphi - 2\pi$. As faces da parede são os offsets $\pm t/2$ da linha média na direção normal.

---

## 2. Escolha da curva

### 2.1 Condições de junção em coordenadas polares

Para $r(\theta)$ de classe $C^2$, a tangente faz com o raio vetor um ângulo $\gamma$ tal que $\cot\gamma = r'/r$, e a curvatura com sinal é

$$
\kappa(\theta)=\frac{r^2+2r'^2-r\,r''}{\left(r^2+r'^2\right)^{3/2}}.
$$

O círculo $r\equiv R_c$ tem $\gamma=\pi/2$ e $\kappa = 1/R_c$. Se uma curva $r(\theta)$ encontra o círculo em $\theta_0$ com $r(\theta_0)=R_c$:

* **G1** (tangente contínua) $\iff \gamma(\theta_0)=\pi/2 \iff r'(\theta_0)=0$;
* **G2** (curvatura contínua), dado G1: $\kappa(\theta_0) = \dfrac{R_c^2 - R_c r''}{R_c^3} = \dfrac1{R_c}-\dfrac{r''}{R_c^2}$. Logo G2 $\iff r''(\theta_0)=0$.

A mesma conta vale na junção com a volta externa de raio $R_c+H$. **Conclusão: a transição deve satisfazer $r'=r''=0$ nas duas pontas.** A condição G2 implica ainda que a curvatura nunca salta, o que importa para curvar a chapa (vidro ou acrílico curvado, chapa metálica) e para o reflexo da superfície acabada, que não deve mostrar "quina de luz".

### 2.2 Curvas rejeitadas

* **Espiral de Arquimedes** $r = a + b\theta$ ($b\ne 0$): $r'\equiv b\neq0$, então nem G1 vale. No encontro com o círculo $r=a$ a tangente faz o ângulo $\arctan(b/a)$ (teste `test_archimedean_spiral_cannot_be_G1`). Para $a=0{,}63$ e uma subida de $0{,}71$ m em meia volta, o ângulo dá $19,7^\circ$ de quina.
* **Espiral logarítmica** $r = a e^{k\theta}$: $r'/r \equiv k$, então $\gamma$ é constante $\neq\pi/2$. Nunca é G1 com um círculo concêntrico.
* **Clotóide (Euler)**, com $\kappa(s)$ afim no comprimento de arco: é G2 por construção, mas (i) não tem forma fechada (integrais de Fresnel); (ii) ligar dois círculos concêntricos exige um par de clotóides e um *shooting* de 2–3 parâmetros; (iii) a largura do corredor não sai constante. Fica como alternativa possível, sem vantagem mensurável aqui.

### 2.3 Curva escolhida: espiral hiperbólica suavizada (blend $C^2$ em $u = 1/r$)

Trabalhamos com o inverso do raio, $u = 1/r$:

$$
\boxed{\;u(\psi) = u_0 - \Delta\,S_k\!\left(\frac{\psi}{\psi_r}\right),\qquad u_0 = \frac1{R_c},\quad \Delta = \frac1{R_c}-\frac1{R_c+H}\;}
$$

Aqui $S_k$ é o *smoothstep* polinomial de Hermite de grau $k$, com $S_k=0$ para $x\le0$ e $S_k=1$ para $x\ge1$:

$$
S_5(x) = 10x^3 - 15x^4 + 6x^5,\qquad S_7(x) = 35x^4 - 84x^5 + 70x^6 - 20x^7 .
$$

$S_5$ é o **único** polinômio de grau 5 que satisfaz as 6 condições $S(0)=0, S(1)=1, S'(0)=S'(1)=S''(0)=S''(1)=0$, ou seja, é o blend de grau mínimo para G2. $S_7$ zera também $S'''$ e dá G3.

**Por que em $u$ e não em $r$:**

1. *Forma em espiral clássica.* Com $u$ afim em $\theta$ temos $r = a/\theta$, a **espiral hiperbólica**. A transição é uma espiral hiperbólica cujos extremos foram suavizados ($C^2$) para colar nos dois círculos.
2. *A condição G2 é a mesma.* $r' = -u'/u^2$ e $r'' = 2u'^2/u^3 - u''/u^2$, então $u'=u''=0 \iff r'=r''=0$.
3. *A convexidade vira uma condição LINEAR.* Substituindo $r=1/u$ na fórmula de $\kappa$:

$$
\kappa = \frac{u^3\,(u''+u)}{\left(u^2+u'^2\right)^{3/2}}
\quad\Longrightarrow\quad
\kappa>0 \iff u''+u>0 ,
$$

que é a equação de Binet da mecânica orbital. Com $u'' = -\Delta S''(x)/\psi_r^2$, onde $x=\psi/\psi_r$:

$$
\kappa>0\ \ \forall x \iff \psi_r^2 > \max_{x\in[0,1]} \frac{\Delta\, S_k''(x)}{u_0 - \Delta S_k(x)}
\quad\Longrightarrow\quad
\psi_{r,\min} = \sqrt{\max_x \left[\frac{\Delta S_k''(x)}{u_0-\Delta S_k(x)}\right]_+ } .
$$

Isso é forma fechada, a menos de um máximo 1-D. `test_convexity_threshold_is_sharp` confirma que $1{,}02\,\psi_{r,\min}$ dá $\kappa_{\min}>0$ e $0{,}98\,\psi_{r,\min}$ dá $\kappa_{\min}<0$.

**Por que exigir convexidade** ($\kappa>0$ em toda a parede): a tangente gira de forma monotônica, a chapa é curvada num só sentido, não aparecem bolsões côncavos que acumulam água, e a fórmula exata de comprimento das faces (§3.2) vale.

**Cota inferior para qualquer transição convexa.** Uma curva convexa fica do lado do centro de cada uma das suas tangentes. A tangente na junção é a reta $x = R_c$, então $r\cos\psi \le R_c$. Para chegar a $r = R_c+H$ é preciso

$$
\psi_r \;\ge\; \arccos\frac{R_c}{R_c+H}.
$$

| transição (1p: $R_c=0{,}63$, $H=0{,}71$) | $\psi_{r,\min}$ |
|---|---|
| cota inferior (qualquer curva convexa) | 62,0° |
| **blend em $u$ ($S_5$), escolhido** | **102,2°** |
| blend em $r$ ($r = R_c + H S_5$) | 131,8° |

O blend em $u$ economiza cerca de 30° de varredura em relação ao blend ingênuo em $r$ e mantém o raio mínimo de curvatura em 0,57 m (1p) e 0,81 m (2p), folgado para fabricação (o parâmetro `min_bend_radius` vale 0,15 m). Chegar mais perto da cota exigiria um problema de controle ótimo com $\kappa\le\kappa_\max$ (pendência opcional).

**Escolha do lábio:** $\theta_s = \max\big(\theta_\text{porta},\,(1+m_c)\,\psi_{r,\min}\big)$ e $\psi_r=\theta_s$, com margem de convexidade $m_c = 10\%$. Assim a transição termina exatamente no lábio e, a partir daí, o corredor tem largura constante $w$. Aqui $\theta_\text{porta} = 2\arcsin\!\big(w_\text{porta}/2R\big)$ é o ângulo cuja corda na face interna é igual à largura livre de passagem.

### 2.4 Derivadas explícitas, usadas no código

Com $x=\psi/\psi_r$:

$$
u = u_0-\Delta S,\quad u' = -\frac{\Delta S'}{\psi_r},\quad u''=-\frac{\Delta S''}{\psi_r^2},\qquad
r = \frac1u,\quad r' = -\frac{u'}{u^2},\quad r'' = \frac{2u'^2}{u^3}-\frac{u''}{u^2}.
$$

Tangente unitária: $T \propto (r'\cos\varphi - r\sin\varphi,\; r'\sin\varphi + r\cos\varphi)$. Normal para o lado côncavo: $N = (-T_y, T_x)$.

**Verificação numérica de G0/G1/G2** (`test_G0_G1_G2_at_junctions`): em cada junção, tangente e curvatura são estimadas **só com pontos de um lado**, por diferenças finitas unilaterais de 5 pontos, sem usar as fórmulas analíticas. Resultados: salto de posição $<10^{-12}$, ângulo entre tangentes $<10^{-7}$ rad, salto relativo de curvatura $<10^{-4}$. O controle negativo com $S_3$ (só $C^1$) mostra salto de curvatura $>5\%$ (`test_cubic_blend_is_only_G1`). A curvatura analítica também é conferida contra a curvatura de Menger (circunferência por 3 pontos) ao longo de toda a curva.

---

## 3. Comprimento de arco e chapa desenvolvida

### 3.1 Linha média

$$
L = \underbrace{R_c\,(2\pi-\theta_s)}_{\text{cilindro}} + \underbrace{\int_0^{\psi_r}\!\sqrt{r^2+r'^2}\,d\psi}_{\text{transição}} + \underbrace{(R_c+H)(\psi_\text{end}-\psi_r)}_{\text{volta externa}} .
$$

O integrando é polinomial-racional e suave em $[0,\psi_r]$. O código usa Gauss–Legendre com 64 nós, que converge espectralmente. Teste: diferença $<10^{-10}$ m contra `scipy.integrate.quad` e $<10^{-7}$ m contra uma poligonal de $4\cdot10^5$ segmentos (`test_arc_length_vs_quad_and_polyline`).

### 3.2 Faces (comprimento exato por giro total)

Para uma curva regular com $\kappa>0$ e offset $d < \rho_{\min}$, o offset para o lado convexo tem $ds_d = (1+d\kappa)\,ds$. Logo

$$
L_{\pm d} = \int (1\pm d\kappa)\,ds = L \pm d\,\Delta\phi,\qquad \Delta\phi=\int\kappa\,ds .
$$

O giro total da tangente é $\Delta\phi = \Delta\theta + \gamma_\text{fim}-\gamma_\text{início}$. Como $r'=0$ nas duas pontas, $\gamma=\pi/2$ nas duas, e portanto

$$
\boxed{\Delta\phi = \varphi_1-\varphi_0 = 2\pi-\theta_s+\psi_\text{end}},\qquad
L_\text{face int.} = L - \tfrac t2\Delta\phi,\quad L_\text{face ext.} = L + \tfrac t2\Delta\phi .
$$

Testado contra as poligonais das faces deslocadas ($<10^{-6}$ m) e contra o giro numérico da tangente ($<10^{-9}$ rad).

**Chapa planificada.** A furação é cotada na **linha neutra** (linha média), com coordenada $s$ medida a partir do lábio: no trecho do cilindro, $s = R_c(\theta-\theta_s)$. Se o material for laminado ou dobrado com fator-K diferente de 0,5, basta trocar $R_c$ por $R + K t$.

---

## 4. Áreas

* Interior útil: $A_\text{int} = \pi R^2$.
* Corredor, que é uma coroa exata porque $\psi_r=\theta_s$: $A_\text{corr} = \tfrac12\left(r_o^2-r_i^2\right)\Lambda$.
* Pegada: área do contorno externo (face convexa da espiral, de $\psi=0$ até $\psi_\text{end}$, mais a boca, mais a face externa do cilindro de $\psi_\text{end}$ até $2\pi$), calculada pela fórmula do *shoelace* sobre a poligonal. Também se dá o retângulo envolvente.

---

## 5. Privacidade: linha de visão

Um observador fora do box só enxerga o interior por retas que entram pela boca ($\varphi = \psi_\text{end}$), percorrem a coroa $r_i\le r\le r_o$ e alcançam a abertura $\psi\in[0,\theta_s]$. Duas paredes interrompem essas retas: a face externa do cilindro ($r=r_i$) e a face interna da volta externa ($r=r_o$).

**Limiar exato para o disco $r<\rho$** ($\rho\le r_i$). A reta crítica passa pela quina externa da boca $(r_o,\psi_\text{end})$, é tangente ao círculo de raio $\rho$ e corta $r=r_i$ exatamente no lábio. Do ponto em $r_o$ até o ponto de tangência a varredura é $\arccos(\rho/r_o)$; do corte em $r_i$ até a tangência é $\arccos(\rho/r_i)$. Então

$$
\Lambda^*(\rho) = \arccos\frac{\rho}{r_o} - \arccos\frac{\rho}{r_i},\qquad \Lambda^*(r_i) = \arccos\frac{r_i}{r_o}\quad(\text{crescente em }\rho).
$$

**Critério adotado ("strong", default):** $\Lambda \ge 2\arccos(r_i/r_o) + 10^\circ$. O valor $2\arccos(r_i/r_o)$ é a maior abertura angular de **qualquer** segmento de reta contido na coroa: é a corda do círculo externo tangente ao interno. Com isso, nenhuma reta vinda de fora chega sequer ao ângulo do lábio, e quem está na abertura também fica oculto. O critério "disk", com $\Lambda\ge\arccos(r_i/r_o)$, é mais compacto e ainda bloqueia o disco interno inteiro. Exemplo 1p: 6,36 m de parede e retângulo envolvente de 2,03 × 1,99 m, contra 7,75 m e 2,03 × 2,54 m no "strong".

**Validação por traçado de raios** (`visible_rays`): segmentos aleatórios entre um observador num círculo de 6 m e alvos uniformes em $r<0{,}97R$, testados contra o polígono da parede com espessura. Resultados:

* projeto default: 0 visíveis em $2\cdot10^4$ raios (1p e 2p);
* $\Lambda = 1{,}05\,\Lambda^*(0{,}97R)$: 0 visíveis;
* $\Lambda = 0{,}8\,\Lambda^*$: aparecem raios visíveis.

O Monte Carlo **não prova** que o limiar é justo (um limiar estreito escapa a $2\cdot10^4$ raios; revisão M6). A justeza é verificada de forma **determinística** em `test_line_of_sight_threshold_exact`: a reta crítica (pela quina externa da boca, tangente ao círculo $\rho$) é construída explicitamente e testada contra o polígono da parede, ficando **livre** com $0{,}99\,\Lambda^*$ e **bloqueada** com $1{,}01\,\Lambda^*$.

A altura também conta: a parede tem $2{,}20 \ge$ altura dos olhos P95 (1,756 m, FAA) $+ 0{,}30$ m de margem e $\ge$ estatura $+ 0{,}30$ m.

---

## 6. Dimensionamento ergonômico

### 6.1 Dados

| medida | valor usado | fonte / nota |
|---|---|---|
| estatura | 1,90 m | pedida (P95 masc. FAA = 1,876 m) |
| largura bideltoide | 0,55 m | FAA 2008 P95 masc. = 58,4 cm **vestido**; o usuário indicou ~50 cm; 0,55 fica entre os dois |
| envergadura dos cotovelos (lavando a cabeça) | 0,95 m | pedida |
| profundidade do peito | 0,30 m | FAA P95 = 33,5 cm vestido |
| altura dos olhos / acrômio / quadril / joelho | 0,936 / 0,818 / 0,530 / 0,285·H | proporções de Drillis & Contini (1966): 1,778 / 1,554 / 1,007 / 0,541 m |
| folga livre $c$ | 0,05 m | |
| saliência dos bicos $p$ | 0,03 m | 0,02 do bico + tolerância |

Fonte FAA: Bradtmiller et al., *Anthropometric Survey of FAA Technical Operations Personnel* (2008), Apêndice B (https://hf.tc.faa.gov/hfds/download-hfds/hfds_pdfs/App_B_Tech_Ops_Anthropometrics.pdf). É uma amostra de trabalhadores medidos vestidos, então os valores são conservadores para o corpo nu.

### 6.2 Raio interno

Definimos o disco de cotovelos $a_e = 0{,}95/2 + c = 0{,}525$ m e o disco de ombros $a_s = 0{,}55/2 + c = 0{,}325$ m.

* **1 pessoa:** girar com os cotovelos abertos exige $R \ge a_e + p = 0{,}555$, arredondado para **$R = 0{,}60$ m** (Ø 1,20 m).
* **2 pessoas, "tranquilamente":** as estações ficam em $\pm s$ no diâmetro perpendicular à entrada. A qualquer momento, uma pessoa pode abrir os cotovelos enquanto a outra gira com os braços junto ao corpo. Isso dá $2s \ge a_e + a_s$, ou seja $s = 0{,}425$, e $R \ge s + a_e + p = 0{,}98$, arredondado para **$R = 1{,}00$ m** (Ø 2,00 m).
* **2 pessoas, modo "estrito"** (`mode="estrito"`: as duas com cotovelos abertos ao mesmo tempo): $s=a_e$ e $R\ge 2a_e+p = 1{,}08$, arredondado para 1,10 m.

### 6.3 Alturas, corredor e vão

* Parede: $h = \lceil\max(H_s+0{,}30,\ z_\text{olho}+0{,}30)\rceil_{0,05} = 2{,}20$ m, com $H_s$ = estatura (1,90 m; não confundir com $H = w + t$ da §1, revisão M7).
* Plano dos bicos do teto: $z_c = 2{,}15$ m, 0,25 m acima da cabeça.
* Corredor: $w = \max(0{,}60,\ b_\text{ombro} + 2c) = 0{,}65$ m.
* Vão da porta (variante B): 0,65 m.

### 6.4 Parâmetros livres e limites

| parâmetro | limite / regra | verificado em |
|---|---|---|
| `R` | $\ge R_\min(n,\text{modo})$; prático até ~1,5 m | `test_ergonomic_constraints` |
| `t` | 0,008 (vidro) a 0,15 (alvenaria); exige $t/2<\rho_\min$ | `validate()` |
| `corridor_width` | $\ge 0{,}60$; recomendado 0,65–0,90 | `validate()` |
| `door_width` | $\ge 0{,}60$ | |
| `blend_order` | 5 (G2) ou 7 (G3; aumenta $\psi_{r,\min}$) | |
| `blend_space` | `"u"` (default) ou `"r"` | |
| `theta_s` | $\ge \max(\theta_\text{porta},\ \psi_{r,\min})$ | `validate()` (convexidade) |
| `psi_end` | $\ge \theta_s + \Lambda_\text{crit}$ e $< 2\pi - 0{,}05$ (sem autointerseção) | `validate()` |
| `sight_criterion` / `sight_margin` | `"strong"` / `"disk"`; margem de 10° | |
| `min_bend_radius` | raio mínimo de curvatura que o material aceita | `validate()` |
| `wall_height`, `ceiling_z` | $\ge z_\text{olho}+0{,}25$; $z_c - H\ge0{,}20$ | |
| `Anthropometry(...)` | qualquer usuário; tudo se re-deriva | |

---

## 7. Variante B: cilindro completo com porta curva de correr

* Vão: $\theta_d = 2\arcsin(w_\text{porta}/2R)$, de modo que a corda na face interna seja $w_\text{porta}$. A parede fixa vai de $\theta_d$ a $2\pi$ e tem $L = R_c(2\pi-\theta_d)$.
* Trilho externo concêntrico de raio $R_t = R + t + g + t_v/2$, com folga $g = 10$ mm e vidro de $t_v = 10$ mm.
* Folha: arco $\theta_d + 2o/R_t$, com transpasse $o = 0{,}05$ m de cada lado. Aberta, a folha estaciona sobre a parede fixa, o que exige $\theta_\text{folha} < 2\pi - \theta_d$ (verificado).
* Não há bicos na folha.

---

## 8. Layout dos bicos

### 8.1 Modelo de bico e de fluxo

Cada bico é um cone de **ângulo total** $\alpha$ (meia-abertura $a=\alpha/2$) com vazão $q$ distribuída uniformemente no ângulo sólido $\Omega = 2\pi(1-\cos a)$. Num ponto $P$ da pele com normal $n$, distância $d$ e direção unitária $v = (P-X)/d$, o fluxo areal é

$$
f = \frac{q}{\Omega\,d^2}\,\max(0,\,-v\cdot n)\quad\text{se } v\cdot u\ge\cos a,\qquad [f] = \mathrm{L/(min\,m^2) = mm/min}.
$$

A conservação foi testada: num plano perpendicular, $\int f\,dA = q$ com erro abaixo de 1% (`test_flux_conservation_single_nozzle`).

### 8.2 Modelo do corpo

O corpo é uma coluna elíptica de semi-eixos $a(z)$ (lateral) e $b(z)$ (sagital), lineares por partes, montada com as proporções de Drillis–Contini e com os ombros e o peito tirados da antropometria. Os braços não entram no modelo. A superfície é $X(t,z) = (a\cos t,\,b\sin t,\,z)$, com elemento de área

$$
N = X_t\times X_z = \big(b\cos t,\; a\sin t,\; -(a b'\sin^2t + a'b\cos^2t)\big),\qquad dA = |N|\,dt\,dz,
$$

o que inclui o topo inclinado dos ombros. A amostragem é estratificada em $(t,z)$ com jitter: 48×72 pontos por orientação, 8 orientações (yaw) em $[0,2\pi)$, totalizando $\approx 2{,}8\cdot10^4$ pontos por corpo. A área amostrada é $\approx1{,}60$ m².

A oclusão é testada em todos os corpos, inclusive o próprio (sombra do ombro sobre o torso, ou de uma pessoa sobre a outra), amostrando 14 pontos em cada segmento bico→pele.

### 8.3 Espaçamento angular: derivação

Considere um bico a uma distância $D$ do eixo do corpo, mirando o eixo, e o corpo localmente como um cilindro de raio $r_b$. Pela lei dos senos no triângulo (eixo $C$, bico $N$, ponto $P$), a geratriz do cone atinge o corpo no ângulo central

$$
\beta_c = \min\!\Big(\arcsin\frac{D\sin a}{r_b} - a,\ \arccos\frac{r_b}{D}\Big),
$$

e o segundo termo é o limite de tangência. Exigindo multiplicidade de sobreposição $m_\theta$, o passo de arco na parede é $\Delta s \le \min_\theta D(\theta)\,2\beta_c/m_\theta$. O mínimo é tomado sobre o arco útil e sobre a estação mais próxima, o que cobre o caso de 2 pessoas. Os $N$ bicos de cada anel são distribuídos uniformemente no **arco útil** da parede: tudo menos o vão, a porta e 6 cm das pontas.

### 8.4 Espaçamento vertical

A pegada vertical na pele tem meia-altura $\approx (D-r_b)\tan a$. O passo vertical é então $\Delta z \le 2(D-r_b)\tan a/m_z$. Anéis consecutivos são intercalados em meio passo angular.

### 8.5 Zonas (acionamento independente)

| zona | bicos | mira | cone | $q$ (default) |
|---|---|---|---|---|
| **pernas** | anéis em $[0{,}10,\ z_\text{quadril}]$ | horizontal, eixo da estação | 60° | 1,0 L/min |
| **torso** | anéis em $[z_\text{quadril},\ 0{,}80H]$ | horizontal | 60° | 1,0 |
| **ombros** | 1 anel a $z_\text{acrômio}+0{,}20$ | para baixo, no eixo a $z_\text{acrômio}-0{,}05$ | 60° | 1,0 |
| **diagonais** | 1 anel a $h - 0{,}15$, intercalado com o de ombros | eixo a $0{,}62H$ (peito/costas); $u_z\approx-0{,}8$ | 45° | 1,0 |
| **teto** | disco de chuva hexagonal (Ø 0,20, passo 0,08) + anel de raio 0,30 por estação | chuva vertical; anel mirando o topo do ombro | 30° / 40° | 0,5 / 0,8 |

$\alpha$, $q$, $m_\theta$, $m_z$, as alturas e os raios ficam em `NozzleSpec` e são todos parâmetros. No caso de 2 pessoas, cada bico de parede mira a estação mais próxima. A coluna `station` da tabela permite controlar cada zona por pessoa (por exemplo `pernas@P1`).

### 8.6 Resultados de cobertura (8 orientações, oclusão ligada)

"CU" é o coeficiente de uniformidade de Christiansen ponderado por área, $\mathrm{CU} = 1-\sum w|f-\bar f|/\sum w f$, contando os zeros. "Corpo" é $z\le0{,}85H$; a cabeça e o pescoço ficam com a zona teto. "Girando" é o fluxo médio ponto a ponto sobre as orientações, como acontece com o usuário girando no banho.

| config | bicos (teto/ombros/torso/pernas/diag.) | total | área molhada | CU instantâneo (corpo) | CU girando (nominal) | CU girando (balanceado) |
|---|---|---|---|---|---|---|
| espiral 1p | 12 (7+5) / 4 / 7 / 11 / 3 | 37 | 99,4% | 0,53 | 0,63 | **0,85** |
| espiral 2p | 24 / 6 / 11 / 17 / 5 | 63 | 99,8% | 0,37 | 0,60 | **0,86** |
| cilindro 1p | 12 / 4 / 7 / 11 / 3 | 37 | 99,5% | 0,61 | 0,63 | **0,85** |
| cilindro 2p | 24 / 7 / 13 / 20 / 6 | 70 | 100% | 0,46 | 0,63 | **0,86** |

Cobertura da faixa-alvo de cada zona isolada (1p espiral): pernas 99,8%, torso 97,4%, ombros 99,6%, diagonais 81%, teto 79%. Os 21% que faltam no teto são a face inferior do queixo e do pescoço, de normal voltada para baixo e geometricamente inalcançável de cima.

**Balanceamento das vazões por zona.** Os multiplicadores $\lambda_z\ge0$ resolvem o problema NNLS

$$
\min_{\lambda\ge0}\sum_i m_i w_i\Big(\sum_z\lambda_z f_{iz}-\bar f\Big)^2,
$$

renormalizado para a mesma vazão total. Resultado típico: $\lambda \approx$ (teto 0,1–0,25; ombros 1,2–2,1; torso 0,85–1,1; pernas 1,6; diagonais 0–0,6). A leitura é que as diagonais **não** melhoram a uniformidade: elas funcionam como zona de sensação/massagem. A chuva do teto deve ser baixa quando roda junto com as outras zonas.

**Qual CU vale para o projeto entregue (revisão I5).** A hidráulica (`scenarios.py`) entrega as vazões **nominais** de cada bico (os reguladores dos ramais de microjatos e os furos das zonas são dimensionados para elas), portanto o CU que se obtém é o da coluna **"girando (nominal)": 0,60–0,63**. Os 0,85–0,86 da coluna "balanceado" são **condicionais**: só valeriam se as vazões alvo de cada zona fossem multiplicadas pelos $\lambda_z$ acima (por exemplo, teto a 10–25 % do nominal e pernas a 160 %), o que exigiria outros furos, outros reguladores e outra seleção de bomba e aquecedor. Essa transferência **não foi feita** (pendência de geometria/hidráulica).

### 8.7 Vazão total e zonas sequenciais

Com os $q$ default, a vazão com tudo ligado é 32,5 L/min (1p) e 54–61 L/min (2p). As zonas são agrupadas por *first-fit decreasing* (`zone_groups`) dentro da vazão do aquecedor:

* **1p, Q = 15 L/min:** 3 passos (pernas+ombros 15,0; teto+torso 14,5; diagonais 3,0). **Q = 33:** tudo junto.
* **2p, Q = 15 com zonas por pessoa:** 4 passos de no máximo 15 L/min. **Q = 33:** 2 passos. Sem separar por pessoa, a zona "pernas" (17–20 L/min) passa de 15 e teria de ser dividida.

**Estes passos sequenciais NÃO são modos de uso do projeto entregue (revisões C4/N1).** O menor modo de uso é o micro (pernas + torso, ramais regulados); passos isolados de zona (3–7,5 L/min) não fazem parte do projeto hidráulico verificado (`memoria_hidraulica_termica.md` §4.2 e §5). A função `zone_groups` fica como estudo de geometria.

O número de bicos e a vazão por bico continuam sendo parâmetros. A hidráulica deve devolver o $q$ real de cada bico em função da pressão, e o layout se recalcula.

---

## 9. Dimensões finais

| | espiral 1p | espiral 2p | cilindro+porta 1p | cilindro+porta 2p |
|---|---|---|---|---|
| $R$ (face int.) / Ø | 0,60 / 1,20 | 1,00 / 2,00 | 0,60 / 1,20 | 1,00 / 2,00 |
| $t$, $h$ | 0,06, 2,20 | 0,06, 2,20 | 0,06, 2,20 | 0,06, 2,20 |
| lábio $\theta_s$ ($\psi_{r,\min}$) / vão $\theta_d$ | 112,4° (102,2°) | 98,2° (89,3°) | 65,6° | 37,9° |
| corda de entrada para o interior | 0,997 | 1,511 | 0,65 | 0,65 |
| corredor $w$, $\Lambda$ (crit. $2\arccos$: 119,5° / 103,4°) | 0,65, 129,5° | 0,65, 113,4° | — | — |
| varredura total | 489,5° | 473,4° | 294,4° | 322,1° |
| $L$ linha média (cil. / trans. / externa) | 7,753 (2,722 / 2,002 / 3,029) | 10,602 (4,707 / 2,452 / 3,443) | 3,237 | 5,790 |
| $L$ face int. / ext. | 7,496 / 8,009 | 10,355 / 10,850 | 3,083 / 3,391 | 5,621 / 5,958 |
| folha da porta | — | — | 0,873 (74,1°, $R_t$ 0,675) | 0,812 (43,3°, $R_t$ 1,075) |
| $\rho_\min$ (raio mínimo de curvatura) | 0,573 | 0,805 | 0,63 | 1,03 |
| área interna / corredor | 1,13 / 1,45 m² | 3,14 / 1,78 m² | 1,13 m² | 3,14 m² |
| pegada (área / retângulo) | 3,54 m², 2,03×2,54 | 6,24 m², 2,83×2,83 | 1,45 m², Ø 1,36 | 3,66 m², Ø 2,16 |

---

## 10. Uso

```python
import geometry as g
p, wall, noz = g.build("espiral_1p", R=0.65, t=0.012, corridor_width=0.70)   # qualquer override
wall.summary(); wall.face_lengths(); wall.areas()
cov = g.coverage(p, noz, wall=wall)
cov.covered_fraction(), cov.christiansen_rot(mask=g.body_mask(cov, g.Anthropometry()))
g.zone_groups({z: q for z, (n, q) in g.zone_summary(noz).items()}, Q_max=20)
```

Para regenerar os desenhos: `python model/make_drawings.py [config ...]`. As saídas vão para `drawings/` (planta, planificada, corte e cobertura, em SVG) e `drawings/data/` (CSV dos bicos e `resumo.json`).

---

## 11. Limitações e pendências

1. **Braços não modelados.** Com os braços erguidos (lavando a cabeça), as axilas e a face interna dos braços mudam a cobertura. Próximo passo: um corpo articulado (cápsulas) com 2–3 posturas.
2. **Física do jato idealizada.** Cone uniforme em ângulo sólido, sem queda balística (que importa nos jatos horizontais a mais de 0,5 m), sem respingos e sem escoamento de filme na pele. Na prática a água escorre para baixo, o que ajuda as pernas, e o resultado é conservador para elas.
3. **Bicos reais.** Os valores de $\alpha$ e $q$ por bico são hipóteses. Os produtos pesquisados (`research/02_referencias.md`) têm 5–11 L/min por jato de corpo, bem acima de 1 L/min. Ou se usam micro-bicos/clusters, ou o número de bicos cai e o espaçamento tem de ser recalculado com o $\alpha$ do catálogo. Depende da hidráulica.
4. **2 pessoas.** A face voltada para a outra pessoa recebe menos água (oclusão e $1/d^2$). O CU girando balanceado chega a 0,86, mas o instantâneo fica em 0,37–0,46. A compensação $q\propto d^2$ foi testada e dá ganho marginal (+0,03–0,04).
5. **Transição ótima.** O blend em $u$ usa 102° contra a cota de 62°. Uma transição de varredura mínima com $\kappa\le\kappa_\max$ é um problema de controle ótimo (bang-bang em $u''$) que não foi feito.
6. **Ventilação e vapor.** Com teto e parede de 2,20 m, o box fica quase fechado: é preciso definir uma folga ou uma grelha de exaustão. Isso fica com a térmica.
7. **Piso e drenagem.** Caimento, ralo linear no corredor e soleira não fazem parte deste módulo.
8. **Tolerâncias de fabricação.** As cotas são nominais. O fator-K de dobra depende do material (§3.2) e é preciso conferir o raio mínimo de curvatura do vidro ou acrílico curvado com o fornecedor.
