# Visualizacao 3D, CAD e maquete

Tudo sai de `model/viz3d.py`, que le `geometry.build()` e `config.toml` (`[instalacao].raio_m` sobrescreve o raio R).
Mude os parametros, rode `make 3d` e os modelos se regeneram.

## Regenerar

```
make 3d                       # as 4 configuracoes + pagina indice (tambem roda em `make all`)
python3 model/viz3d.py --only espiral_1p --no-step --no-png --out /tmp/3d   # so uma, sem STEP/PNG
python3 -m pytest tests/test_viz3d.py -q
pip install -e '.[viz]'       # opcional: cadquery (STEP) e trimesh (confere STL nos testes)
```

Sem `cadquery` o script gera tudo, menos o `modelo.step`, e avisa. Use os STL no FreeCAD nesse caso.
Somente numpy e matplotlib sao obrigatorios.

## Onde fica cada coisa (`drawings/3d/`)

| Arquivo | Conteudo |
|---|---|
| `index.html` | indice com miniatura, link 3D e arquivos das 4 configuracoes |
| `<config>/index.html` | modelo interativo (three.js) |
| `<config>/parede.stl`, `porta.stl` (so cilindro), `arcos.stl`, `estrutura.stl`, `bicos.stl`, `manequim.stl` | escala 1:1, **em mm**, malhas fechadas |
| `<config>/modelo.step` | assembly CadQuery (mm), uma peca por arco/bico/parede, com nomes e cores |
| `<config>/maquete_1a20_*.stl` | maquete 1:20 em mm (base, parede, porta, arcos, bicos, manequim e `_completa`) |
| `<config>/render.png` | vista isometrica com jatos (entra no PDF tecnico) |
| `<config>/info.json` | n de bicos, espessuras da maquete, malha fechada por arquivo |

`estrutura.stl` = tubos verticais + dosador + piso com ralo.

## Abrir o modelo interativo

Abra `drawings/3d/index.html` (duplo clique) e escolha a configuracao. Ele carrega o three.js de `cdn.jsdelivr.net`,
entao precisa de internet. No Mac use Safari, Chrome ou Firefox, sem instalar nada.

* Arrastar: orbita. Roda ou pinça: zoom. Botao direito ou Shift: desloca.
* Painel: liga/desliga parede, porta, tubos, bicos, eixos e cones dos jatos, manequim, dosador, piso. Ha controle de opacidade
  da parede e um corte vertical (x > 0) para ver por dentro. Clicar numa zona da legenda oculta os bicos dela.
* "Cor por vazao": aparece se existir `model/results*.json` com a configuracao (`results_configs.json`, chaves `<config>/micro`
  e `<config>/hibrido`). Micro (pernas e torso): vazao do regulador do arco dividida pelos bicos do arco.
  Hibrido: as outras zonas sao **estimadas** (q nominal reescalado para fechar Q_all - Q_micro); o JSON nao traz vazao por bico.
  Sem o arquivo, a opcao some e nada quebra.
* Passe o mouse num bico para ver id, zona, angulo do cone e vazao.

## FreeCAD no Mac M1

```
brew install --cask freecad
```

Ou baixe o `.dmg` "Apple Silicon (arm64)" em https://www.freecad.org/downloads.php e arraste para Aplicativos.
Na primeira abertura, use clique direito, Abrir (o app nao e assinado pela Apple).

* STEP: `Arquivo > Abrir > modelo.step`. As pecas aparecem na arvore com nomes (`arco_pernas_0_z251`, `bico_012_torso`...).
* STL: `Arquivo > Importar` (cria malha). Para virar solido: workbench Part, `Part > Criar forma a partir de malha`, depois
  `Converter em solido`. As malhas sao fechadas, entao a conversao funciona.
* As unidades do STEP e dos STL 1:1 sao mm.

## Maquete 1:20

Para impressora 3D. Use `maquete_1a20_*.stl` (mm, ja na escala; no fatiador, importe sem reescalar) ou `maquete_1a20_completa.stl`
(base + parede + porta + arcos + pinos de bico; sem manequim, que e uma peca separada para conferir a escala).

* Parede de 60 mm vira 3,0 mm. A espessura minima e 1,2 mm (`MIN_WALL_MM`); se uma parede escalar ficar mais fina, o script engrossa
  a parede para fora (face interna preservada) e registra em `info.json`.
* Os tubos de 12 e 18 mm viram hastes de 1,6 mm (minimo imprimivel) e ficam **na face externa**, porque a parede da maquete e macica.
  No modelo real eles correm no miolo da parede (HTML e STEP).
* Bicos: pinos de 1,2 mm decorativos. O braco e o anel do teto ficam no ar, a cerca de 108 mm de altura: imprima com suporte ou corte fora
  (`maquete_1a20_arcos.stl` mistura arcos e teto).
* Base de 3 mm com furo do ralo.

## Premissas e limites

* **Esquematicos, fora da geometria**: tubos verticais (junto ao labio da porta, no inicio de cada arco), bracos e aneis do
  teto, posicao do dosador (keg + bloco, ao lado do tubo vertical, na altura media do torso, fora da parede e fora do trilho da porta)
  e o ralo (no centro do box, raio 6 cm). Os diametros vem dos tubos do projeto (SS12 nos arcos, SS18 nas subidas).
  O dosador real pode ser operado por dentro; aqui so a posicao do ramal e indicada. A alavanca nao e modelada.
* O manequim e a coluna eliptica de `BodyModel` (sem bracos), virado para o vao da porta.
* O piso e um retangulo que cobre a pegada mais 20 cm.
* O STEP usa splines (espiral) ou arcos exatos (cilindro). A espiral e amostrada em 160 pontos por face: erro abaixo de 0,1 mm.
