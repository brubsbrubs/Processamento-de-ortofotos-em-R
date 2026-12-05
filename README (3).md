# Vegetação e arborização urbana com R: ortofoto RGB + LiDAR

Este repositório segmenta **árvores**, **vegetação rasteira** e **não vegetação** em ortofotos RGB, usando a altura e as classes de nuvens LiDAR (LAS). Também delimita o **dossel arbóreo** e as **copas individuais**.

É um exercício da disciplina de R aplicado à ciência de dados geoespaciais.

![Dossel arbóreo sobre a ortofoto](figuras/07_dossel.png)

## Resultado na área de estudo

O teste foi feito numa janela de 400 × 400 m (16 ha) em São Paulo, ao lado de uma linha de trem, numa área de ocupação densa.

| Indicador | Valor |
| --- | --- |
| Resolução da ortofoto | 38,3 cm |
| Pontos LiDAR na janela | 2,85 milhões (≈ 17,8 pts/m²) |
| Limiar ExG (Otsu) | 0,0721 |
| Vegetação por pixel | 28,1% |
| Dossel arbóreo | 37,0% |
| Copas individuais | 2.439 (diâmetro mediano de 4,8 m) |

## Método

```
ortofotos (.tif) ──► mosaico VRT ──► janela ──► índices ExG/VARI/GLI ──► máscara (Otsu)
                                                     │
                                                     ├──► textura (DP local do brilho)
                                                     └──► segmentação (k-means + regiões)
nuvens LiDAR (.las) ──► MDT, CHM, z_sd, retornos, classes ──► atributos por segmento
                                                     │
                                  classificação ◄────┘
                                       │
                            dossel ──► copas (máximos locais + Voronoi)
```

1. **Índice de vegetação:** ExG = 2g − r − b, calculado sobre coordenadas cromáticas.
2. **Limiar de Otsu:** maximiza a variância entre as classes, w0·w1·(μ0 − μ1)². O script usa o menor entre o limiar da janela e o do mosaico, porque os dois erros típicos empurram o limiar para cima.
3. **Altura:** CHM = MDS − MDT, gerado a partir do LAS com o `lidR`. Os pontos duplicados das faixas de sobreposição são removidos.
4. **Regra de árvore:** o segmento tem altura ≥ 1 m, não é edificação no LAS e tem **verde ou classe LAS de vegetação**. A estrutura sozinha (rugosidade ou retornos múltiplos) só vale quando o LAS não tem classes.
5. **Copas:** topos são máximos locais do CHM, com janela r = 0,6 + 0,06·h, e as copas saem de polígonos de Voronoi recortados pelo dossel. O diâmetro é D = 2√(A/π).

## Estrutura

```
.
├── vegetacao_arborizacao.R   # fluxo completo
├── relatorio_execucao.Rmd    # relatório de resultados (opcional)
├── figuras/                  # figuras de exemplo
└── README.md
```

## Requisitos

- R 4.3 ou mais recente (testado no 4.5.1, Windows)
- Pacotes:

```r
install.packages(c("terra", "sf", "lidR", "mapview", "stars", "rmarkdown"))
```

## Como usar

1. Coloque as ortofotos (`.tif`) e as nuvens LiDAR (`.las`/`.laz`) numa pasta `input/`.
2. No início de `vegetacao_arborizacao.R`, ajuste:
   - `PASTA_INPUT`: a pasta com os dados;
   - `JANELA_CENTRO` e `JANELA_M`: o centro (EPSG:31983) e o lado da janela de estudo;
   - `VER`: use `FALSE` para rodar sem os mapas interativos.
3. Rode o script inteiro. Leva cerca de 3 minutos para 16 ha.
4. Opcional, para o relatório HTML:

```r
rmarkdown::render("relatorio_execucao.Rmd",
                  params = list(pasta_resultados = "output/vegetacao_arborizacao"))
```

## Saídas (`output/vegetacao_arborizacao/`)

| Arquivo | Conteúdo |
| --- | --- |
| `classes.tif` | Árvore, vegetação rasteira e não vegetação |
| `dossel.tif` | Máscara do dossel arbóreo |
| `arvores.gpkg` | Copas (polígonos) e topos (pontos) |
| `segmentos.gpkg` | Segmentos com atributos espectrais e LiDAR |
| `area_classes.csv` | Área por classe |
| `copas.csv` | Área, diâmetro e altura de cada copa |
| `diagnostico_altura.csv` | Omissão e comissão em relação à altura |
| `execucao.csv` | Parâmetros da execução |
| `figuras/` | Figuras de cada etapa (PNG) |

## Dados

Os dados não estão no repositório, por causa do tamanho:

- Ortofotos RGB de 8 bits, folhas SF-23-Y-C-VI (25 e 45 cm), em SIRGAS 2000 / UTM 23S (EPSG:31983).
- Nuvens LiDAR (LAS) com classes de solo (2), vegetação (3 a 5) e edificação (6).

## Limitações

- O dossel não foi validado com referência independente; a coerência foi verificada só por inspeção visual.
- O teste cobriu uma única janela de 16 ha. Áreas sem LiDAR dependem só do RGB e perdem as copas sombreadas.
- A contagem de copas por Voronoi é menos confiável que a área de dossel. Com o pacote `ForestTools` (watershed), a separação de copas vizinhas tende a melhorar.
