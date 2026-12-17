# Cereal Nutritional Clustering

Cluster analysis of 74 breakfast cereals by nutritional content, and a test of whether sugary cereals are placed at a child's eye level in supermarkets.

![Poster](Poster.png)

## Motivation

I'd heard that supermarkets put sugary cereals on the middle shelf, at a child's eye level. I wanted to see whether cereals split into nutritional groups, and whether the sugary group really is over-represented on that shelf.

## Data

`cereal.csv` has 77 cereals with per-serving nutrition, manufacturer, shelf height (1 = bottom, 2 = middle, 3 = top) and a rating.

- Some columns use -1 for missing values. I converted these to NA and dropped incomplete rows, leaving 74 cereals.
- I used eight nutrients: calories, protein, fat, sodium, fibre, carbohydrates, sugars and potassium. Vitamins are left out since they're recorded as discrete bands rather than continuous values.
- Each nutrient is divided by serving weight to get values per ounce, since serving sizes are chosen by the manufacturer. The values are then standardised with `scale()`.
- Shelf height is left out of the clustering because it's tested afterwards, and including it would make the test circular. Rating is left out because it's computed from the nutrients already used.

## Choosing k

The dimension-corrected Hopkins statistic (Wright, 2022), averaged over 50 runs, was 0.998. So the data isn't random noise. That only tells you there's some structure, though, not that the clusters are well separated.

The elbow plot has no clear elbow. The average silhouette width peaks at only about 0.3 (k = 7) and is fairly flat from k = 5 to 10. The gap statistic doesn't settle it either.

![Elbow plot](figures/elbow.png)
![Silhouette plot](figures/silhouette.png)

This fits what you'd expect: cereal nutrition is more of a continuum, from bran to sugary, than a set of separate groups. So I chose k by interpretability. After comparing dendrograms (Ward linkage) and cluster means for k = 5, 6 and 7, I went with k = 5. Larger k mostly split a group into two near-identical ones.

![Dendrogram](figures/dendrogram.png)

## Clusters

Per-ounce cluster means from k-means with k = 5:

| Cluster | n | Calories | Protein (g) | Fat (g) | Sodium (mg) | Fibre (g) | Carbs (g) | Sugars (g) | Potassium (mg) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Plain rice / corn flakes | 12 | 106.7 | 2.0 | 0.3 | 225.8 | 0.4 | 21.1 | 3.0 | 42.1 |
| Granola / muesli | 5 | 130.0 | 3.4 | 3.4 | 95.0 | 3.0 | 12.6 | 8.2 | 147.0 |
| High-fibre brans | 3 | 63.3 | 4.0 | 0.7 | 176.7 | 11.0 | 6.7 | 3.7 | 310.0 |
| Sugar bombs | 23 | 110.5 | 1.6 | 1.0 | 164.2 | 0.7 | 12.3 | 11.2 | 52.1 |
| Mainstream | 31 | 98.0 | 3.0 | 0.8 | 130.2 | 2.8 | 14.8 | 4.9 | 114.9 |

Some examples:
- Sugar bombs include Froot Loops, Cocoa Puffs, Lucky Charms and Trix.
- The bran cluster is 100% Bran and the two All-Brans.
- Plain rice / corn flakes include Corn Flakes, Rice Krispies and Kix.
- Mainstream includes Cheerios, Shredded Wheat and Raisin Bran.

![Parallel coordinates plot](figures/parallel-plot.png)
![PCA plot](figures/pca.png)

I also ran hierarchical clustering (Ward.D2) and k-medoids (PAM) with k = 5 and compared them using the Adjusted Rand Index:

| Pair | ARI |
|---|---:|
| k-means vs hierarchical | 0.38 |
| k-means vs PAM | 0.40 |
| PAM vs hierarchical | 0.56 |

All three agree on the extremes (sugar bombs and brans) but sort the cereals in between differently, which again points to a continuum.

## Shelf test

Let p be the probability that a sugar-bomb cereal is on shelf 2. I tested H0: p = 1/3 against H1: p > 1/3 with a one-sided exact binomial test. 14 of the 23 sugar bombs are on shelf 2 (61%), giving p = 0.0062. That rejects H0 at the 1% level.

## Limitations

- The cluster structure is weak (silhouette around 0.3), and the middle clusters overlap.
- The sample is small: 74 cereals, with two clusters of 5 or fewer.
- k was chosen for interpretability, not by a statistical criterion.
- The shelf result is a correlation. It doesn't show why the cereals are placed there.

## Running it

The full analysis is in `Cereal-Clustering.Rmd`. Install the packages, then knit with `cereal.csv` in the same folder:

```r
install.packages(c("factoextra", "cluster", "patchwork", "hopkins", "aricode", "ggplot2"))
rmarkdown::render("Cereal-Clustering.Rmd")
```

## References

1. Wright, M. N. (2022). Will the Real Hopkins Statistic Please Stand Up? The R Journal.
2. Holbert, C. F. Clustering on Principal Component Analysis. https://www.cfholbert.com/blog/cluster-pca/
