# Reproducing data in "Hypergraph-based analysis of weighted gene co-expression hypernetwork" with a random number generator

**Summary**

- All 192 points of the scatter plot in Figure 10 (page 12), both coordinates, 384 values in all, equal the output of NumPy's legacy generator seeded with 42: x = `np.random.uniform(-0.06, 0.2, 192)` and y = `0.5 + 0.8 * x + 0.07 * np.random.randn(192)`, in the order the markers are drawn.
- The paper presents the figure as "Comparison of hyperedge weights based on correlation and mutual information in the 5xFAD dataset" and each point as a hyperedge's average pairwise correlation and mutual information. It does not say the points were simulated or randomly generated.
- The Spearman coefficient in the plot title and text (0.69) is the coefficient of all 192 generated points (0.6876), and 192 is the number of samples the paper gives for the 5xFAD dataset (Table 1).
- The "published" values are the positions of the markers in the article PDF, so the match is to the PDF's coordinate resolution (0.001 pt). The largest difference is 0.0013 pt.

## Paper

Libing Bai, Zongjin Li, Chunyang Tang, Changxin Song, Feng Hu. "Hypergraph-based analysis of weighted gene co-expression hypernetwork". *Frontiers in Genetics* 2025, 16, 1560841. DOI: [10.3389/fgene.2025.1560841](https://doi.org/10.3389/fgene.2025.1560841). Europe PMC: [PMC12006133](https://europepmc.org/article/PMC/PMC12006133).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset: Figure 10

The paper proposes a weighted gene co-expression hypernetwork analysis (WGCHNA) in which "genes are modeled as nodes and samples as hyperedges". Table 1 ("Details of experimental datasets") lists 55448 genes and 192 samples for the 5xFAD mouse data (Methods, 2.1 Datasets). Section 3.7 says "we construct hyperedges based on samples, one hyperedge for each sample", and then:

> "Taking the 5xFAD dataset as an example, we calculate the hyperedge weights using the correlation-based and mutual information-based methods respectively, and compare them in the Figure 10"

Figure 10 is a scatter plot titled *Comparison of Hyperedge Weights* (the title also gives Spearman 0.69, p=0.000), with the axes "Correlation-Based Hyperedge Weight" (x) and "Mutual Information-Based Hyperedge Weight" (y). Caption: "Comparison of hyperedge weights based on correlation and mutual information in the 5xFAD dataset." The text under it (Results, 3.7):

> "The Figure 10 above shows the relationship between the “hyperedge weight based on correlation” (horizontal axis) and the “hyperedge weight based on mutual information” (vertical axis) of 192 hyperedges. Each scatter point represents a hyperedge composed of several genes, and its horizontal axis value is the average correlation of all gene pairs in the hyperedge, and the vertical axis value is the average mutual information of all gene pairs in the hyperedge."

Data availability: "The data presented in this study are openly available in" MODEL-AD and NCBI, and "The Python code associated with this research has been released in" Zenodo. The article contains no sentence about simulated, synthetic or randomly generated values (the XML has no occurrence of "simulat", "synthetic", "seed" or "hypothetical", and its one use of "random" concerns random fluctuations of modules).

The figure is a vector graphic. `extract_markers.py` reads the centre of each of the 192 markers (page points, drawing order) and the tick marks of both axes from the PDF; the axis values in the csv come from a straight line through the tick marks.

## Finding

```python
import numpy as np

np.random.seed(42)
n = 192                                          # one hyperedge per sample
x = np.random.uniform(-0.06, 0.2, n)             # Correlation-Based Hyperedge Weight
y = 0.5 + 0.8 * x + 0.07 * np.random.randn(n)    # Mutual Information-Based Hyperedge Weight

print(x[:3])
print(y[:3])
```

- **Ranges and distributions.** x is uniform on [-0.06, 0.2). y is the straight line 0.5 + 0.8 x plus Gaussian noise with standard deviation 0.07. The constants are not fitted to round numbers: a least-squares fit of the plotted values on the draws gives 0.5000, 0.8000 and 0.0700 (`checks.py`, 3).
- **Stream positions.** x uses the first 192 draws of the stream after `np.random.seed(42)`. The 192 normal draws follow directly. Marker *i* of the PDF is draw *i* for all 192 markers.
- **Derived values.** y is computed from the unrounded x.
- **What the paper says.** The values are presented as measured hyperedge weights of the 5xFAD data; the paper does not say they were simulated.
- **Replay.** `python replay.py` regenerates the points, converts them to page positions with the same tick-mark calibration, writes `compare.csv` and prints, as its last line:

```
384 of 384 coordinates reproduced (192 of 192 markers in both coordinates)
```

A coordinate counts as reproduced when it is within 0.002 pt of the generated one: PDF coordinates are stored to 0.001 pt, and the calibration from tick marks adds a little more.

## Published vs generated values

Axis values of the published markers are derived from the PDF positions (see above); page positions are the PDF's own numbers. All 192 rows are in `compare.csv`.

<table>
<tr><th rowspan="2">marker</th><th colspan="2">Correlation-Based Hyperedge Weight</th><th colspan="2">Mutual Information-Based Hyperedge Weight</th><th colspan="2">page x (pt)</th><th colspan="2">page y (pt)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>0</td><td>0.037380</td><td>0.037380</td><td>0.548097</td><td>0.548096</td><td>267.213</td><td>267.213</td><td>477.308</td><td>477.309</td></tr>
<tr><td>1</td><td>0.187186</td><td>0.187186</td><td>0.704476</td><td>0.704476</td><td>439.932</td><td>439.932</td><td>411.233</td><td>411.233</td></tr>
<tr><td>2</td><td>0.130318</td><td>0.130318</td><td>0.517669</td><td>0.517668</td><td>374.366</td><td>374.367</td><td>490.166</td><td>490.166</td></tr>
<tr><td>3</td><td>0.095651</td><td>0.095651</td><td>0.484089</td><td>0.484089</td><td>334.397</td><td>334.397</td><td>504.354</td><td>504.354</td></tr>
<tr><td>4</td><td>-0.019435</td><td>-0.019435</td><td>0.520989</td><td>0.520988</td><td>201.707</td><td>201.707</td><td>488.762</td><td>488.763</td></tr>
<tr><td>5</td><td>-0.019441</td><td>-0.019441</td><td>0.505238</td><td>0.505236</td><td>201.700</td><td>201.700</td><td>495.418</td><td>495.419</td></tr>
<tr><td colspan="9">markers 6 to 187: see <code>compare.csv</code></td></tr>
<tr><td>188</td><td>0.077710</td><td>0.077709</td><td>0.567474</td><td>0.567474</td><td>313.711</td><td>313.710</td><td>469.121</td><td>469.121</td></tr>
<tr><td>189</td><td>0.002882</td><td>0.002882</td><td>0.454903</td><td>0.454904</td><td>227.438</td><td>227.437</td><td>516.686</td><td>516.686</td></tr>
<tr><td>190</td><td>-0.035793</td><td>-0.035793</td><td>0.539625</td><td>0.539624</td><td>182.847</td><td>182.847</td><td>480.888</td><td>480.889</td></tr>
<tr><td>191</td><td>0.173276</td><td>0.173276</td><td>0.628328</td><td>0.628327</td><td>423.895</td><td>423.895</td><td>443.408</td><td>443.409</td></tr>
</table>

## Figure overlays

Red ring: a published dot the generator reproduces. Black `+`: the generated value, at the dot's own position on the other axis. Grey ring: a dot that is not reproduced (none in this figure). The second picture is a close-up of one dense region (`python make_overlays.py`).

![Figure 10: 192 of 192 points reproduced](overlays/figure_10_overlay.png)

Figure 10 of Bai et al. 2025 (CC BY 4.0), with markers added.

![Figure 10, close-up: 33 of 33 points in the region reproduced](overlays/figure_10_zoom_dense.png)

Figure 10 of Bai et al. 2025 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Number of points.** The PDF page holds 192 markers; Table 1 gives 192 samples for 5xFAD (one hyperedge per sample) and the text says the figure shows 192 hyperedges.
2. **Order.** The nearest generated point to marker *i* is draw *i* for 192 of 192 markers; no other draw is closer than 0.96 pt to any marker, the matching one at most 0.0013 pt.
3. **Constants.** y = 0.5000 + 0.8000 x + 0.0700 z and x = -0.06000 + 0.26000 u, with z the normal and u the uniform draws. `np.random.normal(0, 0.07, n)` gives exactly the same y as `0.07 * randn(n)`.
4. **The Spearman coefficient in the title.** Spearman of the 192 plotted points is 0.6876 (0.69; t = 13.05 on 190 degrees of freedom, so p prints as 0.000), equal to that of the generated points. The 176 markers drawn as a fill plus a separate edge path give 0.7207 on their own.
5. **Size of the match.** Mean coordinate difference 3.2e-04 pt, maximum 1.3e-03 pt. A naive estimate (independent values) puts the chance that 192 x positions each land within 0.002 pt of a given point at about 10^-936, before counting y.
6. **Axis limits.** The y limits (0.3118 to 0.8595) and the right x limit (0.2093) equal matplotlib-style automatic limits (5% margin) of the plotted values; the left x limit is -0.0600 (see "Not explained").

## The screen's own replay kit


## Not explained

- **Why the figure holds generator output.** The paper describes the points as averages of pairwise correlations and of mutual information of the genes of each sample's hyperedge. The replay shows only that the plotted positions equal the generator's output; it does not show how they reached the figure. Possible explanations include a placeholder or demonstration plot left in the manuscript, or plotting code that was not run on the real weights. Nothing in the paper or the replay decides between them.
- **The left x limit.** The frame's left edge is at -0.0600, the lower bound of the uniform draw, whereas automatic limits of the plotted x values would be -0.0713 (the right edge, 0.2093, matches the automatic value). It may have been set by hand.
- **The 5xFAD data and WGCHNA results.** The underlying expression data, the hyperedge weights the method would compute from it, and the other figures and tables (the screen reported no other match) were not examined here.

## Open checks

- The authors' Python code (Zenodo record 15023675, named in the data availability statement) was not downloaded. It would show how Figure 10 was produced.
- No earlier version (preprint, thesis, conference paper) was searched for.
- The PDF used is the one in the PMC Open Access bucket; the publisher's figure file was not compared.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF screen, 2026-11-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- `np.random.seed(42)` seeds NumPy's legacy Mersenne Twister (`RandomState`). `uniform(low, high, n)` is `low + (high - low) * random_sample(n)`, one 53-bit double per two 32-bit words, so x occupies words 0 to 383. `randn` then uses the legacy polar method on the following words, two normals per accepted pair.
- The screen's stream positions for the x axis are 0 to 185 in 8 blocks with gaps; the gaps are markers the screen did not group (see "The screen's own replay kit"), not skipped draws: with all 192 markers every draw 0 to 191 is used once.
- The tick-mark calibration is a least-squares line through the 6 x ticks and 5 y ticks of the plot; `axis_ticks.csv` holds them and the frame edges.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12006133.1/PMC12006133.1.pdf [page 12], x 'p12-fam4' | `np.random.seed(42)`, then `154.93767100906797 + 299.76906622067537 * np.random.random_sample(72)` | `rng(42)`, then `154.93767100906797 + 299.76906622067537 * rand(72, 1)` | 39–71 | 0 of 32 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12006133.1/PMC12006133.1.pdf [page 12], x 'p12-fam4' | `np.random.seed(42)`, then `154.93764996645416 + 299.7683939504402 * np.random.random_sample(103)` | `rng(42)`, then `154.93764996645416 + 299.7683939504402 * rand(103, 1)` | 73–102 | 0 of 29 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12006133.1/PMC12006133.1.pdf [page 12], x 'p12-fam4' | `np.random.seed(42)`, then `154.93788809296512 + 299.7684360697209 * np.random.random_sample(38)` | `rng(42)`, then `154.93788809296512 + 299.7684360697209 * rand(38, 1)` | 17–37 | 0 of 21 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12006133.1/PMC12006133.1.pdf [page 12], x 'p12-fam4' | `np.random.seed(42)`, then `154.93759444194373 + 299.7691392449576 * np.random.random_sample(156)` | `rng(42)`, then `154.93759444194373 + 299.7691392449576 * rand(156, 1)` | 140–155 | 0 of 15 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12006133.1/PMC12006133.1.pdf [page 12], x 'p12-fam4' | `np.random.seed(42)`, then `154.9376374396385 + 299.7684035338982 * np.random.random_sample(14)` | `rng(42)`, then `154.9376374396385 + 299.7684035338982 * rand(14, 1)` | 0–13 | 0 of 13 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12006133.1/PMC12006133.1.pdf [page 12], x 'p12-fam4' | `np.random.seed(42)`, then `154.93787266130437 + 299.76836653353956 * np.random.random_sample(139)` | `rng(42)`, then `154.93787266130437 + 299.76836653353956 * rand(139, 1)` | 129–138 | 0 of 10 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12006133.1/PMC12006133.1.pdf [page 12], x 'p12-fam4' | `np.random.seed(42)`, then `154.9376608536394 + 299.768969543221 * np.random.random_sample(113)` | `rng(42)`, then `154.9376608536394 + 299.768969543221 * rand(113, 1)` | 104–112 | 0 of 7 |
| F1B8 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12006133.1/PMC12006133.1.pdf [page 12], x 'p12-fam4' | `np.random.seed(42)`, then `154.937639045065 + 299.7689333754114 * np.random.random_sample(186)` | `rng(42)`, then `154.937639045065 + 299.7689333754114 * rand(186, 1)` | 178–185 | 0 of 7 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Frontiers-in-Genetics-2025-PMC12006133-10.3389--fgene.2025.1560841-hyperedge-weights-scatter.csv` | the 192 markers of Figure 10: axis values and page positions, in drawing order |
| `axis_ticks.csv` | page positions of the axis tick marks and plot frame |
| `extract_markers.py` | reads the csv files above from the PDF (needs PyMuPDF and `sources/`; not needed for the replay) |
| `replay.py` | regenerates the points with NumPy and compares them; writes `compare.csv` |
| `compare.csv` | published, generated and difference for every value |
| `checks.py` | the supporting observations |
| `make_overlays.py`, `overlays/` | draws the reproduced points and the generated values on Figure 10 of the PDF (needs PyMuPDF, matplotlib and `sources/`) |
| `requirements.txt` | `numpy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding statement). "The author(s) declare that financial support was received for the research and/or publication of this article. This work was supported by the National Natural Science Foundation of China (Grant Grant No. 62466049) and the Natural Science Foundation of Qinghai Province (Grant No. 2023-ZJ-916M)."
