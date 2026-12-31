# Outside sources

Purpose: keep one list of the outside work behind design choices, with what was read and what OscarKit takes from it.
Read when: checking the basis for a design choice, citing a source or adding one.
Update when: a source is added, rechecked or no longer supports a choice.

No source here sets a value that later work depends on.

## Numerical methods

These explain library calls in the [method contract](methods.md). The first
table was read. The second lists leads that a Crossref record confirmed to
exist. Read one before citing it or taking a rule from it.

| Source | Read | What OscarKit takes |
| --- | --- | --- |
| SciPy [`filtfilt`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.filtfilt.html) | The page, including its notes | Gustafsson edges, the anchored fit's [edge rule](methods.md#baseline), exist here and not in `sosfiltfilt`. The page prefers second-order sections for fewer numerical problems. |
| SciPy [`sosfiltfilt`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.sosfiltfilt.html) | The page | The detector input's zero-phase smoothing, with padded edges. |
| SciPy [`periodogram`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.periodogram.html) | The page | Its defaults are a boxcar window and a constant detrend, so OscarKit names its Hann window and `detrend=False`. The page points to `lombscargle` and `welch` for other estimates. |

| Lead | For |
| --- | --- |
| Gustafsson, *IEEE Trans. Signal Process.* 44, pp. 988–992 (1996), [doi:10.1109/78.492552](https://doi.org/10.1109/78.492552). The SciPy page prints volume 46. | The Gustafsson edge method. |
| Harris, *Proc. IEEE* 66 (1978), [doi:10.1109/PROC.1978.10837](https://doi.org/10.1109/PROC.1978.10837) | The Hann taper and its leakage against other windows. |
| Thomson, *Proc. IEEE* 70 (1982), [doi:10.1109/PROC.1982.12433](https://doi.org/10.1109/PROC.1982.12433) | The DPSS multitaper estimate, [parked](decisions.md#measurement). |
| Lomb, *Astrophys. Space Sci.* 39 (1976), [doi:10.1007/BF00648343](https://doi.org/10.1007/BF00648343), and Scargle, *Astrophys. J.* 263 (1982), [doi:10.1086/160554](https://doi.org/10.1086/160554) | A spectrum from uneven samples, without interpolating to a grid. |
| Mönke, Sorgenfrei and Schmal, bioRxiv preprint (2020), [doi:10.1101/2020.04.29.067744](https://doi.org/10.1101/2020.04.29.067744) | Time–frequency analysis of a rhythm whose period drifts. Check for a published version first. |

## Mixed-effects models

These inform [what a fit owes its reader](comparison.md#statistical-models).
The search on 29 December 2026 looked for reporting guidance and one Python
implementation. It was brief and does not compare packages.

| Source | Read | What OscarKit takes |
| --- | --- | --- |
| Meteyard and Davies, *Journal of Memory and Language* 112, 104092 (2020), [doi:10.1016/j.jml.2020.104092](https://doi.org/10.1016/j.jml.2020.104092) | Table 7 and section 5.1 of the [accepted manuscript](https://centaur.reading.ac.uk/88593/) | The list of items a fit should report. The field is psychology. The guidance concerns the model class and transfers. |
| Yu et al., *Neuron* (2022), [doi:10.1016/j.neuron.2021.10.030](https://doi.org/10.1016/j.neuron.2021.10.030) | The end of example 3, example 4, resources and discussion in the [author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC8763600/) | Cells nested in animals need random effects. A likelihood-based model uses incomplete cases that a repeated ANOVA deletes. |
| Harrison et al., *PeerJ* 6, e4794 (2018), [doi:10.7717/peerj.4794](https://doi.org/10.7717/peerj.4794) | The section on fit and performance, and the passages on random effects with few groups | Report model fit and model adequacy separately. Use at least five groups for a robust variance estimate, as [Plan your study](../../docs/plan.md#how-many-donors-do-you-need) advises. The field is ecology, and the paper cites others for the number. |
| [statsmodels, linear mixed effects](https://www.statsmodels.org/stable/mixed_linear.html) | Overview | It handles some crossed models, by treating the whole dataset as one group. ROIs and shared windows are crossed within a recording, so check that before relying on it. |
| [lme4](https://cran.r-project.org/package=lme4) 2.1-0 for R, published 23 October 2026, and Bates et al., *Journal of Statistical Software* 67(1) (2015), [doi:10.18637/jss.v067.i01](https://doi.org/10.18637/jss.v067.i01) | The package description and the abstract | It fits linear and generalized linear mixed-effects models, so one package can serve a measured value and a yes-or-no answer. This is why it leads the [worked example](decisions.md#open-decisions). Crossed ROIs and windows are recalled as supported. Check that in the manual first. |
| [Bambi](https://bambinos.github.io/bambi/) for Python | The home page and the list of examples | It fits Bayesian mixed-effects models with formulas. The examples include crossed random effects and a hierarchical logistic regression. It needs Python 3.12 or later. |
| MATLAB `fitlme` and `fitglme` | Not read. The site refused the request on 30 December 2026. | Recalled as the mixed-effects functions of the Statistics and Machine Learning Toolbox. Confirm before a guide names them. |

No comparison established which package is best. lme4 is the proposal because it
covers both kinds of response and is widely taught, which is a recalled judgement.

## Study design

These support [Plan your study](../../docs/plan.md), with Harrison et al. above.
They were read on 31 December 2026. The search checked known sources and did not
survey the field.

| Source | Read | What OscarKit takes |
| --- | --- | --- |
| Lazic, Clarke-Williams and Munafò, *PLOS Biology* 16(4), e2005282 (2018), [doi:10.1371/journal.pbio.2005282](https://doi.org/10.1371/journal.pbio.2005282) | The definitions, the three criteria for replication and the in vitro and ex vivo examples | The sample size is the number of units that receive a treatment independently. Cells in one dish share it, so the dish is the smallest such unit. Generalizing to donors needs several donors. A multilevel model cannot repair the wrong replicate. Distinguish what is studied, assigned and measured when labelling counts. |
| Aarts et al., *BMC Neuroscience* 16 (2015), [doi:10.1186/s12868-015-0228-5](https://doi.org/10.1186/s12868-015-0228-5) | The results for designs where each cluster receives both conditions, the section on power and the discussion | Power depends on the number of clusters more than on the observations in each. Ignoring variation in the effect between clusters inflates false positives. A paired test on cluster means keeps the false positive rate and can lose power. Its estimates need equal group sizes. |

## Recording metadata

A search in December 2026 covered experimental units, crossed and nested
effects, spreadsheet consistency and autocomplete. These inform
[metadata entry](workflow.md#recording-metadata). None sets a threshold for
this desktop.

| Source | What OscarKit takes |
| --- | --- |
| [Schielzeth and Nakagawa, *Methods in Ecology and Evolution* (2013)](https://doi.org/10.1111/j.2041-210x.2012.00251.x) | Nesting and crossing describe the design, separately from how effects are fitted. Preserve IDs first. |
| Broman on [consistent codes](https://kbroman.org/dataorg/pages/consistency.html) and [column validation](https://kbroman.org/dataorg/pages/validation.html) | Check values within a field. This is practice advice, not a comparison of interfaces. |
| [W3C combobox pattern](https://www.w3.org/WAI/ARIA/apg/patterns/combobox/) | Manual selection and Escape behavior, adapted to Qt. |
| [Quinn and Zhai, CHI (2016)](https://doi.org/10.1145/2858036.2858305), abstract | More assertive suggestions saved keystrokes and slowed entry in mobile transcription. Test before claiming a benefit. |
| [Chen, Hellerstein and Parikh, UIST (2010)](https://doi.org/10.1145/1866029.1866068), Table 4 | In a study of six clerks, gains on radio buttons did not generalize reliably to autocomplete. Keep alphabetical suggestions. |

## Similar tools

The comparison read the documentation and source of nine tools and two
papers. The software was not run. None was confirmed to keep curated
decisions in plain-text project files that round-trip completely.

| Tool | What it shows | What OscarKit takes |
| --- | --- | --- |
| [pyBOAT](https://github.com/tensionhead/pyBOAT/blob/master/README.md) | Its desktop and API call the same spectrum code. It ships a Windows installer and a macOS disk image, and macOS warns about an untrusted developer. | One computation path with parity tests. The cost of the [installer option](decisions.md#installation). |
| [Pynapple](https://pynapple.org/user_guide/01_introduction_to_pynapple.html) | Labelled, non-overlapping interval sets restrict time series. | Windows as closed, non-overlapping intervals of one recording. |
| [Mesmerize](https://mesmerize.readthedocs.io/en/master/user_guides/flowchart/overview.html) | The archived desktop warns that some parameters are lost on save. [Its successor](https://github.com/nel-lab/mesmerize-core/blob/master/mesmerize_core/batch_utils.py#L23-L33) stores batches in a pandas pickle. | Plain-text project files, atomic saves and a round-trip test for every decision. |
| [NeuroKit2](https://neuropsychology.github.io/NeuroKit/codebook.html) | A codebook describes the returned variables. | The data dictionary. |
| [PeakCaller](https://pmc.ncbi.nlm.nih.gov/articles/PMC5644055/) | Its [script](https://hussmanautism.org/resources/software/) sets interval and frequency to zero when fewer than two peaks exist. | An unavailable value stays empty, with a reason. |
| [MetaCycle](https://cran.r-project.org/web/packages/MetaCycle/refman/MetaCycle.html), [CaSiAn](https://pmc.ncbi.nlm.nih.gov/articles/PMC6129310/) | A period with a p-value, or a mean interval with its standard deviation. | Report support and dispersion. Never call them a confidence interval. |
| [Suite2p](https://github.com/MouseLand/suite2p) | Its desktop [runs the pipeline in a separate process](https://github.com/MouseLand/suite2p/blob/main/suite2p/gui/rungui_utils.py#L118-L147). | A pattern to adopt if worker threads block the interface. |
