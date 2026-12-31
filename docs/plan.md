# Plan your study

Use this page before you record. It shows how to spread recordings over donors,
dishes and conditions so that the results can answer your question. A statistical
model cannot repair the wrong design afterward. If you already have recordings,
read [Count the right samples](#count-the-right-samples) and
[Decide before you compare](#decide-before-you-compare).

## An example to adapt

You want to know whether a drug speeds up calcium oscillations in cells from human
donors. Each donor supplies two dishes. One dish receives the drug. The other
receives the vehicle, which is the same solution without the drug.

```text
Donor 1    Dish 1     Control → Drug    → Washout    20 cells
           Dish 2     Control → Vehicle → Washout    20 cells
Donor 2    Dish 3     Control → Drug    → Washout    20 cells
           Dish 4     Control → Vehicle → Washout    20 cells
  ...
Donor 6    Dish 11    Control → Drug    → Washout    20 cells
           Dish 12    Control → Vehicle → Washout    20 cells
```

Three choices make this design useful.

- **Each cell is measured in every window.** You can compare a cell with itself.
  Differences between cells then matter less. These are *repeated measurements*.
- **Each donor supplies both dishes.** Suppose that some donors received only the
  drug, and others only the vehicle. A difference between donors could then look
  like an effect of the drug.
- **One dish never receives the drug.** Dyes bleach and cells change during a
  recording. The vehicle dish shows how much the signal changes without the drug.

The question is now precise. Does the signal change more under the drug than under
the vehicle?

## Count the right samples

| Level | In the example | What it tells you | In OscarKit |
| --- | ---: | --- | --- |
| Donor | 6 | Whether the effect holds across donors | A field that you add, such as `donor_id` |
| Dish | 12 | Whether it holds across dishes. All cells in a dish share each solution change. | One recording. If you record a dish twice, add a `dish_id` field. |
| Cell | 240 | How much cells differ within a dish | A region of interest (ROI) |
| Window | 36 | How each cell changes during a recording | A window with a condition label |

To apply the result to other donors, count donors. Your sample size is then 6.

Cells from one donor tend to respond alike, so 240 cells are not 240 independent
samples. Treating them as independent is called *pseudoreplication*. It makes a
result look more certain than it is.

### More donors help more than more cells

Suppose that the drug shortens the interval between pulses by 10 s on average. The
average response differs between donors with a standard deviation of 5 s. Within a
donor, cells differ with a standard deviation of 10 s. The standard error shows how
far a measured average typically falls from the true one.

| Donors | Cells from each donor | Cells in total | Standard error of the average change |
| ---: | ---: | ---: | ---: |
| 3 | 40 | 120 | 3.0 s |
| 3 | 400 | 1,200 | 2.9 s |
| 12 | 10 | 120 | 1.7 s |

Ten times as many cells barely improve the estimate. Four times as many donors cut the
standard error by more than 40%, with the same number of cells in total.

Now treat the 120 cells from three donors as independent. The standard error appears
to be only 1.0 s. If the drug has no effect, a *t*-test on the changes in those cells
still finds a “significant” change in about half of all experiments. It should find
one in 5%.

These numbers come from a calculation and a simulation with the variation stated
above. Your donors and cells will vary by other amounts.

### How many donors do you need?

- **Plan for at least five.** With fewer, a mixed-effects model may not estimate the
  variation between donors accurately. Five is a minimum for the model. It does not
  ensure that you can detect your effect.
- **Run a pilot.** It shows the size of the change and how much donors differ. Use
  both in a power calculation, or take them to a statistician before the main study.
- **Consider a second dish for each treatment.** With one dish, you cannot tell a
  difference between dishes from a difference in how donors respond.
- **With fewer donors, describe those donors.** Show each one separately. Do not
  extend the result to donors in general.

## Plan each recording

| Decide | Advice |
| --- | --- |
| Window length | Record for at least five times the longest period you expect, after the solution settles. For a pulse every 2 minutes, that is 10 minutes. A shorter window cannot show that an oscillation is absent. |
| Sampling interval | Take several samples across the shortest pulse. Use the same interval in every recording. |
| Order of conditions | If one recording has two drugs, vary their order between dishes. Otherwise you cannot separate the second drug from the first one or from the passing of time. |
| Number of cells | Record enough to describe the dish. Then add dishes and donors. |
| Notes | Mark each solution change during acquisition. Write down the donor, date and batch. Spell each ID and condition the same way every time. |

## Decide before you compare

Each of these choices can change a result. Make them before you look at the
difference between conditions, and write them down.

1. Choose one main question and the [feature that answers it](compare.md#choose-what-to-compare).
   Report the other features as exploratory.
2. [Choose the settings](settings.md) on typical, weak, drifting and quiet traces from
   several recordings. Use the same settings for every recording.
3. Write a [rule for an oscillation](measurements.md#does-it-oscillate) if you plan to
   count the cells that oscillate.
4. List the problems that [exclude data](curate.md#leave-out-data), such as movement. A
   weak or flat response is a result, so keep it.

## Take the design to a statistical model

A mixed-effects model estimates the average effect of the drug. It also estimates how
much donors, dishes and cells differ. It therefore does not count each cell as an
independent sample. It can also use a cell that has a value in only some windows.

1. [Describe each recording](curate.md#describe-the-recordings) with `donor_id` and
   `treatment`.
2. [Check the design](curate.md#check-the-design) on the **Cohort** tab. Confirm that
   each donor has the recordings you planned.
3. Export the project. [Match each level to its column](compare.md#take-the-table-to-a-statistical-model),
   then fit the model in your statistics software.

**A simpler analysis can work too.** Average the change over the cells in each dish.
Then compare the two dishes with a paired test across donors. This counts donors as
the samples. It works best when every dish has a similar number of cells. It can miss
an effect that a mixed-effects model would find.

## Read more

| Source | What it adds |
| --- | --- |
| [Lazic et al. (2018)](https://doi.org/10.1371/journal.pbio.2005282) | How to choose what to repeat, with examples from dishes, slices and animals |
| [Aarts et al. (2015)](https://doi.org/10.1186/s12868-015-0228-5) | Why more donors help more than more cells, even when each donor receives every condition |
| [Yu et al. (2022)](https://doi.org/10.1016/j.neuron.2021.10.030) | Examples of mixed-effects models in neuroscience |
| [Harrison et al. (2018)](https://doi.org/10.7717/peerj.4794) | An introduction to mixed-effects models, written for ecology. The minimum of five groups comes from here. |
