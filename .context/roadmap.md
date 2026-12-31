# Roadmap

Purpose: show what is ready, what waits and on what, and when each item is done.
Read when: choosing the next task or starting, reviewing or finishing one.
Update when: an item lands, a blocker clears, or the order or way of working changes. Remove completed items.

Every item serves the [route from recording to comparison](project.md#purpose-and-useful-outcome).
Choices that need the user are in [decisions](design/decisions.md#open-decisions).
Ideas without a current need are [parked](design/decisions.md#parked-ideas).

## Now

Nothing blocks these. The first is the current focus, because it changes values
that a comparison would use. The others are
independent of it, so any of them can fill a gap.

| Item | Stream | Done when |
| --- | --- | --- |
| **Read the sampling interval exactly** | Measurement methods | A regular clock from 0.1 ms to 15 s gives its own interval. So does one whose times were rounded on export, and one with jitter or missing samples. The spectrum of a regular 1 s recording needs no interpolation. The chosen [rule](design/decisions.md#inferring-the-sampling-interval) states its tolerance and reason in the [method contract](design/methods.md#rules). Follow the scientific-change procedure. Show the effect on the reference captures, on [broadband power](known-issues.md#breaks-in-the-route) and on saved projects, which store the old interval. |
| **Compare windows in the library** | Comparison | One call takes a saved project, a feature and a window pair, and returns the [comparison table](design/comparison.md#the-comparison-table). It covers every feature the inspector offers. It can apply one pairing rule to many recordings and names those where the rule fails. A CSV export carries definitions, units, settings identity and revision. The [standalone script](../docs/examples/compare_windows.py) agrees on the three features it covers and stays as the independent check. |
| **Open any signal by name** | Curation and import | **Map recording columns** asks for the name and unit of the signal. A folder of voltage CSV files becomes a project without Python. The inspector shows the sampling interval at import and accepts a correction. |
| **Ship the practice project** | Delivery | The installed package creates the A → B → A project without a checkout. A test installs the built wheel and runs the route: open, save, reopen, export, compare. |
| **Generate the reference pages** | Reference | The settings reference and column dictionary come from the catalogs, and a test fails when they are out of date. They replace the glossary rows that repeat them. The measurement reference distinguishes `cycle_up_to_up` from `up_to_up`, and state width from `up_to_down_s`. |
| **Report every failure** | Delivery | A damaged workbook, a bad mapping file, a missing optional package, an unreadable project and an uncached formula cell each give a message that names the file and the cause. The library raises an `OscarKitError` or an import issue. The inspector shows the message in a dialog and writes any other error to a log file, because the Windows build has no console. A folder import names the file where it stopped. A test covers each case with a manufactured file. The [known issues](known-issues.md#breaks-in-the-route) lose these rows. |
| **Draw and keep what the library computed** | Inspector | Every plotted trace and its vertical fit come from the library's arrays. A flat ROI and a signal in 1e-7 M draw as the export does. Typed text commits before a view toggle or **Re-import source…**, and a re-import changes the current draft. A test covers each case. The [known issues](known-issues.md#breaks-in-the-route) lose these rows, and a saved figure can rely on the same arrays. |

## Next

| Item | Stream | Waits for | Done when |
| --- | --- | --- | --- |
| **Confirm an independent ROI** | Curation | The [ROI decision](design/decisions.md#open-decisions) | A researcher records that a small region of interest (ROI) has no parent. Its rows reach the features. The decision survives reopening and re-import, and the export shows it. |
| **Rehearse the route** | Delivery | The library comparison and the practice project | The user goes from a practice recording to a defended comparison using only the guides. Include one mismatch in **Relationship** and one missing value. Each hesitation becomes an edit, a known issue or nothing. |
| **Compare in the inspector** | Comparison | The library comparison, a sketch the user has seen, and the [inspector and unit summary decisions](design/decisions.md#open-decisions) | A view shows each ROI's change across recordings. Selecting a change opens either window's trace. A one-sided value stays visible with its reason. The inspector exports the comparison table and says what it covers. |
| **Support an oscillation judgement** | Measurement methods | The [oscillation decision](design/decisions.md#open-decisions) | Each observation can carry one of three outcomes with the checks behind it, in the library, the inspector and the export. Its error rates are measured on named references. **Diagnostics** counts all three by condition and biological unit. The guide, glossary and labels use the same words. |
| **Hand off to a statistical model** | Hand-off | The library comparison | One exported table holds everything a mixed-effects model needs, including the ROI parent and window order. From that table alone, [lme4 in R](design/decisions.md#open-decisions) recovers a known effect in manufactured data with donors, ROIs, shared windows and missing intervals. A second example does the same in Python. Anything the analyst had to guess is added to the table. [Compare conditions](../docs/compare.md) shows the steps. |
| **Save a figure** | Hand-off | The [figure decision](design/decisions.md#open-decisions). The comparison plot also waits for its view. | A saved trace and comparison plot are usable in a talk without editing, and carry the plotted values, units and window identities. |
| **First use by a colleague** | Delivery | The rehearsal, the comparison in the inspector, **Report every failure**, **Draw and keep what the library computed**, and the [installation and project file decisions](design/decisions.md#open-decisions) | Someone else completes the [first-use tasks](../tests/desktop/README.md#watch-a-first-use) on their own computer. The findings change or confirm labels, packaging and priorities. |
| **Release 1.0** | Delivery | First use, the hand-off to a statistical model, and settled credit and citation | The guides, walkthrough and picture match the installed inspector. CI passes on Linux, macOS and Windows for the same revision. Links in the source archive's README and in the package description resolve. The release is tagged. |

## Streams

A stream can move whenever it has a ready item. One session edits the
repository at a time, so independence means a free choice of order.

| Stream | Independent of the others? | Mostly touches |
| --- | --- | --- |
| Comparison | Yes. Other streams wait for its table. | A new library module, `export`, `desktop/results_model`, the **Features** views |
| Hand-off to models and figures | Once the comparison table settles | Examples, guides, plot widgets |
| Curation and import | Yes | `_curation`, `_project_files`, `io`, dialogs |
| Delivery | Packaging is independent. Trials wait for the route. | `_example`, the build, CI, guides, `errors` and the readers' failure paths |
| Inspector | Yes | `desktop/plots`, `desktop/overlay`, `desktop/inspector`, `desktop/model` |
| Reference | Yes | `docs/`, the settings and column catalogs |
| Measurement methods | Yes. Nothing is planned until a [trigger](design/decisions.md#measurement) arrives. | Numerical modules, the method contract |

**Where streams meet.** Settle a change to one of these before two streams
rely on it: the [comparison table](design/comparison.md#the-comparison-table),
the column catalog, the [project files](design/architecture.md#projects-and-curation)
and the public API.

## Working rules

- Finish the current item before starting another in the same stream.
- Put a new idea in [parked ideas](design/decisions.md#parked-ideas) with
  what would make it worthwhile. Put a new problem in
  [known issues](known-issues.md). Add an item here only when it closes a
  break in the route or makes the route easier to trust or install.
- For a numerical change, start with the [method contract](design/methods.md).
  Derive a check from the definition. Include a case that distinguishes
  plausible answers, such as [two pulses separated by a gap](../tests/reference/README.md#two-pulses-separated-by-a-gap).
- For new or adapted work, use the [glossary](../docs/glossary.md).
- For settings, project or export changes, follow the
  [file compatibility policy](design/architecture.md#public-api-and-conventions).
  Record each format change in the changelog.

### How an item is run

Work on `main`. Split the item into steps and complete them back to back
in one session. For each step, meet the definition of done, have a review
agent check the diff and make one commit. The user reviews the look and feel
of desktop changes. Then stop and report what changed, the tests added, any
effect on results and open questions.

### Definition of done

1. `uv run pytest`, `uv run mypy` and `uv run pre-commit run --all-files` pass.
2. Restructuring preserves results. For an intentional change in a
   measurement, explain the rule and show the effect on a
   [manufactured case](design/methods.md#cases-that-distinguish-the-rules).
   Resolve unexplained differences before the next step.
3. New tests follow the [test layers](../CONTRIBUTING.md#tests) and identify
   the source of each expected value.
4. If a rule, reason, boundary or decision changed, update its one home in
   the context. Otherwise leave the context alone. Code, tests and
   catalogs already describe the implementation.
5. Apply the [private material checks](../AGENTS.md#protected-inputs-and-private-material).
6. The changelog records user-facing changes. Follow the
   [documentation conventions](../CONTRIBUTING.md#keeping-documentation-current)
   for the affected guides and glossary entries.
7. Remove the finished item here and any known issue it fixed. Move
   items whose blocker cleared to [Now](#now).
