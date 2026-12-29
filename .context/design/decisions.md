# Decision register

Purpose: identify open choices, when to revisit them and what evidence would help.
Read when: planning work that depends on an open choice or preparing the lab session.
Update when: a choice opens, changes or closes. Put the resolved rule and its reason where they apply and remove the entry here.

## Open decisions

| Decision | Options | Recommendation | Due |
| --- | --- | --- | --- |
| [Installation](#installation) | (a) Wheels on PyPI, installed with `uv tool install`. (b) conda-forge. (c) A bundled installer for each platform. | (a); add (c) if the lab session shows a need | Before the lab session |

### Installation

Use the [local wheel instructions](../../docs/install.md) for development builds.
The PyPI option would let a researcher run `uv tool install "oscarkit[gui]"`
to install `oscarkit-inspect` in an isolated environment.
By default uv downloads a Python version when
none is found on the system
([uv documentation](https://docs.astral.sh/uv/concepts/python-versions/)).
A researcher installs uv with one command, then OscarKit with a second, and
starts it by typing a command. A bundled installer gives a double-click start
and a menu entry. pyBOAT, a comparable oscillation tool, ships a Windows
installer and a macOS disk image, and its macOS users must bypass an
untrusted-developer warning
([pyBOAT installation](https://github.com/tensionhead/pyBOAT/blob/master/README.md)).
A bundle costs a build for each platform, signing and notarization on macOS,
and a larger download. conda-forge suits labs that already use conda.

## Questions with a later trigger

| When | What to settle | Evidence to bring |
| --- | --- | --- |
| Researchers have tried the [saved results](desktop.md#choosing-features-and-diagnostics) | Which [questions](feature-scope.md) need shortcuts, plots, a smaller additional table or a view of mixed-effects results? | A repeated task that was hard to complete from the saved project and export |
| An experiment needs [transient response measurements](feature-scope.md#how-big-was-the-transient) | What reference and response intervals does the question need? | A marked trace and the expected result for a brief response, a dip and a gap |
| After 1.0, or when an inspection session cannot answer how much a value depends on a setting | Sensitivity evidence: threshold sweeps, waveform recurrence and the DPSS spectrum. Until then, live settings preview in the desktop serves this purpose. | The step functions already separate detector preparation from detection, so a sweep reuses one prepared signal |
| A lab must combine recordings that give one readout in different units | Conversion between units of one quantity, such as nM and µM, declared in the project | The recordings, and the unit each instrument reports |
| Real use shows that notes and reasons are not enough to recall what was done | Inspection tracking beyond notes, such as an "inspected" mark | What a researcher could not reconstruct from notes, reasons and exports |
| Files from another lab or acquisition program arrive | Does an explicit mapping suffice or do the [source conventions](architecture.md#source-types-and-responsibilities) need a new reader? | Verified sample rows, signal identities and marks reproduced in a manufactured example |
| First proposed correction or bridge preset | Recommend subtraction for differences in ratio units, or fractional change for relative intensity, when that matches the stated question. The researcher chooses. | Show both results on the same trace. For a proposed bridge width, measure the clean cycles on both sides and reject the cycle that crosses the excluded span. Keep bridges off unless selected. |
| First proposed preset with spectrum-guided smoothing | Whether to recommend it for new projects. | The [noise control and signal scaling check](../../tests/numerics/test_spectrum.py) show that pure noise can supply a guide and that changing signal units can remove one. |
| First proposed lab preset | Which question the preset answers. Which size of timing error, missed pulse or extra pulse would change its use. Change the new-project support default only if the extra segments matter for that use. | Compare the candidate with existing settings on known signals and representative recordings. Show the differences in measurements and availability. Keep a reopened project's exact settings. |
| A downstream script or frozen table needs stable fields, or users keep files from an earlier release | Which fields must stay compatible? Do [numerical rules](methods.md) or [file formats](architecture.md#public-api-and-conventions) need versions beyond the package version and source-control revision? | Reopen a saved example. Reproduce the observation, units, native indices, settings, values and reasons. A segment number is local to one calculation. Use the native sample index to locate an event. Edit a window to distinguish a changed result from the saved one. |
| First representative serial batch | Whether measured time or memory warrants caching or parallel work, or skipping the spectrum of each segment when no guide needs it | Compare the batch with repeated single calls, including unavailable results. Profile a typical run and the slowest representative observation before choosing an optimization. |

## Settled

For a proposed change, check the constraint it would affect.

- For a name or label, check the [glossary](../../docs/glossary.md) and
  [contributor conventions](../../CONTRIBUTING.md#conventions).
- For a measurement, check the [method contract](methods.md) and
  [manufactured cases](methods.md#cases-that-distinguish-the-rules).
- For a saved decision, check its [scope](workflow.md#where-things-belong),
  [storage](architecture.md#projects-and-curation) and [export](architecture.md#exports).
- For a new control, check the [task it serves](feature-scope.md#what-to-finish-first)
  and [evidence that would justify it](desktop.md#maintenance-decisions).

## Lab session

Ask one lab member to use the inspector on a clean machine.
Use their answers to refine labels and priorities before 1.0.

| Question | What it could change |
| --- | --- |
| Can they install and start the desktop from the guide? | The [installation decision](#installation) |
| Can they find a missed sample or a clock reset in the import report after reopening a folder project with repeated marks? | Which import warnings need to remain visible on Traces |
| Can they find **Condition** after inspecting a trace and notice missing labels and recording metadata on **Cohort**? | Where to prompt for missing information before comparing windows |
| Can they find an exclusion and its reason with optional layers hidden, and distinguish visible markers from complete cycles? | The [trace controls](desktop.md#trace-controls) and summary |
| Do they read the landmark measures, amplitude, segment, censored and support as intended? | Labels, synonyms and glossary entries |
| Can they explain a measured raw zero beside an unavailable corrected spread, then find the ROIs behind a count? | Which values belong together and which evidence stays visible |
| Do notes and reasons let them recall what they did and why? | Whether inspection tracking returns |
| Can they find the baseline setting, predict which readout will change and judge its effect quickly enough? | The settings editor and the priority of sensitivity evidence |
| Do they think in minutes or seconds? | The display default |
