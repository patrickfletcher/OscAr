# Decision register

Purpose: list the choices still open, with options, a recommendation and a due point; the questions scoped for later; pointers to settled choices; and the questions for a lab session.
Read when: before a slice that a listed decision affects, when naming anything, or when resolving a decision.
Update when: the user resolves, reverses or defers a decision; move the result into the architecture, the method contract, the roadmap or the glossary, and delete the entry.

One choice remains open: installation. It does not block the next slice.
Further feature inspection, sensitivity evidence and readers for other software are
scoped later, at the points named below. The
[glossary](../../docs/glossary.md) holds the resolved terms.

## Open decisions

| Decision | Options | Recommendation | Due |
| --- | --- | --- | --- |
| [Installation](#installation) | (a) Wheels on PyPI, installed with `uv tool install`. (b) conda-forge. (c) A bundled installer for each platform. | (a); add (c) if the lab session shows a need | Before the lab session |

### Installation

`uv tool install "oscarkit[gui]"` puts the `oscarkit-inspect` command on the
path in an isolated environment. By default uv downloads a Python version when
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
| First downstream script or frozen table, or the first files kept from an earlier release | Which fields that consumer will depend on, and whether it needs a version for each numerical rule or file format beside the package version and source-control revision. A segment number is local to one calculation. The native sample index locates an event on its recording. | Reopen a saved example. Reproduce the observation, units, native indices, settings, values and reasons before promising compatibility. Edit a window to tell a changed result from the saved one. |
| First representative serial batch | Whether measured time or memory warrants caching or parallel work, or skipping the spectrum of each segment when no guide needs it | Compare the batch with repeated single calls, including unavailable results. Profile a typical run and the slowest representative observation before choosing an optimization. |

## Settled

| Choice | Where it is described |
| --- | --- |
| Port by keeping OscarKit's verified code and adapting the prototype's source for the rest, with the prototype as a reference that can be wrong | [Reproduction target](reproduction.md#how-a-port-is-done) |
| The prototype's names and results stay private: the study's name, people, recording identities, paths, data and findings. Its methods, code, settings and technical knowledge are used freely. | [Agent instructions](../../AGENTS.md#project-essentials) |
| Work on `main`, one session per repository at a time. The session that implements a step also runs any comparison it needs from the prototype. | [Roadmap](../roadmap.md#how-a-slice-is-run) |
| Tests prove the code: a small, layered suite backed by analysis, with the prototype cross-checks retired method by method | [Contributor guide](../../CONTRIBUTING.md#tests), [reproduction target](reproduction.md#leaving-the-cross-checks) |
| Saved formats after the core calculation; names in new code at once; guides updated with each public change, and the walkthrough rewritten once for the rebuilt desktop | [Roadmap](../roadmap.md#working-rules) |
| Code, settings files and exports use the glossary's terms. Earlier names appear only among its other names, and the inspector keeps its labels until the desktop rebuild. | [Glossary](../../docs/glossary.md), [contributor guide](../../CONTRIBUTING.md#conventions) |
| Files carry no format version until users need one. Settings, project and export files from earlier development builds are disposable. The package version and source-control revision in each export identify the code that wrote it. | [Roadmap](../roadmap.md#working-rules) |
| One unit for each readout across a project, with no conversion | [Architecture](architecture.md#data-model), [import guide](../../docs/import.md#one-unit-for-each-readout) |
| A recording needs a known sampling interval, declared or inferred. A fall in the time column to near zero is a clock reset; the text of a mark never is. | [Architecture](architecture.md#data-model), [readers](architecture.md#readers), [import guide](../../docs/import.md#clock-resets) |
| The count of adjacent intervals is named `enough_adjacent_intervals`, for what it counts. Spectrum tables leave exports unless requested. CSV text stays exactly as saved. An apostrophe guard would change IDs, negative numbers and genotypes such as `+/+` for scripts. The optional feature workbook uses literal text cells for labels and IDs. | [Glossary](../../docs/glossary.md), [exports](architecture.md#exports) |
| Project and readout settings sections, each with a note | [Architecture](architecture.md#settings) |
| A project holds many recordings, with inclusion and notes in each table, ROI parents, one draft and one **Save project** | [Architecture](architecture.md#projects-and-curation) |
| Create a saved project from a folder. Enter window conditions after inspecting the traces. | [Opening a recording](workflow.md#opening-a-recording), [windows from protocol marks](workflow.md#windows-from-protocol-marks) |
| No review records; an export freezes an analysis | [Architecture](architecture.md#projects-and-curation), [exports](architecture.md#exports) |
| Sensitivity evidence deferred; live settings preview in the desktop | [Reproduction coverage](reproduction.md#coverage), [desktop](desktop.md#settings-preview) |
| Generic readers, with no acquisition program in the public names | [Architecture](architecture.md#readers) |
| Files use seconds and hertz. The desktop displays times in the source file's unit by default, and can switch. | [Architecture](architecture.md#settings), [desktop](desktop.md#display-preferences) |
| An observation holds numerical inputs only. An excluded observation exports its reason and no values. | [Architecture](architecture.md#data-model) |
| Two catalogs in code define every setting and export column | [Architecture](architecture.md#principles) |
| The package version and source-control revision in each export identify the code. Numerical rules have names but no versions until results are published or another tool depends on exports. | [Method contract](methods.md), [deferred features](architecture.md#deferred-with-the-need-that-would-justify-each) |
| Desktop results keyed by the request, with stale results rejected | [Desktop](desktop.md#background-computation-and-stale-results) |
| One person edits a project at a time. A typical project holds about 20 recordings. | [Architecture](architecture.md#projects-and-curation), [budgets](architecture.md#performance-budgets) |
| The spectrum-guided cutoff is an explicit option, never a default | [Method contract](methods.md#detector-input) |
| The user chooses the moment of the study's collaborator handoff, after the desktop works | [Roadmap](../roadmap.md#after-the-desktop) |
| Use OscarKit for the application and `oscarkit` for the package. Keep OscAr for the MATLAB toolbox and repository. | [README](../../README.md) |
| Deferred features and the needs that would justify them | [Architecture](architecture.md#deferred-with-the-need-that-would-justify-each) |
| The resolved vocabulary, with the other names readers may meet. Each landmark measure has its own name, and "period" alone names none of them. | [Glossary](../../docs/glossary.md) |

## Lab session

Ask one lab member these questions with the rebuilt desktop, on a clean
machine. None blocks a slice. The catalogs hold every label in one place, so a
name can still change cheaply before 1.0.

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
