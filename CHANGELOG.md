# Changelog

Compiled from the GitHub release notes, pull requests and git history. Dates
are those of the GitHub releases.

## 2.5.7 — 2026-12-29

### Fixed

- MoleditPy now knows when a structure has no bond orders, only single bonds from the
  distances: it no longer offers to optimize it with them, and its analysis takes the
  properties from the atoms.
- MoleditPy now knows that the bonds of a cell drawn from its atoms come from the
  distances alone: it no longer offers to optimize such a preview, and its analysis
  takes the properties from the atoms (moleditpy-periodic-shared 1.6.3).

## 2.5.6 — 2026-12-23

### Wrong results

Each affected 2.5.5 and earlier.

- **Scan steps.** A step count or step size that could not be read (`36.0`,
  `0,05`, `5 deg`) was written as 10 steps of 0.10 while the table showed what
  was typed. Apply now marks the cell and stops. Look at the `S` lines of such
  scans and repeat those with the wrong range.
- **Geometry level of `A//B` routes.** The builder wrote the first method on both
  sides: `M062X/def2TZVP//B3LYP/6-31G(d)` became `...//M062X/6-31G(d)`. The text
  after `//` is kept. Repeat jobs whose route went through Apply.
- **A single point after a scan** became `Opt=(ModRedundant)` when the builder was
  opened again in the same dialog.
- **`TD` without `NStates`** was rewritten with 6 states; it stays at Gaussian's 3.
- **ONIOM layers after an edit.** When atoms were deleted or the molecule was
  replaced, the layers kept their numbers and held other atoms. Such an input is
  refused now. Check the layer letters of ONIOM inputs written after an edit.
- **Loaded files.** Reset/Refresh wrote the molecule of the main window when the
  coordinates of the file could not be read, made frozen atoms free, and left PBC
  or ONIOM on from the job before. ONIOM files with one charge pair and freeze
  codes were read with shifted coordinates. Repeat jobs made this way.
- **Charge and multiplicity** stopped at 10, too few for a large supercell of ions
  or radicals.

### Fixed

- Constraints are written before the basis set and `$NBO`, each as its own
  section. Applying the builder repairs a tail that has them inside the basis set.
- Solvents with a comma (`N,N-DiMethylFormamide`, `1,4-Dioxane`) can be changed.
- The builder shows `scrf=(solvent=water)`, `SCRF=SMD`, `td(nstates=10)`,
  `Pop=(NBO,...)` and similar spellings, and a new choice replaces the old one
  instead of standing beside it. The same holds for entries from the search.
- IRC jobs get `CalcFC` unless the route says where the force constants are.
- Ghost atoms from an XYZ file keep their label (`Bq`, `H:` as `H-Bq`); an unnamed
  dummy atom stops the input instead of being written as `*`.
- Read from files now: `0,1` as the charge line, `H(Iso=2)`, `C(Fragment=1)`, atom
  types, inline `Variables:`, translation vectors with their cell, `%mem` without
  a unit, `%cpu`. Z-matrix variables no longer stay in the tail.
- Reset/Refresh asks first, and names what the settings cannot write again.
- ONIOM takes `CCSD(T)/basis` and the like as the High layer, and does not take
  `TDA` for a method. Copied coordinates of a plain second job have no layers.
- WFN/WFX files are named after the saved input, so two jobs in one folder no
  longer overwrite each other's file.
- SCRF Dipole has a field for the radius and says when it is missing. The Gen
  template says that LanL2DZ needs its core potential.

## 2.5.5 — 2026-12-23

Uses moleditpy-periodic-shared 1.6.1 (1.5.0 before).

### Wrong results

Each affected 2.5.4 and earlier unless a version is given.

- **A molecule edited while the dialog is open** (atoms moved in the 3D view, an
  optimizer working in place) was saved with its old geometry, periodic or not.
  The dialog now looks again when you return to it and before it saves or
  submits. An input you edited by hand is left alone.
- **Charge of a periodic job.** A supercell got the charge of one copy, or none
  once it was shown in 3D, and a crystal from a CIF could get the charge of the
  molecule open in the editor. The atoms of the cell are counted now.
- **Warnings about the crystal were never shown**: an incomplete CIF (only the
  asymmetric unit), partly occupied or overlapping sites, ghost atoms left out
  of the cell. They stand below the periodic settings now.
- **A crystal shown in the 3D view** became a cluster in a vacuum box when the
  generator was opened again. It keeps its cell.
- **An input kept open from a closed project** took the molecule of the next
  project, and could draw its own cell into it.
- **CIF files.** Magnetic CIFs were read as the asymmetric unit only. Labels
  without a type symbol such as HO1 or CD1 were read as holmium or cadmium.
  Rows that could not be read were skipped, so atoms went missing: the read
  now stops and shows the row.
- **Reduce to the primitive cell** removed real distortions of up to 0.1 A.

### Fixed

- Save no longer writes a file that holds only an error message; it shows the
  message instead. Cancelling the save no longer submits the older file.
- Deuterium (D, 2H) is written as H, with a note about the mass.

## 2.5.4 — 2026-12-18

### Wrong results

- Structures read from a CIF (pinned moleditpy-periodic-shared 1.5.0). ICSD
  exports write 0 as `.`, and those sites were dropped without a word: every
  atom at the origin or on a coordinate plane vanished (KMnF3 read as a lone
  K). A site labelled `Wat` was read as tungsten instead of oxygen. Reread any
  ICSD CIF and regenerate the inputs written from it.
- A site whose coordinates cannot be read (`?`) now stops the read with its
  label instead of being left out. A cell tag inside a one-row `loop_` is
  read, and primitive reduction no longer refuses a rhombohedral cell written
  with rounded coordinates or a cell with an atom just off a centring
  position.

## 2.5.3 — 2026-12-14

- Added `CITATION.cff` naming Hiromichi Yokoyama as the sole author, so the Zenodo record for this release carries correct creator metadata. Metadata only; no functional changes.

## 2.5.2 — 2026-12-10

- **Box selection** in the Assign Layers dialog, as in the host's Move Selected Atoms. With **Box Selection: ON**, dragging a rectangle in the 3D view adds every atom inside it to the layer chosen in Assign to. In Molecule mode it adds their whole molecules, and atoms move out of the other layer. Like the host's, a box only adds. A drag too small to be a box is ignored, so the layers are kept. While box mode is on, the click picker is detached so that the press starting a drag is not taken as a click. Turning it off, or closing the dialog, restores the host's interactor style.

## 2.5.1 — 2026-12-10

- **Three-layer ONIOM.** Filling in the new Medium layer model chemistry writes `ONIOM(High:Medium:Low)`. The input gets the six charge/multiplicity pairs in the order the Gaussian manual gives (real-low, intermediate-medium, intermediate-low, model-high, model-medium, model-low), with a new Intermediate system charge/mult. Medium atoms get an `M` suffix. H link atoms go on the lower-layer atom of every boundary: Low next to Medium or High, and Medium next to High. Leaving the Medium field empty keeps the two-layer job.
- ONIOM options (e.g. `EmbedCharge`) have their own field and are written as `ONIOM(...)=EmbedCharge`.
- **Loading an ONIOM input works again for regeneration.** In 2.5.0 the loaded route kept its `ONIOM(...)` keyword, so rebuilding the preview stopped with "the route already requests ONIOM". The route now gets back the High-layer method/basis. Medium atoms, the Medium model chemistry, the intermediate charge and the options are restored too, rather than Medium atoms being folded into High.
- Layers are picked in their own **Assign Layers...** dialog. Picking and the High/Med labels in the 3D view are active only while that dialog is open, as in the host's Move Group dialog. The panel says plainly that you pick the High layer (the model system, usually the QM region), not the MM side, and that every other atom stays Low.
- **Color by Layer** colors the 3D view (High red, Medium orange, Low blue) with the host's batch color API, and follows later picks. **Reset Colors** removes the colors, which are also removed when the dialog closes.
- The ONIOM panel moved to the bottom of the settings, just above the Link1 job.

## 2.5.0 — 2026-12-10

- Two-layer ONIOM: a new panel turns the route's method/basis into the High layer of `ONIOM(High:Low)` and writes the three charge/multiplicity pairs (real system, model system at the high and the low level), an `H` or `L` suffix on every coordinate line, and an H link atom on each Low atom bonded to the High layer, which Gaussian requires to be given explicitly. Loading an ONIOM input restores the panel. A Low atom bonded to two High atoms, PBC, checkpoint geometries and Z-matrix output are refused with a message in the preview. The Link1 step is not converted.
- The High layer is picked in the 3D view. A click works as in the host's own dialogs: in Molecule mode it adds or removes the clicked atom's whole connected molecule (Move Group), and in Atom mode it adds or removes one atom (Move Selected Atoms). Clicking empty space keeps the selection; Clear empties it.
- The model-system charge/multiplicity is taken from the main Charge/Mult when ONIOM is first switched on, and the panel shows the formal charge of the High atoms as a check. UFF is the default Low layer; Gaussian assigns its atom types. Amber atom types are not written, and the panel says so.

## 2.4.0 — 2026-11-30

- The periodic (PBC) panel's molecule source now honours the cell recorded on the molecule itself (its `moleditpy_cell` property, via periodic-shared 1.3.0): a fully periodic recorded cell is used as the cell, instead of a vacuum box built around the molecule.

## 2.3.1 — 2026-11-30

- **Wrong results, 2.2.0 and 2.3.0: building a supercell more than once multiplied the atoms.** The auto-preview's expanded molecule was reused as the build source, so each rebuild tiled the already-tiled system and the generated input described a far larger system than the one shown. Builds now always start from the source molecule (periodic-shared 1.2.1).
- The PBC panel is hidden while periodic mode is off, and the dialog layout was adjusted.

## 2.3.0 — 2026-11-30

- New cell source in the PBC panel, "Manual cell (typed in)": type in the cell lengths and angles and the current molecule is placed into that cell (periodic-shared 1.2.0).

## 2.2.0 — 2026-11-29

- Periodic boundary condition (PBC) support: for periodic systems the generator writes the translation vectors into the input. A panel chooses the structure source (the current molecule, a CIF file, or the CIF viewer), edits the cell, and builds supercells.
- README: the Pop=NBO6/NBO7 options are listed.

## 2.1.7 — 2026-11-14

- Population analysis: NBO6, NBO6Read, NBO7 and NBO7Read are now offered by the Population combo. They could previously be reached only through the Search tab, which appended them as raw text next to the combo's own Pop= entry. The $NBO tail section is inserted for the Read variants, including inside a Pop=(...) option list.
- **Wrong results, all earlier versions: several keyword catalog entries were spellings Gaussian does not accept.** M06-L, M06-HF and MN15-L are now written M06L, M06HF and MN15L; Guess=HCore is Guess=Core; Polar=Opt and HyperPolar are Polar=OptRot and Polar=Gamma. Inputs generated with the old spellings were rejected by Gaussian.

## 2.1.6 — 2026-11-13

- **Wrong results, all earlier versions: ModRedundant scan steps were rounded to two decimals**, so a step of 0.025 Å was written as 0.03 and the scan ran with a different step from the one entered; reloading an input rewrote it the same way. Two decimals remain the minimum, and finer steps keep their digits.
- **Wrong results, all earlier versions: with a Gen basis or another tail section, the Output=WFN/WFX filename followed the tail with no blank line**, so Gaussian read the filename as part of that section. The blank line is now written, as the Link1 step already did.

## 2.1.5 — 2026-10-30

- The mouse wheel scrolls the settings dialogs again, instead of acting on the control under the pointer.

## 2.1.4 — 2026-10-26

- The Load Input button's placement in the dialog was fixed.

## 2.1.3 — 2026-10-25

- Generated charge/multiplicity and resource settings are preserved across project save and reopen.
- Complex imported or edited input stays authoritative and no longer replaces the project's molecule.
- Automatic file references chosen by Save As are preserved across regeneration and project reopening.
- Extreme numeric input is retained as text, without overflowing the Qt or RDKit integer fields.
- Unsaved old input editors are kept isolated from new project state after a document reset.
- Input files are written through staging, so a failed export leaves the existing file intact.

## 2.1.2 — 2026-10-23

- **Wrong results: coordinates are exported in the length units the job selects**, and angular values are converted for radian Z-matrices. Before, coordinates could be written in a unit other than the one the job specified.
- **Wrong results, 2.1.0 and 2.1.1: imported ghost atoms could become real atoms again after Refresh**, changing the atom and electron counts of the generated input. Ghost labels are now kept in the property the writers and the electron counting use.
- **Wrong results: the catalog's Opt=CalcHess is Opt=CalcFC, and the M062X method spelling was corrected.** Selecting a transition-state search no longer silently adds NoEigenTest; an explicitly supplied NoEigenTest remains available.
- Checkpoint handling: Geom= modes honour the input sections that must be omitted, including Geom=(...,AllCheck) option lists and general-basis tails. Link1 no longer reapplies Job 1's OldChk source, a checkpoint selection produces a Geom=Check job when the route omits it, copy-coordinate jobs use Job 2's units, Job 2 writes its own WFN/WFX filename, and uppercase .CHK extensions are preserved.
- Recovery of an existing input keeps its method and basis instead of injecting the builder's default basis, and the spin is validated as a range as well as by electron parity. Nonfinite coordinate data is refused instead of being written as NaN.
- Draft recovery and the preservation of Zenodo metadata were fixed.

## 2.1.1 — 2026-10-22

- `.gjf` and `.com` files are registered for MoleditPy file opening and for drag and drop onto the main window.
- Loading an input preserves the original text while its conditions are recovered and its structure displayed. Formats are validated before opening, drop-triggered UI work is deferred, and callback exceptions are contained.
- Cancelling or failing a load no longer changes the current host file name.

## 2.1.0 — 2026-10-22

- Existing Gaussian input files can be loaded, from Load Input File... or File > Import > Gaussian Input..., including when no molecule is loaded. Cartesian and Z-matrix structures are displayed, and Job 1 resources, keywords, charge and multiplicity are recovered. Additional jobs and unsupported commands remain in the original text.
- Imported or directly edited preview text is authoritative, and is preserved through project save and reopen in a single optional `input_text` field; normal generated previews, reverted edits and a fresh Reset/Refresh Preview do not store redundant full text. Recover Conditions from Text refreshes the recovered fields and geometry; Reset/Refresh Preview switches back to form-based generation.
- Loading never writes the source input file; explicit saves preserve the authoritative text and filenames.

## 2.0.0 — 2026-10-19

- Migrated from PyQt6 to PySide6 for MoleditPy 5.

## 1.5.0 — 2026-09-24

- **Wrong results, all earlier versions: rebuilding a route silently dropped or changed options the builder has no control for.** The rebuilt route is now compared with the original: missing options are merged back into their keyword and missing keywords are carried through verbatim. Opt=TS and Opt=(QST2) stay transition-state searches, Freq survives next to Opt=(TS,...), and Stable=Opt, Temperature/Pressure, Counterpoise, Pseudo=Read, Geom=Connectivity, SCF=(MaxCycle=...) and Int=UltraFine are kept or recognised. A route with no job keyword stays a single point instead of gaining Opt Freq, "TS" inside NStates is no longer read as a transition-state search, and reopening the builder no longer brings back deleted keywords.
- **Wrong results, all earlier versions: ghost atoms (Bq) were counted in the charge/multiplicity parity check.** Ghosts are now excluded, charge and multiplicity are recomputed when the molecule is edited while the dialog is open, and ORCA-style "H:" ghosts are written as Gaussian's "H-Bq".
- Link1: the dialog now warns when copied coordinates follow an Opt (Job 2 would use the starting geometry), when Checkpoint is chosen without Geom=Check in the Job 2 route, and when both are set.

## 1.4.3 — 2026-09-23

- Plugin metadata (tags and description) aligned with the plugin registry entry, which is re-synced from these constants on every release.

## 1.4.2 — 2026-09-22

- README: a MoleditPy compatibility badge was added.

## 1.4.1 — 2026-08-18

- Closing the dialog with Escape, or with the window's own Close button, after editing an input now asks whether to save, as closing with the X already did; unsaved edits are no longer discarded silently on those paths. Cancelling the close also no longer leaves the builder window shut behind the dialog.

## 1.4.0 — 2026-08-18

- %oldchk can be filled with a configurable Job Manager relay tag ([prevfile:.chk] by default) instead of a literal filename, so the source job's checkpoint name never has to be guessed in advance. The tag text is editable, and Save as Default remembers it for new documents.
- **Wrong results: applying Guess=Read/Guess=Mix or NoSymm from the Search tab bypassed the dedicated controls**, so a later manual change to the real control could put two conflicting directives (for example both Guess=Mix and Guess=Read) into the same generated route. Search selections now go through the same widgets as manual ones.

## 1.3.1 — 2026-08-16

- Keyword Search tab fixes: the search table filter no longer breaks on the payloads of Qt text and category signals; applying a search result keeps catalog terms that have no lossless control mapping and uses the exact task selection; search terms are handled correctly on the route builder for the second job as well.

## 1.3.0 — 2026-08-16

- Release infrastructure only: the Zenodo archival upload was fixed (legacy licence ids are normalised to their SPDX equivalents, a retry clears a half-built draft left behind by a failed run, and the draft file list is read in whichever shape Zenodo sends it). No change to generated input.

## 1.2.0 — 2026-08-06

- New optional "Submit to Cluster..." handoff: when the Job Manager plugin (0.2.0 or newer) is installed, a button beside Save saves the input if it is new or modified and hands it to Job Manager's submit wizard. Without Job Manager the button is not shown.
- Releases are archived to Zenodo automatically when a release is published, and the README gained version and download badges.

## 1.1.2 — 2026-07-30

- **Wrong results, all earlier versions: Z-matrix dihedral references were chosen purely by recency**, with no check that they form a usable plane. When the reference angle is near 0 or 180 degrees the dihedral is indeterminate, so the value written was numerical noise (methyl isocyanate anchored a dihedral to a 0.6 degree triple). References are now accepted only when the angle they subtend is more than 8 degrees from collinear, falling back to the previous choice when no bent candidate has been defined yet. The geometry itself does not move; the same structure is described with well-defined internal coordinates.

## 1.1.1 — 2026-07-21

- The dialog failed to open at all under PyQt6: the syntax highlighter used an unscoped enum name that does not exist in PyQt6. Fixed. The preview pane also no longer opens blank until the first edit.

## 1.1.0 — 2026-07-11

- The TD-DFT settings moved out of the Properties tab into a dedicated TD-DFT tab of their own.
- A ModRedundant scan row now forces the job type onto Scan and drops Freq. A relaxed scan and a trailing Freq in the same job step are incompatible, so Freq is never emitted for a scan even if the previously selected job was Opt Freq or Freq Only.
- Ticking a Scan checkbox left the Freq Options group visible for one extra edit cycle, because the panel's UI state was refreshed before the job type was forced onto Scan. The group visibility now follows the forced job type in the same update.
- Presets silently dropped the Link1 job title: saving and reapplying a preset reverted it to whatever was last typed. Presets now save and restore it.

## 1.0.4 — 2026-07-11

- TDDFT job configuration gained TDA (Tamm–Dancoff approximation) support.

## 1.0.3 — 2026-07-11

- The default route print level is now Normal (#).

## 1.0.2 — 2026-07-11

- Route print levels: Normal Output (#N) was added, and the level previously labelled "Standard" was renamed to "Normal" (#).

## 1.0.1 — 2026-07-11

- The dialog's tabs were reordered to put Job Type first.

## 1.0.0 — 2026-07-11

- ModRedundant constraints now sync two ways between the builder table and the input tail: rows removed or edited in the table disappear from or change in the tail, and constraint lines found in the tail populate the table. Non-constraint tail content, such as Gen basis sections, is preserved.

## 0.1.0 — 2026-07-11

- Initial release.
