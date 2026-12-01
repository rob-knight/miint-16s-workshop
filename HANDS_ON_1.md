# Hands-on 1: run a 16S dataset through MIINT by asking Claude

Three prompts take you from raw reads to diversity results. Nothing is installed on your own
computer: the work runs in Claude's cloud workspace.

Workshop participants: the exact prompts for the workshop data pack are on the handout in the
workshop Drive folder. Prompt 1 is the same as below.

## What you need

- Claude, in a browser or the desktop app, on a plan whose chats have a cloud workspace.
- Your data: one forward-read FASTQ file per sample and a sample sheet (.xlsx, .csv or .tsv) with one
  row per sample. For the workshop this is the data pack, three zip files shared with participants.

## Prompt 1: set up MIINT

Nothing to attach. Send:

```
Download https://raw.githubusercontent.com/rob-knight/miint-16s-workshop/main/install_miint_16s.sh
with curl and run it with bash in your workspace. It installs MIINT (a DuckDB extension), prepares
the Greengenes2 references and writes a 16S workflow script, miint_16s.py. Tell me when its
self-test has passed and how long the install took.
```

It takes one to two minutes and ends with `SELF-TEST PASSED`.

- **Messages that are normal.** If your workspace cannot reach a download site, the installer says so
  ("could not install MIINT from the DuckDB community repository", a curl error, "FastTree helper
  missing") and then takes that file from this repository. One of these retries pauses for about
  30 seconds. What matters is the last lines: `SELF-TEST PASSED` and `All done`.
- **If Claude cannot download the installer.** Open
  [install_miint_16s.sh](install_miint_16s.sh) on this page, use the download button, attach the
  file to your message, and send the same prompt starting "Run the attached install_miint_16s.sh
  with bash in your workspace."
- **If it still fails.** Ask Claude to show the last 30 lines of the installer's output, and send
  them to the workshop organizers.

## Prompt 2: upload the data and check it before running anything

Attach your FASTQ files and sample sheet. A chat takes at most 20 files, so zip them first if you
have more, in zip files of under 30 MB each. Do not unzip the workshop data pack: attach its three
zip files as they are. Then send:

```
The attached zip files hold one forward-read FASTQ file per sample and a metadata spreadsheet.
Unzip them into one folder in your workspace. Before running anything, check that every FASTQ file
matches exactly one metadata row. Tell me which column holds the sample names, how many samples
there are in each group, and anything missing or inconsistent.
```

A good answer counts the files and matches them to rows, names the sample-name column, tabulates
the groups, and lists what is missing or odd.

## Prompt 3: run the analysis

```
Run the MiSeq workflow in miint_16s.py on these samples. Test the columns <column 1> and
<column 2>. Then show me the reads kept per sample, the rarefaction depth and any samples dropped,
the PCoA plots, and the PERMANOVA table, with the run time of each step.
```

- If the reads still start with the forward primer, add: "The reads start with the primer
  `<sequence>`: remove it."
- For Nanopore full-length 16S, say "the ONT workflow" in place of "the MiSeq workflow".
- 48 samples of 10,000 reads take about two and a half minutes on the two cores of a Claude
  workspace. Nearly all of that is one alignment step, which runs on one core so that the results
  are identical every time.

## Follow-up prompts

```
Test the treatment column separately within each level of the other column. With this many samples
per group, what is the smallest p-value this test can give?
```

```
Run the whole workflow again without changing anything. Is every number the same? If any moved,
does a conclusion change?
```

```
List the metadata this sheet would need before a treatment effect could be trusted or a model
trained on these samples. Write it as a template with one row per sample, and mark which columns
are missing today.
```

## Quality-control report

Write what you found in your own run.

| Check | Look at |
|---|---|
| Sequencing depth and technical quality | Reads kept, reads per sample, features per sample, samples dropped |
| Controls | Blanks, mock community, replicate samples |
| Batch effects and confounders | What separates the samples on the PCoA plots; what travels with treatment |
| Inclusion and exclusion rules | Which samples or features were removed, by what rule, and who chose it |
| Metadata gaps | What is missing from the sheet to interpret a treatment effect |

## Minimum metadata

What a dataset should record for every sample before a treatment effect is interpreted or a model
is trained.

- **Design:** IDs for farm, house, pen and animal, each linked to the sample ID; treatment, dose,
  start and stop; comparator and how units were randomized; outcome, its units and the date
  measured.
- **Biology:** species, breed or line, and sex; age in days at each sample; diet phase and feed
  batch; medication, vaccination, health events and mortality.
- **Process:** sample type and gut site; date, time and sampler; preservative and storage time;
  extraction plate and well, kit lot, sequencing run; blanks and mock communities, with their
  results.
- **To compare studies:** platform, chemistry and basecaller; primers and 16S region; pipeline,
  reference database and their versions.
