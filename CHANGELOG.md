# Changelog

## OrganPipe 2.0.0

### Upgrading from 1.x
Configuration files of samples from 1.x keep working, since the new fields are optional. The rest needs attention:
- **Working directories**: raw results moved to `results/<sample>/<tool>/<assembler>/<run>/<assembly>/`, so samples processed with 1.x need `-rerun`, which deletes their `results/`, `resources/` and `workflow/reports/` folders. To keep the 1.x reports, copy `workflow/reports/<sample>/` elsewhere first. See [Re-running samples](README.md#re-running-samples-with-new-parameters).
- **Images**: they are pulled once more as `<name>_<tag>.sif`. The old `<name>.sif` files can be deleted. See [Container images](README.md#container-images).
- **Threads and memory**: custom settings per rule moved from `config/local_params.yaml` and `config/slurm_params.yaml` to `config/threads.yaml` and `config/resources.yaml`. Many rules were renamed (e.g. `run_novoplasty_pilon` and `run_getorganelle_pilon` are now `run_pilon`), and a setting under a name that matches no rule is ignored. The default SLURM memory is now 2 GB. See [Threads, memory and SLURM resources](README.md#threads-memory-and-slurm-resources).
- **NCBI API key**: seed searches use the key in the `NCBI_API_KEY` environment variable. Without it, they still work, at up to 3 requests per second. See [NCBI API key](README.md#ncbi-api-key).
- **Report files**: scripts that read them may need changes. The columns of `nhmmer_ncRNA.csv` and `nhmmer_intergenes.csv` changed, `summary.csv`, `pilon.csv` and `mitohifi.csv` have the new `identical_group` column, and GenBank files have new LOCUS names and DEFINITIONs (see [GenBank names](README.md#genbank-names)).
- **Results**: the same configuration can give different assemblies and annotations than 1.x:
  - `minquality` now trims the reads when `run_trimming` is `"Yes"`.
  - NOVOPlasty assemblies keep bases other than A, C, G and T as `N`, instead of deleting them.
  - Chloë annotates the assembly as it is, so its GenBank files have the same sequence and coordinates as the assembly.
  - CPGAVAS2 finds tRNAs with tRNAscan-SE as well as ARAGORN.
  - GenBank files of mitochondria include every coding gene annotated by MITOS2.
  - Rotated GenBank files have the same orientation in all the assemblies of a sample.
  - The intergenic search of chloroplasts finds many more regions.

### New Features
- Added `read_layout: "single"` for short reads in one file per sample, with single-end reads or with the forward and reverse reads merged into one read. GetOrganelle assembles them with `-u`; NOVOPlasty needs paired reads, so it must be disabled for these samples. The field is optional and blank means `"paired"`, so existing configuration files keep working.
- Added `run_cpgavas2` and `run_chloe` to choose the annotation tools of chloroplasts when `annotation` is `"Yes"`. The plots and HMMER use the CPGAVAS2 annotation, or the Chloë one when CPGAVAS2 does not run, and the reports include only the tools that ran. The fields are optional and blank means `"Yes"`, so existing configuration files keep running both tools. `test_data/config.csv` has two new chloroplast samples, `chloeonly` and `cpgavas2only`.
- Added [Plasnotator](https://github.com/itvgenomics/plasnotator) as an annotation tool of chloroplasts, with `run_plasnotator`. It annotates each assembly from the closest plastomes of a reference set, chosen with `plasnotator_references`: `"plasnotator"` (99 plastomes, the default), `"refseq_land_plants"` (14,427 plastomes, 1.9 GB) or a directory of GenBank files inside the working directory. `refseq_land_plants` barely improves the annotation, and `OrganPipe.sh` warns when a sample uses it.
  - The sets are downloaded once to `resources/plasnotator_references/<set>/` and indexed before the annotation, so all samples and runs share them. Up to 5% of a set can be missing from NCBI; they are listed in `warnings.txt`.
  - When Plasnotator runs, the plots and HMMER use its annotation; otherwise CPGAVAS2's, then Chloë's. Its GenBank files end with `.plasnotator.gb`, their LOCUS names with `_plasnotator`, and `files/plasnotator/` has its GFF3 and the features to check by hand, joined in `plasnotator_problems.csv`. Its GenBank files keep the `exon` and `intron` features, which OGDRAW does not draw well, so the maps are drawn from a copy without them.
  - Assemblies that Plasnotator cannot annotate (shorter than 10 kb, or not similar to any reference plastome, as short contigs) are listed in `warnings.txt`, and the other assemblies are annotated.
  - The fields are optional, and a blank `run_plasnotator` means `"No"`, so existing configuration files keep their tools. In `test_data/config.csv`, `SRR1328237` runs the three tools.
- Added a benchmark report: an HTML report of runtime, CPU and memory usage (`workflow/reports/benchmark.html`) built from the Snakemake benchmark files at the end of every run, including runs where some jobs failed. It reads the rule definitions, so it works with any combination of samples, assemblers and steps. It can also be built manually with `workflow/scripts/benchmark_report.py`.
- Added `-h`/`--help` and `-v`/`--version` to `OrganPipe.sh`.
- Added `workflow/containers.yaml`, which sets the image and version of every tool in one place:
  - Images are now stored as `<name>_<tag>.sif`, so changing a tag pulls the new version and keeps the old file. Images from earlier versions are pulled once more under the new names; the old `<name>.sif` files can be deleted.
  - Snakemake re-runs the finished jobs of a tool when its image changes. This includes the first run after this update in a working directory with finished jobs.
  - Interrupted pulls no longer leave an incomplete `.sif` file. When a pull fails, `OrganPipe.sh` prints the `singularity pull` commands to run on another machine.
- Added the `identical_group` column to `summary.csv`, `pilon.csv` and `mitohifi.csv`, which marks assemblies with the same sequence regardless of their start position and strand.
- Added `workflow/reports/<sample>/warnings.txt`, which lists the problems that did not stop the run.
- GenBank files now have a LOCUS name and a DEFINITION that identify the assembly (sample, seed, k-mer, assembly, annotation tool and rotation), instead of `Circularized_Contig`, `Asm_Contig` or the CPGAVAS2 job number. Tools like Geneious use them as the name and description of the sequence. See [GenBank names](README.md#genbank-names).
- Added `-mitos_db` to choose the MITOS2 reference, since `resources/refseq89m` is for Metazoa.
- Added `-mem` to limit the memory of the NOVOPlasty jobs in local mode.
- Added automated tests (`tests/`) and a GitHub Actions workflow.
- Rewrote `test_data/config.csv` to test each feature once, with fewer seeds and k-mers. It also covers what was missing: an adapters file, `reference`, blank GetOrganelle fields, `extra_flags` and HMMER for long reads.
- Made `test_data/config.csv` lighter: the images of chloroplasts run on two assemblies instead of six, and CPGAVAS2 and MITOS2 on fewer assemblies. With `-t 8 -mem 8`, a run took 29 minutes instead of 42, and its jobs added up to 96 minutes instead of about 194. It runs every rule of the previous battery, and adds single-end reads (`hs4`, with the new `test_data/rawreads/hs4.fastq.gz`) and HMMER on the CPGAVAS2 annotation of a configuration written before Plasnotator (`cpgavas2only`).

### Improvements
- Reorganized the workflow around one set of rules for all assemblers, with one set of jobs per assembly:
  - A failed job now repeats only that assembly, assemblies run in parallel, and the rules reduced from 86 to 45.
  - Raw results moved to `results/<sample>/<tool>/<assembler>/<run>/<assembly>/`. The structure of `workflow/reports/` did not change. Working directories from earlier versions need `-rerun`.
  - A dry run now lists the jobs only up to the assembly step until the assemblies exist.
  - Rule names changed, e.g. `run_novoplasty_pilon` and `run_getorganelle_pilon` are now `run_pilon`. Update your custom settings in `config/threads.yaml` and `config/resources.yaml`.
- The memory of `create_hash` and `run_novoplasty` now follows `max_memory` (plus 10%), instead of a fixed 50 GB.
- `run_blastn` now uses 4 threads.
- Rotated GenBank files now have the same orientation in all the assemblies of a sample: `rrnS` on the forward strand (mitochondria) and `psbA` on the reverse strand (chloroplast).
- `workflow/reports/<sample>/files/cpgavas2/` now has only the CPGAVAS2 HTML report and the files it links to, about 4 MB per assembly instead of about 85 MB. The complete CPGAVAS2 output stays in `results/`.
- GenBank files of mitochondria now include every coding gene annotated by MITOS2, not only the 13 usual ones.
- The ncRNA and intergenic search now uses `nhmmscan`, the HMMER tool for nucleotide databases, instead of `hmmscan`. The columns of `nhmmer_ncRNA.csv` and `nhmmer_intergenes.csv` changed accordingly.
- The NCBI API key is now read from the `NCBI_API_KEY` environment variable, and is optional.
- `OrganPipe.sh` can now be called from any directory.
- `sample: "all"` now also works for long reads and ignores `Undetermined` files in `.fastq.gz`, as documented. The run stops if it finds no samples.
- Completed `.gitignore`, so a run leaves the repository clean. Removed the compiled Python files from the repository and `workflow/scripts/create_hmmdb.py`, which no step used.
- Reorganized `config/local_params.yaml` and `config/slurm_params.yaml`, with comments explaining each setting:
  - Threads moved to `config/threads.yaml`, shared by the local and SLURM modes. It lists only the rules that use more than 1 thread.
  - Memory per rule moved to `config/resources.yaml`. It lists only the rules that need more than the defaults.
  - SLURM partition, memory and runtime are now set once in `default-resources`. The default memory is now 2 GB (it was 1 GB).
  - `run_cutadapt` now uses 4 threads, like `run_fastp`.
  - `max-jobs-per-second` is fixed at 10 instead of the value of `-j`, to avoid flooding the scheduler.
- Rewrote the README: quick start, table of contents, configuration fields grouped by topic, resource and output sections, troubleshooting, and the changelog moved to this file.

### Bug Fixes
- `-rerun` deleted the outputs of the samples of the previous run, read from `config/snakemake_config.yaml`, instead of those of the configuration file given with `-c`. A run of other samples with `-rerun` deleted the results of the last run. It now deletes only the samples of the new configuration file, and with `-np` it only lists the folders.
- `minquality` had no effect: fastp only uses `--cut_mean_quality` together with a cut option. Low-quality bases are now cut from both read ends (`--cut_front --cut_tail`), so results of samples with `run_trimming` enabled can change.
- A sample could get the reads of another one, when its name was part of the other's (e.g. `hs1` got `hs10_R2.fastq.gz`). A sample that still matches several files now stops the run with an error.
- `sample: "small_x"` processed every sample in `reads_path`, because the name contains `all`.
- Bases other than A, C, G and T were deleted from NOVOPlasty assemblies, which shifted the coordinates. They are now replaced with `N` and reported in `warnings.txt`.
- The ncRNA and intergenic search found nothing for chloroplast assemblies of NOVOPlasty, because it looked for the old assembly names.
- OGDRAW maps could be missing, or split in two files (`<name>-0.png` and `<name>-1.png`), when several OGDRAW jobs ran at the same time: `TMPDIR` pointed to a path of the host that does not exist in the container, so ImageMagick wrote its temporary files in the working directory, shared by the jobs. In a test with 4 jobs at once, 4 to 9 of 24 maps failed. Each job now has its own temporary directory, `workflow/reports/<sample>/images/` no longer keeps the images of earlier runs, and a map that OGDRAW cannot draw is listed in `warnings.txt`.
- The rotated GenBank files (`.rotated.gb`) had a `source` feature of zero length (`113667^113668`) instead of the whole sequence, and a feature that started before the start gene and ended after it ran past the end of the sequence. These features are now split in two at the new start (`join`), and the `source` covers the whole sequence.
- The intergenic search skipped most intergenic regions of chloroplasts. A gene written as a `join` of distant parts (the trans-spliced rps12 of CPGAVAS2 and Chloë, or a gene across the origin) covered the whole stretch between its parts, so no region in it was searched: on the CPGAVAS2 annotation of `SRR1328237` (134 kb), only 34 regions of at least 30 bp were found instead of 128. Each part of these genes now covers only itself; the exons of a gene and its introns still count as one stretch, so introns are not searched as intergenic regions.
- `run_nhmmer: "Yes"` failed for long reads.
- `sequencing_type: "Short"` and other values with capital letters failed in the ncRNA and intergenic search. `organelle` and `sequencing_type` are now case-insensitive in every step.
- CPGAVAS2 could no longer be downloaded, because the Sylabs library (`library.sylabs.io`) is offline. The image now comes from Docker Hub (`brunomsilva/cpgavas2:latest`).
- Chloroplast samples failed on a new installation, because `resources/table2asn.linux64` was never extracted. Extracting it no longer deletes the `.gz` file.
- CPGAVAS2 and Chloë could overwrite each other's temporary files when running at the same time.
- CPGAVAS2 annotated no genes on clusters where `/tmp` is on a network file system: MAKER could not lock its output directory, and the GenBank files had only the `source` feature. MAKER now runs with `-nolock`. An annotation without genes is now listed in `warnings.txt` and writes no GenBank file, and the MAKER error is also reported.
- tRNAscan-SE never ran inside CPGAVAS2, because `TMPDIR` pointed to a path of the host that does not exist in the container, so the tRNAs came from ARAGORN only.
- CPGAVAS2 GenBank files had *Arabidopsis thaliana* as the organism and the references of the CPGAVAS2 example file. The organism is now unknown, as in the Chloë files.
- The Chloë GenBank files of the NOVOPlasty options of a plastome could be identical. Chloë flipped the SSC and rotated each assembly to a standard form, and these options differ only in the orientation of the SSC. Chloë now annotates the assembly as it is (`--no-transform`), so its GenBank files have the same sequence and coordinates as the assembly and the CPGAVAS2 files.
- Re-running a CPGAVAS2 annotation kept the files of the earlier one in `workflow/reports/<sample>/files/cpgavas2/`.
- `adapters` failed with a cyclic dependency error whenever it was set.
- Long reads in `.fastq.gz` without trimming were given to MitoHiFi as a compressed file named `.fasta`.
- Genes with the same product (e.g. two `tRNA-Leu`) were lost in the ncRNA search.
- A MITOS2 run without annotation stopped the report of the sample. It is now listed in `warnings.txt`.
- A NOVOPlasty run could mix circularized assemblies with options, depending on the order of the files in its folder.
- Messages of `seqtk` could end up in the FASTA file given to MitoHiFi, and repeating a `run_blastn` job duplicated its reads.
- `kmers` with a single value, a list in `target_size` and blank GetOrganelle fields no longer fail.
- `cpgavas2_codon_usage.csv`, `cpgavas2_gene_composition.csv`, `cpgavas2_intron_exon.csv` and `cpgavas2_problems.csv` were never written.
- A long-read sample without references on NCBI now stops with an error, instead of finishing without results.
- Seeds that were counted without being written no longer reduce the number of seeds downloaded from NCBI.
- `check_config.py` now stops the run for an invalid YAML file, invalid `pacbio_adapters` or a long-read `.fasta` file with trimming, and checks `max_memory` and the sample names.
- Files from the [config generator](https://itvgenomics.github.io/config_generator/) failed with NOVOPlasty disabled:
  - Empty quotes (`reference: ""`, `adapters: ""`) were read as file paths. Blank values are now the same whether written as `field:`, `field: ""`, only spaces or an empty CSV cell.
  - `search_ncbi` and `kmers` had to be filled in. The seed, NCBI and NOVOPlasty fields are now only checked, and the seeds only prepared, when `run_novoplasty` is `Yes`. A blank `search_ncbi` means `No`.
  - A blank `kmers` stopped the run with `'NoneType' object has no attribute 'split'`.
- `run_novoplasty: "Yes"` with a blank `kmers` or an unknown `seed_format` finished without any NOVOPlasty assembly. Both now stop the run with an error.
- `genetic_code` is now only required where it is used: long reads (MitoHiFi) and the annotation of mitochondria.
- Unquoted `Yes`/`No` in YAML files, which YAML reads as `true`/`false`, are now accepted.
- A blank `adapters` (with `run_trimming: "Yes"`) or `reference` (with NOVOPlasty) stopped the run with `MissingInputException` when `test_data/adapters.fasta` or `test_data/reference.fasta` did not exist, as in an installation without `test_data/`. A blank field no longer needs any file.
- Short reads in `.fasta.gz` with `run_trimming: "Yes"` gave fastp no reads to trim: it finished without error and the assemblers got empty files. This combination now stops the run when the configuration is checked. Long reads in `.fasta` with trimming are now also caught with `sample: "all"`, not only for the samples listed by name.
- Logs are no longer overwritten when a step processes several files, and rules no longer share log files.
- `OrganPipe.sh` now prints a clear error for unknown options, options missing their value and missing required options (`-c`, `-d`, `-t`), instead of exiting silently. The SLURM option checks run before the banner is printed.
- Fixed the benchmark path of `run_getorganelle_pilon`, which was written to a file literally named `{run_pilon.benchmark`.
- Fixed rule names in the profiles that did not match any rule (`check_longreads_files`, `get_chloro_ncRNA_sequences_getorganelle`), so their settings were ignored.
- `run_cutadapt`, `run_seqtk`, `check_fastq_longreads` and `get_chloro_ncRNA_sequences_novoplasty_getorganelle` were submitted to SLURM without a partition or runtime.
- The SLURM partition name is now quoted, so names that are also Python built-ins (e.g. `all`) are passed correctly.
- Removed the unused `node` resource from the SLURM profile.

## OrganPipe 1.2.0

### New Features
- Introduced a new `-j` flag in SLURM mode to control how many jobs are submitted to the queue.
- Converted result parsing into a Snakemake rule:
  - Parsing now runs automatically when each sample completes all its jobs.
  - Reports are generated incrementally during pipeline execution instead of waiting until the end.
- Added **GetOrganelle** to the pipeline as an alternative (or complementary) assembler:
  - New config directives: `database`, `n_rounds`, `target_size`, `spades_kmers`, `extra_flags`.
  - New config directive `run_getorganelle` to enable/disable GetOrganelle.
- Users can now choose which assembler to use (`run_novoplasty`, `run_getorganelle`), or run both simultaneously.
- Added `-nhmmer_db` flag: if not specified, defaults to `resources/rfam.hmm`;
    - Removed the `nhmmer_db` directive from the config file.
- New long-read config directives: `search_species` and `n_references` (replaces earlier naming).

### Improvements
- Updated MitoS to version 2.1.10.
- Improved robustness when handling MitoS BLAST outputs with fewer than 12 columns.
- Updated the all test data and its config files.

### Bug Fixes
- Fixed parsing issues when `result.geneorder` is missing from MitoS2 output files.
- Attempted to resolve failures during Singularity `.sif` image builds.
- Fixed when `novoplasty.csv` returned empty columns.

## OrganPipe 1.1

### Bug Fixes
- Fixed several incorrect variable examples in configuration files.
- Fixed `stderr` output handling for **bwa-mem2**.
- Fixed how the reference FASTA is handled in **NOVOPlasty**.
- Fixed `parse_results.py` when **CpGAVAS2** fails to annotate.
- Fixed rule `all` inputs so Snakemake does not re-run finished samples when re-running with an updated config file.
- Fixed issues when using `all` as the sample name.
- Added proper help output when an invalid flag is passed to `OrganPipe.sh`.

### Read Trimming Improvements
- Added **fastp** as an alternative to AdapterRemoval:
  - The config variable `adapterremoval` was renamed to `run_trimming`.
  - fastp now **auto-detects adapters**, removing the need for an `adapters.txt` file.
  - A custom adapters file can still be used if fastp fails to detect adapters automatically.

### Re-run Support
- Added `-rerun` flag:
  - Deletes previous results and temporary files for selected sample(s).
  - Ensures a clean re-run when changing parameters or configurations.
  - Recommended when reprocessing samples with updated settings.

### Long Reads Support
- Improved handling of long-read sequencing data.
- Added test data for long reads.
- Added an example configuration file for long-read workflows.

### Documentation & Config Improvements
- Updated the **README** to document all new features.
- Improved comments in `config/config.yaml` for better readability.
- Added a **config check script** to verify that all required parameters are correctly set.

### SLURM Support
- OrganPipe now supports **SLURM**:
  - Default SLURM parameters can be modified in `config/slurm_params.yaml`.
  - Users must set their partition using the `slurm_partition` variable.

### Output & Reporting Changes
- Replaced **CIRCOS** with **OGDRAW** for generating circular mitogenome/plastome images.
- Renamed `abstract.csv` to `summary.csv`.
- Chloroplast short-read assemblies now include a summary.
- Reports generation was reworked — see the *Outputs* section in the README for details.
