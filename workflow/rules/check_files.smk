def get_shortreads(sample):
    return find_short_reads(sample, config["samples"][sample]["reads_path"])

def get_longreads(sample):
    return find_long_reads(sample, config["samples"][sample]["reads_path"])

def get_singlereads(sample):
    return find_single_reads(sample, config["samples"][sample]["reads_path"])

rule check_shortreads_files:
    input:
        forward_reads=lambda wildcards: get_shortreads(wildcards.sample)["forward"],
        reverse_reads=lambda wildcards: get_shortreads(wildcards.sample)["reverse"]
    output:
        r1 = temp("resources/{sample}/rawreads/{sample}_R1.fastq.gz"),
        r2 = temp("resources/{sample}/rawreads/{sample}_R2.fastq.gz")
    shell:
        """
        cp {input.forward_reads} {output.r1}
        cp {input.reverse_reads} {output.r2}
        """

rule check_single_reads:
    input:
        lambda wildcards: get_singlereads(wildcards.sample)
    output:
        temp("resources/{sample}/rawreads/{sample}_SE.fastq.gz")
    shell:
        """
        cp {input} {output}
        """

rule check_fastq_longreads:
    input:
        long_reads=lambda wildcards: get_longreads(wildcards.sample),
    output:
        temp("resources/{sample}/rawreads/{sample}.fastq.gz")
    shell:
        """
        if [ -f {input} ]; then
            cp {input} {output}
        else
            touch {output}
        fi
        """

rule check_fasta_longreads:
    input:
        long_reads=lambda wildcards: get_longreads(wildcards.sample),
    output:
        temp("resources/{sample}/rawreads/{sample}.fasta")
    shell:
        """
        if [ -f {input} ]; then
            cp {input} {output}
        else
            touch {output}
        fi
        """

# A blank `adapters` needs no file: the rule writes an empty one, which fastp is not given.
rule check_adapters:
    input:
        lambda wildcards: config["samples"][wildcards.sample]["adapters"] or []
    output:
        "resources/{sample}/adapters.fasta"
    shell:
        """
        if [ -f "{input}" ]; then
            cp {input} {output}
        else
            touch {output}
        fi
        """

rule check_nhmmer_db:
    output:
        "resources/nhmmer_db.hmm"
    run:
        db_path = config.get("nhmmer_db")

        if db_path:
            shell(f"cp {db_path} {output}")
        else:
            raise ValueError("The 'nhmmer_db' path is not specified in the configuration file.")

rule extract_table2asn:
    input:
        "resources/table2asn.linux64.gz"
    output:
        "resources/table2asn.linux64"
    shell:
        """
        gunzip -c {input} > {output} && chmod +x {output}
        """

rule index_hmmer_db:
    input:
        "resources/nhmmer_db.hmm"
    output:
        expand("resources/nhmmer_db.hmm.{ext}", ext=['h3f', 'h3i', 'h3m', 'h3p'])
    singularity:
        sif("hmmer")
    shell:
        """
        hmmpress {input}
        """

# A blank `reference` needs no file: the rule writes an empty one, which NOVOPlasty is not given.
rule check_reference:
    input:
        lambda wildcards: config["samples"][wildcards.sample]["reference"] or []
    output:
        "resources/{sample}/reference.fasta"
    shell:
        """
        if [ -f "{input}" ]; then
            cp {input} {output}
        else
            touch {output}
        fi
        """

# A reference set of Plasnotator (plasnotator_references), downloaded once and shared by every sample.
# plasnotator-references takes the accession list of the set from the image, downloads the plastomes
# that are not in the directory yet, and deletes those that a new version of the list left out.
# --index-only then indexes the set before the runs of Plasnotator, so they do not each build the index.
rule download_plasnotator_references:
    output:
        f"{PLASNOTATOR_REFERENCES_DIR}/{{refset}}/ready.check"
    log:
        "logs/plasnotator_references/{refset}_download_plasnotator_references.log"
    singularity:
        sif("plasnotator")
    params:
        dir=output_dir,
        # The RefSeq release files, instead of about 290 requests to NCBI E-utilities
        release=lambda wildcards: "--release" if wildcards.refset == "refseq_land_plants" else ""
    shell:
        """
        status=0
        plasnotator-references {wildcards.refset} {params.dir} {params.release} >> {log} 2>&1 || status=$?
        if [ $status -ne 0 ]; then
            # NCBI no longer returns some accessions: up to 5% of the set can be missing
            missing=0
            if [ -f {params.dir}/missing.txt ]; then
                missing=$(wc -l < {params.dir}/missing.txt)
            fi
            downloaded=$(find {params.dir} -maxdepth 1 -name '*.gb.gz' | wc -l)
            if [ $missing -eq 0 ] || [ $((missing * 20)) -gt $((missing + downloaded)) ]; then
                echo "ERROR: the reference plastomes of {wildcards.refset} could not be downloaded ($missing of $((missing + downloaded)) missing). Run OrganPipe again to resume the download." >> {log}
                exit 1
            fi
        fi
        plasnotator --index-only -r {params.dir} >> {log} 2>&1
        touch {output}
        """

# A directory of reference plastomes of the user (plasnotator_references), indexed once before the runs of Plasnotator.
rule index_plasnotator_references:
    output:
        f"{PLASNOTATOR_REFERENCES_DIR}/indexed/{{name}}.check"
    log:
        "logs/plasnotator_references/{name}_index_plasnotator_references.log"
    singularity:
        sif("plasnotator")
    params:
        dir=custom_references
    shell:
        """
        plasnotator --index-only -r {params.dir} >> {log} 2>&1
        touch {output}
        """

rule download_getorganelle_db:
    output:
        "resources/getorganelle_db/getorganelle_db.check"
    log:
        "logs/getorganelle/download_getorganelle_db.log"
    singularity:
        sif("getorganelle")
    shell:
        """
        export PATH=/opt/conda/bin:$PATH && \
        get_organelle_config.py -a all --config-dir resources/getorganelle_db/ >> {log} 2>&1 && \
        touch {output}
        """
